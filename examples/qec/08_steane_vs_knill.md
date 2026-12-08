# Steane and Knill error correction on the same qubit

Suppose seven physical qubits store a single logical state
$|\psi_L\rangle=\alpha|0_L\rangle+\beta|1_L\rangle$, and wire 3 suffers a
$Y$ error. How can we recover both amplitudes, including their relative phase?
**Steane error correction repairs the original seven wires. Knill error
correction transfers the state to seven fresh wires and consumes the original
block.** Both experiments below use the same seven-qubit Steane *code*. The
code tells us which parity checks protect the state. The two methods give us
different circuits for using those checks.

Run the [Julia example](08_steane_vs_knill.jl) from the repository root.
The script prepares a complex superposition and gives each circuit the same
damaged input. As you read the output, track which block was measured and
which block receives the correction.

```sh
julia --project=. examples/qec/08_steane_vs_knill.jl
```

## Steane measures two ancillas and keeps the data

### 1. Let the bit flip leave a trace on the first ancilla

Call the original data block $D$. It holds $Y_3|\psi_L\rangle$, where
$Y_3=iX_3Z_3$ acts on just its third wire. Prepare an ancilla $P$ in
logical plus. Apply a CNOT from each data wire to the matching ancilla
wire, then measure all seven wires of $P$ in Z.

Focus on wire 3. Under a CNOT, an $X$ on the control becomes an $X$ on
both control and target. The $Z$ on the control stays where it is. Thus
the error after this layer is $Y_{D_3}X_{P_3}$. The extra $X$ on $P_3$
flips its Z measurement bit. The original $Y$ is still on $D_3$.

Why is it safe to measure $P$? On clean data the $|0_L\rangle_D$ part
leaves $P$ alone and the $|1_L\rangle_D$ part applies $X_L$ to it. Both
give the same ancilla state because $X_L|+_L\rangle=|+_L\rangle$. The
ancilla can reveal the error while preserving the superposition on $D$.

### 2. Let the phase flip leave a trace on the second ancilla

Prepare a fresh ancilla $C$ in logical zero. Reverse the CNOT direction
so that $C$ controls $D$. A $Z$ on the target becomes a $Z$ on both
control and target, and an $X$ on the target stays there. The error after
this layer is $Z_{C_3}Y_{D_3}$. Measure $C$ in X. Since $Z$ exchanges
$|+\rangle$ and $|-\rangle$, bit 3 of this X readout flips. The logical
zero control leaves the clean data unchanged, so this measurement also
preserves its logical amplitudes.

### 3. Use the two words to locate the error

One run gave `0001001` for $P$ in Z and `0111010` for $C$ in X. Both
words list wires 1 through 7 from left to right. A clean word has even
parity on each of the three sets below. Count the ones in each subset and
write 1 for odd parity or 0 for even parity. These three bits form the
*syndrome*.

| Wires checked | First ancilla in Z, `0001001` | Second ancilla in X, `0111010` |
|---|---|---|
| 1, 2, 3, 4 | `0001` → 1 one → **1** | `0111` → 3 ones → **1** |
| 1, 2, 5, 6 | `0000` → 0 ones → **0** | `0101` → 2 ones → **0** |
| 1, 3, 5, 7 | `0001` → 1 one → **1** | `0100` → 1 one → **1** |

Both syndromes are `101`. Under the single-error assumption, the flipped bit
belongs to the first and third sets, whose overlap is wires 1 and 3. The
second check passed, which excludes wire 1. That leaves **wire 3**. The
readout basis supplies the other piece of information. The Z word locates
the data's **bit flip** at wire 3. The X word locates its **phase flip**
at the same wire.

### 4. Undo both components on the surviving data

Only the ancillas have been measured. In this ideal circuit the original
seven wires still hold $Y_3|\psi_L\rangle$. A bit flip and a phase flip on
one wire compose to $Y$ up to a global phase, so `steane_decoder` selects
a single physical $Y$ gate on wire 3 of $D$. Since $Y_3^2=I$, we recover

$$
Y_3\bigl(Y_3|\psi_L\rangle_D\bigr)
=|\psi_L\rangle_D
=\alpha|0_L\rangle_D+\beta|1_L\rangle_D.
$$

The example also prints repaired ancilla words. Steane recovery uses the
two three-bit syndromes computed from the **raw** words. In the Knill
circuit below, the source itself is measured, and the **whole-word parities**
of the repaired records determine the logical operation on a fresh receiver.
[Steane's encoded-ancilla construction](https://arxiv.org/abs/quant-ph/9611027)

## Knill measures the data and one half of a Bell pair

### 1. Follow wire 3 through the circuit

Call the original data block $D$, the sender $A$, and the receiver $B$.
The first CNOT prepares $A$ and $B$ in the encoded Bell state
$(|0_L0_L\rangle+|1_L1_L\rangle)/\sqrt{2}$. The second CNOT couples $D$
to $A$. Measuring $D$ in X and $A$ in Z after this gate performs the Bell
measurement. Each line below represents seven wires. The ● marks a CNOT
control and the ⊕ its target.

```text
D   damaged input ────────●── measure X
                          │
A   logical plus  ───●────⊕── measure Z
                     │
B   logical zero  ───⊕─────── receiver → logical feed-forward
```

The incoming $Y_3=iX_3Z_3$ acts on $D$. Its $Z$ component stays on $D_3$
and interchanges the two X eigenstates, $|+\rangle$ and $|-\rangle$. This
flips bit 3 of the **source X record**. Its $X$ component propagates through
the second CNOT from $D_3$ to $A_3$, where it interchanges $|0\rangle$ and
$|1\rangle$. This flips bit 3 of the **sender Z record**. The $X$ left on
$D_3$ commutes with its X measurement, so it leaves that measurement bit
unchanged. Position 3 in each record refers to a wire in the block that
was measured.

### 2. Find the damaged position using only the two raw words

In one run, `steane_teleport` measured `0111101` on $D$ in X and
`1110001` on $A$ in Z. Read each string from wire 1 on the left to
wire 7 on the right. Pretend we have hidden the line of Julia that injected
the error. Can the decoder still find its position?

For each row below, take just the four indicated bits from a raw word.
Count their ones and record 0 for an even count or 1 for an odd count.

| Wires checked | From source X word `0111101` | From sender Z word `1110001` |
|---|---|---|
| 1, 2, 3, 4 | `0111` → 3 ones → **1** | `1110` → 3 ones → **1** |
| 1, 2, 5, 6 | `0110` → 2 ones → **0** | `1100` → 2 ones → **0** |
| 1, 3, 5, 7 | `0111` → 3 ones → **1** | `1101` → 3 ones → **1** |

Each column gives syndrome `101`. A single flipped bit must lie in both
the first and third sets, whose common wires are 1 and 3. Wire 1 also lies
in the second set, which passed. That leaves **wire 3**. The decoder now
flips the third bit of each classical word. Both measured blocks have
already been consumed.

### 3. Read the two logical Bell bits from the repaired words

Now use **all seven bits** of each repaired word. For this code,
$X_L=X^{\otimes 7}$ and $Z_L=Z^{\otimes 7}$, so the logical measurement
eigenvalue is the product of seven physical eigenvalues. Each recorded 1
contributes a factor of $-1$. An even count gives the logical bit 0, and
an odd count gives the logical bit 1.

| Record | Raw word | After flipping bit 3 | Ones in the repaired word | Logical Bell bit |
|---|---|---|---|---|
| $D$ measured in X | `0111101` | `0101101` | 4 (even) | $m_X=0$ |
| $A$ measured in Z | `1110001` | `1100001` | 3 (odd) | $m_Z=1$ |

### 4. See why this outcome swaps the receiver's amplitudes

With the physical words repaired, we can follow this branch as ordinary
teleportation of one logical qubit. Consider the two terms in the input
$\alpha|0_L\rangle_D+\beta|1_L\rangle_D$. The Bell pair initially has
matching Z values on $A$ and $B$. Which component of that pair can give
the observed $m_Z=1$ on $A$ after the data-to-sender CNOT?

| Input term on $D$ | What the CNOT does to $A$ | Bell-pair component that leaves $A$ at 1 | Value on $B$ |
|---|---|---|---|
| $\alpha\lvert 0_L\rangle$ | Leaves $A$ alone | $A,B$ started at $1,1$ | $1$ |
| $\beta\lvert 1_L\rangle$ | Flips $A$ | $A,B$ started at $0,0$ | $0$ |

The other bit, $m_X=0$, means that $D$ was projected onto logical plus.
Because $\langle +_L|0_L\rangle=\langle +_L|1_L\rangle=1/\sqrt{2}$,
both terms acquire the same factor and keep their relative phase. After
normalization the receiver holds

$$
\alpha|1_L\rangle_B+\beta|0_L\rangle_B.
$$

This is the input with its two basis labels exchanged. Applying **logical
$X_L$** swaps them back, restoring $\alpha|0_L\rangle_B+\beta|1_L\rangle_B$.
BlueTangle implements this as an X gate on each of the seven receiver wires.
A minus outcome on $D$ would also change the relative sign, because
$\langle -_L|1_L\rangle=-1/\sqrt{2}$, and would call for a logical $Z_L$.

| Decoded source bit $m_X$ | Decoded sender bit $m_Z$ | Gates to apply on $B$ |
|---|---|---|
| 0 | 0 | Identity |
| **0** | **1** | **$X_L$ (this run)** |
| 1 | 0 | $Z_L$ |
| 1 | 1 | $X_L$ then $Z_L$ |

With $Y_3$ fixed, every ideal run gives the same two `101` syndromes. After
the words are repaired, each of the four Bell outcomes still has probability
$1/4$. For example, a second run with the same $Y_3$ gave repaired words
`1111111` and `0110011`. Their seven and four ones give $(m_X,m_Z)=(1,0)$,
so this time the receiver needed $Z_L$. The script first decodes the
recorded $X_L$ branch, then reports the results of a fresh simulation.
[Knill's error-correcting teleportation, Sec. IV and Fig. 1](https://arxiv.org/pdf/quant-ph/0312190#page=7)

## Try two changes

1. Set `fault_pauli = "X"` and keep `fault_site = 3`. Predict which readout
   changes in the fresh simulation. In each protocol the Z word has syndrome
   `101` and the X word has `000`.
2. Set `fault_pauli = "I"` and run a few fresh shots. Both syndromes are always
   `000`. Knill's logical Bell bits can still change from run to run, even on
   a clean input, because teleportation has four possible measurement outcomes.

The fidelity printed for each method is the squared overlap of its surviving
seven-qubit state with the original encoded state. A value of one checks
recovery of the relative phase as well as the populations. These runs isolate
a single incoming error with ideal gates, preparations, and measurements.
With noisy operations, a fault while preparing an ancilla can put errors on
several wires, so protecting resource preparation matters in both methods.
Steane uses two successive data–ancilla couplings and can reuse the same
seven ancilla wires. Knill needs both Bell halves together and couples the
data to the sender once. A comparison of noisy logical failure rates would
also have to account for the cost and quality of preparing those resources.
[Circuit diagrams for both methods, Figs. 7 and 8](https://arxiv.org/pdf/quant-ph/0504218#page=25)
