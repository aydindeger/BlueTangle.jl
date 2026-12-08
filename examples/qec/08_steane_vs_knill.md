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

Each arrow below represents seven CNOTs. Wire $j$ of the control block
couples only to wire $j$ of the target block. This is a *transversal* CNOT.

| Pass | CNOT control → target | Measure | What a changed bit tells us |
|---|---|---|---|
| 1 | Data → encoded $\lvert +_L\rangle$ ancilla | Ancilla in Z | A data $X$ propagates forwards to the target and flips its Z readout. |
| 2 | Encoded $\lvert 0_L\rangle$ ancilla → data | Ancilla in X | A data $Z$ propagates backwards to the control and flips its X readout. |

Why these particular ancillas? On clean data, either logical control value
leaves the plus target unchanged, because $X_L|+_L\rangle=|+_L\rangle$.
In the second pass the zero control leaves the logical data unchanged.
We can therefore measure both ancillas without learning $\alpha$ or $\beta$.
A physical $Y_3=iX_3Z_3$ carries both a bit flip and a phase flip, so it
changes bit 3 in **both** readouts.

Each measured bit records an eigenvalue in the chosen basis, with 0 for
$+1$ and 1 for $-1$. To locate the flipped bit we only need three parities
of the seven-bit word. In BlueTangle's wire order, a clean word has even parity on
each of the sets **(1,2,3,4)**, **(1,2,5,6)** and **(1,3,5,7)**. Flipping bit 3
makes the first and third parities odd and leaves the second even. The three
parities, called the *syndrome*, are therefore `101`. Only wire 3 belongs to
that combination of sets. Seeing `101` in the Z readout calls for $X_3$,
and seeing it in the X readout calls for $Z_3$. Together these give a $Y_3$
recovery up to a global phase. The data block is ready for its next gate.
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
