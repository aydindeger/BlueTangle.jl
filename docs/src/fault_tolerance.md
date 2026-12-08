# Noisy fault-tolerant gadgets

BlueTangle supplies a concrete distance-three Steane workflow: physical logical
zero/plus preparation, verified Shor syndrome extraction, transversal Clifford
gates, logical teleportation, logical T/T† consumption, and destructive logical
X/Z readout. These small statevector or MPS simulations use the same
`steane_code` convention as the [QEC tutorial](qec.md).

`steane_t` consumes an explicitly supplied encoded magic state. The small
consumption check below uses an ideal input to isolate that gadget; the full
phase-estimation script obtains every resource from `steane_distill15`, which
simulates noisy physical preparation and encoded 15-to-1 distillation. A
logical resource error can still become a logical computational error. The
[codes and factory guide](magic_factory.md) explains how the factory filters
such errors, its resource costs, and the assumptions behind its protection.
For the runnable sequence from ideal code behavior to the complete noisy
algorithm, follow the [QEC learning path](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/README.md).

## Verified cat states for syndrome extraction

A single ancilla controlling four data interactions can spread one X fault to
several data qubits. The Shor construction distributes those interactions over
four ancillas in the cat state `(0000 + 1111)/sqrt(2)`. Each cat qubit interacts
with exactly one data qubit, and the parity of their X measurements gives the
stabilizer eigenvalue.

The cat itself must be checked: an error while making it can create correlated
X errors. Here its fixed preparation order is `H₁, CX₁₂, CX₁₃, CX₁₄`. Before
touching the data, a fifth ancilla measures `Z₁Z₂`. Outcome one discards that
attempt and starts a fresh cat. For this specific order, the check detects every
dangerous cat X pattern produced by one preparation fault, up to the harmless
`XXXX` cat stabilizer. Changing the preparation order requires a new audit.

A phase error in a cat or an incorrect readout can still report a wrong
syndrome. Therefore, `shor_qec_round` measures **complete syndromes until two
consecutive records agree**, then applies the recovery. It does not take an
independent majority vote for each check. This is the distance-three instance
of the traditional repeated-syndrome Shor protocol described by
[Tansuwannont, Pato and Brown](https://arxiv.org/abs/2208.05601).

```@example noisy_qec
using BlueTangle, LinearAlgebra
code = steane_code()
logical = normalize(ComplexF64[1, 0.2+0.7im])
damaged = apply(code.encode(logical), Op("Y", 3))
result = shor_qec_round(code, damaged)
@assert get_N(result.state) == 7
@assert abs2(dot(logical, code.decode(result.state))) ≈ 1
(syndromes=result.history, cat_attempts=result.attempts)
```

This zero-noise check simulates the ancilla circuit. With noise enabled, a
fault-tolerant correction round may leave one correctable physical error.
That is consistent with the distance-three requirement; exact return to the
code space is not guaranteed after a fault near the end of the round.

## Noise, records, and failure bounds

```julia
noise = NoiseModel("depolarizing", 0.0005)
result = shor_qec_round(code, damaged;
    noise=noise, prep_error=0.0005, measurement_error=0.0005)
```

The parameters refer to distinct physical locations:

| Parameter | Meaning |
|:--|:--|
| `noise` | The existing gate-noise model, after cat, verification, data-coupling, readout-basis, and physical recovery gates |
| `prep_error` | Probability of X immediately after each fresh physical `\|0⟩` preparation |
| `measurement_error` | Probability of a flipped physical Z outcome, represented by X just before measurement |
| `fault` | Optional callback injecting a specified Pauli on a location's operands |

For `NoiseModel("depolarizing", p)`, a two-qubit gate applies independent Pauli
noise with probability `p` on **each operand**. Its probability of any error is
`1-(1-p)^2`. Exhaustive fault tests also include every correlated two-operand
Pauli at one gate. Idle errors, leakage, faults in classical processing, and
correlations between distinct locations are not included implicitly.

`result.history` contains complete syndrome records; `result.attempts[r][j]`
counts cat attempts for check `j` in round `r`. `result.trace` records physical
locations and measurement outcomes. The trace is local to each function call.
The default limits are six full rounds and twenty cat attempts per check.
Exhaustion raises `QECProtocolFailure`; simulations must count such aborted
shots separately. A failed preparation attempt never interacts with the data.

`shor_syndrome_circuit(code, check)` exposes the exact per-check schedule.
For reproducible fault tests, a callback receives `index`, `stage`, `round`,
`check`, `attempt`, `kind`, and `op`. It returns one Pauli `Op` or a vector of
them on that location's operands. Gate/preparation faults occur after the
operation; measurement faults occur before it. For example:

```@example noisy_qec
# This creates a dangerous cat error before verification, so the cat is rejected.
fault = loc -> loc.stage == :cat_encode && loc.round == 1 && loc.check == 1 &&
    loc.attempt == 1 && loc.op.name == "CX" && loc.op.target_qubit == code.n+3 ?
    Op("X", code.n+1) : Op[]
checked = shor_qec_round(code, code.encode(logical); fault=fault)
@assert checked.attempts[1][1] == 2
@assert abs2(dot(logical, code.decode(checked.state))) ≈ 1
checked.attempts[1]
```

## Physical preparation and logical readout

`steane_prepare(:zero)` starts with seven physical zero states and uses the
verified Shor circuit to project onto the code space. Logical Z is initially
positive; random X-check sectors are corrected with Z operations. `:plus`
adds physical H gates before extraction. Preparation faults and noisy syndrome
extraction are included throughout this circuit.

```@example noisy_qec
prepared = steane_prepare(:plus)
@assert abs2(dot(plus_state(1), code.decode(prepared.state))) ≈ 1
readout = steane_measure(code, prepared.state; basis=:X)
@assert readout.outcome == 0
@assert length(readout.state) == 1  # the only block has been consumed
(physical_bits=readout.bits, corrected_bits=readout.corrected_bits)
```

Readout measures all seven physical wires and classically decodes their Hamming
syndrome. The parity of the corrected word is the logical outcome. One physical
input error **or** one measurement error is tolerated. For logical X, physical
H gates precede Z measurements. There is no inverse encoder in this path.
`steane_readout(bits)` exposes the classical decoder separately. With several
blocks, `steane_measure(...; block=b)` removes only that block.

`steane_prepare(...; backend=:tensor)` creates an MPS. The Shor, injection, and
readout functions also accept MPS inputs directly. Tensor simulation cost can
still grow with entanglement; these examples do not establish scalability.
`steane_t` and `steane_measure` accept an optional MPS `cutoff`; the encoded
factory sets it explicitly. This numerical truncation is separate from the
physical noise model and should be varied when checking simulation convergence.

## [Steane and Knill recovery on the same input](@id steane-vs-knill)

Suppose wire 3 of a Steane block suffers a physical ``Y_3=iX_3Z_3`` and
all subsequent operations are ideal. A Steane round leaves the data on the
original block. A Knill round consumes that block in a Bell measurement
and transfers its logical state to a fresh receiver. Follow the measurements
to see why these circuits use the same syndrome in different ways.

**Steane recovery.** First, the data controls a transversal CNOT onto an
encoded plus ancilla. An X on data wire 3 stays there and also flips ancilla
wire 3, changing its Z readout. Next, an encoded zero ancilla controls a
transversal CNOT onto the data. A Z on the data target stays there and also
puts a Z on ancilla wire 3, changing its X readout. On clean data the plus
target is invariant under logical X and the zero control leaves the data
alone. The ancillas can therefore reveal the error while preserving the
logical amplitudes.

Here are the records from one simulated round, with wire 1 on the left.
Each check counts the ones on a subset of four wires. A clean record has
even parity on each subset, so an odd count contributes syndrome bit 1.

| Measured ancilla | Raw word | Ones on (1,2,3,4) | Ones on (1,2,5,6) | Ones on (1,3,5,7) | Syndrome |
|:--|:--|:--|:--|:--|:--|
| Plus in Z | `0001001` | 1 | 0 | 1 | `101` |
| Zero in X | `0111010` | 3 | 2 | 1 | `101` |

The first and third checks are odd in both records. Their shared wires
are 1 and 3. The second check includes wire 1 and is even, leaving **wire 3**.
The Z record locates the X component there, and the X record locates the Z
component there. Both ancillas have been measured. The original data still
holds ``Y_3|\psi_L\rangle``, so applying one physical Y on wire 3 restores
``|\psi_L\rangle`` because ``Y_3^2=I``.

Replay the classical records, then check the inferred recovery on the
original encoded state. BlueTangle's decoder takes the three X checks first.

```@example steane_vs_knill
using BlueTangle, LinearAlgebra
code = steane_code()
z_record = steane_readout([0, 0, 0, 1, 0, 0, 1])
x_record = steane_readout([0, 1, 1, 1, 0, 1, 0])
recovery = steane_decoder(code)(vcat(x_record.syndrome, z_record.syndrome))
op = only(recovery)
@assert op.name == "Y" && op.qubit == 3

encoded = code.encode(normalize(ComplexF64[1, 0.2 + 0.7im]))
damaged = apply(encoded, Op("Y", 3))
fidelity = abs2(dot(encoded, apply(damaged, recovery)))
@assert fidelity ≈ 1
(recovery=(op.name, op.qubit), fidelity=fidelity)
```

**Knill recovery.** In one shot with the same input error, the source X
record was `0111101` and the sender Z record was `1110001`. Again, each
syndrome is `101`. This time the original data block has been measured.
Flip bit 3 in each **classical word** to obtain `0101101` and `1100001`.
Their four and three ones give logical Bell bits 0 and 1. The 1 from the
sender means the receiver's two logical basis labels are exchanged. The 0
from the source means the relative sign is preserved. A **logical X on the
receiver** restores this branch. Try another shot to see how the Bell bits
can change while both syndromes stay fixed.
[Step-by-step walkthrough](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/08_steane_vs_knill.md) ·
[Runnable Julia example](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/08_steane_vs_knill.jl)

## Fault-tolerant logical teleportation

`steane_teleport(code, state; block=1)` moves the selected encoded qubit
onto a fresh seven-qubit receiver. The receiver takes the source block's
position in the returned register, so subsequent logical gates use the same
block number. If the source was entangled with another block, the receiver
inherits that entanglement.

The circuit uses the source and two new Steane blocks.

1. Prepare the sender in logical plus and the receiver in logical zero with
   `steane_prepare`. A transversal CNOT from sender to receiver makes the
   logical Bell pair ``(|0_L 0_L\rangle + |1_L 1_L\rangle)/\sqrt{2}``.
2. Apply a transversal CNOT from source to sender. Destructively measure the
   source in X and the sender in Z. Decode each seven-bit word with
   `steane_readout` to obtain the bits `x = result.x_readout.outcome` and
   `z = result.z_readout.outcome`.
3. Before feed-forward, the receiver holds ``X_L^z Z_L^x |\psi_L\rangle``.
   Apply logical X if `z == 1`, then logical Z if `x == 1`. For example,
   `(x, z) = (1, 0)` calls for Z alone. Every branch returns the same
   logical state up to a global phase.

```@example logical_teleportation
using BlueTangle, LinearAlgebra
code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
result = steane_teleport(code, code.encode(logical))
fidelity = abs2(dot(logical, code.decode(result.state)))
@assert get_N(result.state) == 7 && isapprox(fidelity, 1; atol=1e-9)
(x=result.x_readout.outcome, z=result.z_readout.outcome, fidelity=fidelity)
```

Here `code.encode` supplies a known input and `code.decode` checks the
output. The two resource preparations, Bell measurement and conditional
corrections are physical circuits within the simulation. Vectors and MPS
inputs retain their respective output representations. The joint circuit uses
an MPS, with `cutoff` controlling its numerical truncation.

Both CNOT layers couple matching positions across blocks. A single faulty
CNOT in either layer can affect only one position in each block, even if
both operands acquire a Pauli error. The Hamming decoder corrects
one changed bit in each measured word before its parity controls a logical
correction. Thus one incoming Pauli on the source is removed by an otherwise
ideal transfer. With a clean input, one circuit fault can leave a correctable
physical error on the receiver. For example, a fault on a receiver wire
after the final correction is still present in `result.state`. Classical
decoding and control are assumed reliable. This use of an encoded Bell
measurement for recovery is described by [Aliferis, Gottesman and Preskill,
§7.2.3 and Fig. 8](https://preskill.caltech.edu/pubs/preskill-2006-threshold.pdf).

The single-fault example inserts Y on source wire 3. Both readouts identify
wire 3, even as their logical outcomes vary from run to run.
[Run the example](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/07_logical_teleportation.jl).

To simulate stochastic faults, pass `noise`, `prep_error` and
`measurement_error` as in the Shor examples above. Resource preparation can
raise `QECProtocolFailure` if its retry bounds are exhausted.

## Worked example: noisy syndrome extraction

Before running the resource factory, follow one small syndrome cycle:

```sh
julia --project=. examples/qec/05_noisy_syndrome_cycle.jl
```

The script first prepares logical plus through the physical preparation
circuit, inserts Y on data wire 3, and corrects it with Shor extraction.
The syndrome histories identify the physical defect, while the decoded
fidelity checks preservation of the logical state. Decoding here diagnoses a
simulation; it is not a step in the noisy operational circuit.
For Y₃ the six-bit syndrome is `[1,0,1,1,0,1]` in this constructor's check
order, and two identical records precede recovery. A one denotes a measured
check eigenvalue of −1.

Next, one deliberately flipped cat readout changes the first complete
syndrome. The next fault-free record disagrees with it, so recovery must wait
for another matching record. The printed history makes the stopping rule
visible: one misleading record is insufficient to trigger recovery.

Finally, a fresh noisy logical-zero preparation, transversal H, noisy Shor
round, and decoded logical X measurement form a complete Clifford cycle.
`gate_error`, `prep_error`, and `measurement_error` are editable near the top;
all default to `5e-4`. A readout bit is one stochastic trajectory, while
`QECProtocolFailure` is a separately reported heralded abort. The script does
not infer an error rate or threshold from that one trajectory. The
[learning path](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/README.md)
places this cycle between code-distance checks and magic-state distillation.

## T and T† by consuming magic states

Let `|A⟩ = (|0⟩ + exp(iπ/4)|1⟩)/sqrt(2)`. For data `α|0⟩ + β|1⟩`, a CNOT
from data to `|A⟩`, followed by Z measurement of the resource, gives one of
two data branches:

```math
m=0:\quad T|\psi\rangle/\sqrt{2},\qquad
m=1:\quad e^{i\pi/4}T^\dagger|\psi\rangle/\sqrt{2}.
```

Applying S for outcome one makes both branches T, up to an irrelevant global
phase. The encoded gadget uses seven transversal CNOTs, fault-tolerant logical
Z readout of the resource, and transversal conditional S. With `dagger=true`,
supply `|A†⟩` and the conditional correction is S†. This is the resource-state
approach to non-Clifford computation; resource purification is a separate task
from consumption, as in [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025).
The following zero-noise check isolates consumption by supplying an ideal
encoded input through `code.encode(target)`. The full algorithm prepares its
resource with the noisy factory.

```@example noisy_qec
target = apply(plus_state(1), Op("T", 1))
magic = code.encode(target)  # ideal resource for this consumption check
prepared = steane_prepare(:plus)
injected = steane_t(code, prepared.state, magic)
corrected = shor_qec_round(code, injected.state)
@assert abs2(dot(target, code.decode(corrected.state))) ≈ 1
(injection_outcome=injected.outcome, remaining_data_qubits=get_N(corrected.state))
```

The resource is a required argument. `steane_t` simulates the consumption
circuit with physical gate noise, measurement noise, and deterministic fault
callbacks. Separate gadgets with `shor_qec_round` to prevent physical
errors from accumulating. A logical Z error on the resource remains a logical
error after stabilizer correction, and is covered by a negative-control test.

## Worked algorithm: estimating a π/4 phase

Run from the repository root:

```sh
julia --project=. examples/qec/03_noisy_phase_estimation.jl
```

Each trial of this small Ramsey/phase-estimation algorithm first prepares and
distills a fresh encoded magic state with the noisy factory. It then prepares
logical `|+⟩`, consumes the accepted resource to apply T, corrects the data,
and reads logical X or Y. The ideal probabilities are

```math
P_X(0)=\frac{1+\cos\phi}{2},\qquad
P_Y(0)=\frac{1+\sin\phi}{2},\qquad \phi=\pi/4.
```

The sample averages estimate the two quadratures, and `atan(sin_phi, cos_phi)`
estimates the phase. The default two shots per basis demonstrate the complete
workflow, including resource accounting; more shots are needed for precise
phase statistics. The script reports completed and aborted shots, approximate 95%
Wilson intervals for the completed-shot zero probabilities, factory attempts,
and raw-state consumption. Those intervals remain broad even if both default
shots agree. They describe binomial sampling uncertainty; physical-model and
MPS truncation errors require separate assessment. Factory counts include
rejected attempts and work in aborted trials; probability and
phase estimates are conditioned on completed shots. Edit `shots`, the physical
error probabilities, `raw_error`, the retry bound, and `cutoff` at the top.

The factory runs before the computational data is prepared. Its physical peak
is 47 wires, including five Shor ancillas, while the entangled MPS contains at
most 42 wires. The script uses no ideal encoded magic input or ideal recovery.
`raw_error` adds an independent Z after each raw physical T; gate, preparation,
and readout errors are simulated separately throughout the factory and
computation. The printed `distillation15_statistics` values assume perfect
Clifford operations and serve only as a reference. The finite noisy run is not
a threshold estimate or evidence of an advantage over an unencoded circuit.

## Validation

An independent binary propagation test follows the Shor schedule and
adaptive stopping rule. It checks all 2,160 single-location Pauli faults on a
clean encoded input, all 21 incoming single-qubit Paulis with perfect recovery,
and all possible initial projection sectors of zero/plus preparation. It also
compares representative histories with statevector trajectories. The
single-fault cases require at most four syndrome rounds.

These recovery claims use the default Steane decoder. A custom decoder is
checked for syndrome consistency. A recovery can match the syndrome and still
leave a logical error, so custom decoders require separate validation.

The teleportation audit starts with the Bell-pair CNOT after the two resource
preparations. Across the four feed-forward branches, it propagates 1,176
single-location Pauli faults. Each flips at most one bit per measured word and
affects at most one receiver qubit. A separate trajectory test teleports one
half of an entangled state and checks the joint output.

The injection tests compare T/T† with the intended logical action, including an
entangled input, both feed-forward branches, physical CNOT/input/resource/
readout/correction faults, and a logical-resource-error negative control.
These checks establish the stated finite distance-three fault model; they do
not extend it to arbitrary multi-fault trajectories or unmodelled noise.
The [factory guide](magic_factory.md) distinguishes this inner-code protection
from the outer 15-to-1 filter, and derives its ideal-Clifford error formula.

```@docs
shor_qec_round
shor_syndrome_circuit
steane_prepare
steane_teleport
steane_t
steane_measure
steane_readout
QECProtocolFailure
```
