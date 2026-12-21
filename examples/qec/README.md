# Quantum Error Correction Learning Path

Steps 1–8 progress from an ideal encoded Bell pair to a noisy Clifford+T computation powered by a 15-to-1 magic-state factory. Step 9 is a standalone colour-code experiment. Run each script from the repository root (`julia --project=. examples/qec/<file>`). Every script prints its intermediate records and verifies its claims with `@assert`.

## Roadmap (`01` → `09`)

| Step | File | Core question | Representation & cost |
|:--|:--|:--|:--|
| 1 | [01_logical_bell.jl](01_logical_bell.jl) | How does a physical fault propagate through a transversal CNOT and get corrected? | 14-qubit statevector; fast |
| 2 | [02_fault_propagation.jl](02_fault_propagation.jl) | Why are transversal Cliffords single-fault tolerant while bare syndrome ancillas are not? | Binary Pauli propagation; instant |
| 3 | [03_codes_and_distance.jl](03_codes_and_distance.jl) | How do Shor, Steane, and Reed–Muller codes compare, and how is distance checked? | Support search + statevectors ≤ 15q |
| 4 | [04_noisy_syndrome_cycle.jl](04_noisy_syndrome_cycle.jl) | How do verified Shor cat ancillas and repeated syndromes handle circuit-level noise? | 7 data + 5 Shor ancillas; fast |
| 5 | [05_logical_teleportation.jl](05_logical_teleportation.jl) | How does Knill logical teleportation repair a physical error while transferring a qubit? | 3 Steane blocks (21q MPS); a few seconds |
| 6 | [06_steane_vs_knill.jl](06_steane_vs_knill.jl) ([notes](06_steane_vs_knill.md)) | How do Steane (in-place) and Knill (teleportation) recovery use the same syndrome differently? | 2–3 Steane blocks; a few seconds |
| 7 | [07_distillation_walkthrough.jl](07_distillation_walkthrough.jl) | Why does 15-to-1 distillation reject 1 raw error, fail on 3 aligned errors, and scale as `35p³`? | 6-wire reference circuit + exact formulas; fast |
| 8 | [08_noisy_phase_estimation.jl](08_noisy_phase_estimation.jl) | How does a complete noisy algorithm distill and consume fresh magic states per shot? | 42-wire entangled MPS (47q peak); slower |
| 9 | [09_one_bit_adder.jl](09_one_bit_adder.jl) | How does the `[[8,3,2]]` colour code detect errors in one-bit addition? | 8 data qubits and 2 reusable ancillas, statevector |

---

## Step-by-step guide

### Step 1 — Encoded Bell pair (`01_logical_bell.jl`)
```sh
julia --project=. examples/qec/01_logical_bell.jl
```
Encodes two logical qubits in two Steane blocks (`14` physical qubits), injects `X` on wire 2 before logical `CX`, shows it propagates to `X₂X₉` (still one error per block), corrects both blocks with `steane_decoder`, and continues with logical `S₁, H₂` and a second error/recovery round.

### Step 2 — Fault propagation & bare-ancilla hook error (`02_fault_propagation.jl`)
```sh
julia --project=. examples/qec/02_fault_propagation.jl
```
1. Audits all `147` single-gate Pauli faults in transversal `H₁, S₂, CX₁₂` using `propagate_pauli`, `pauli_syndrome`, and `logical_pauli` — `0` logical failures.
2. Injects one `X` fault on a bare syndrome ancilla and shows it hooks onto data wires 3 and 4, causing a **zero-syndrome logical `X` error** after recovery. This motivates verified cat extraction in Step 4.

### Step 3 — Codes and distance verification (`03_codes_and_distance.jl`)
```sh
julia --project=. examples/qec/03_codes_and_distance.jl
```
Compares `shor_code()` (`[[9,1,3]]`), `steane_code()` (`[[7,1,3]]`), and `reed_muller_code()` (`[[15,1,3]]` with `dX = 7, dZ = 3`), runs both exact and bounded `code_distance` searches, verifies ideal `Y` error recovery, and checks Reed–Muller transversal logical `T`.

### Step 4 — Noisy Shor syndrome cycle (`04_noisy_syndrome_cycle.jl`)
```sh
julia --project=. examples/qec/04_noisy_syndrome_cycle.jl
```
1. Prepares `|+_L⟩` physically (`steane_prepare`), injects `Y₃`, and recovers with `shor_qec_round`.
2. Flips a single cat-readout bit to show why two consecutive matching syndromes are required before recovery.
3. Runs a full stochastic cycle (`steane_prepare` → logical `H` → `shor_qec_round` → `steane_measure`) under editable `gate_error`, `prep_error`, and `measurement_error`.

### Step 5 — Logical teleportation (`05_logical_teleportation.jl`)
```sh
julia --project=. examples/qec/05_logical_teleportation.jl
```
Teleports a complex logical state carrying a physical `Y` fault (`steane_teleport`) onto a fresh receiver block. Both the source `X` and sender `Z` Hamming readouts pinpoint the damaged wire while preserving the logical amplitudes.

### Step 6 — Steane vs. Knill recovery (`06_steane_vs_knill.jl`)
```sh
julia --project=. examples/qec/06_steane_vs_knill.jl
```
Runs both protocols on the same damaged Steane block. Follow the accompanying [bit-by-bit walkthrough](06_steane_vs_knill.md) to trace the classical parity checks by hand.

### Step 7 — 15-to-1 magic-state distillation (`07_distillation_walkthrough.jl`)
```sh
julia --project=. examples/qec/07_distillation_walkthrough.jl
```
Uses the 6-wire physical reference circuit (`distill15`) to demonstrate:
1. A clean 15-input run (`syndromes = [0,0,0,0]`).
2. One defective raw input triggering rejection and retry (`2` attempts, `30` raw states).
3. Three aligned defects on columns `1, 2, 3` (`0001 ⊕ 0010 ⊕ 0011 = 0000`) slipping past all checks as a logical `Z` error.
4. Exact acceptance and `35p³` error scaling via `distillation15_statistics`.

### Step 8 — Full noisy factory & phase estimation (`08_noisy_phase_estimation.jl`)
```sh
julia --project=. examples/qec/08_noisy_phase_estimation.jl
```
Combines every component into a complete noisy Ramsey experiment estimating the `π/4` phase of `T|+⟩`: each trial distills a fresh magic state with `steane_distill15` (42-wire entangled MPS, 47-wire physical peak), prepares `|+_L⟩`, consumes the magic state with `steane_t`, runs `shor_qec_round`, and reads out logical `X` or `Y`. Edit `shots`, error rates, `factory_max_attempts`, and `cutoff` at the top of the script.

### Step 9 — One-bit addition with the `[[8,3,2]]` colour code (`09_one_bit_adder.jl`)
```sh
julia --project=. examples/qec/09_one_bit_adder.jl
```

The script follows [Wang et al., Fig. 1A–D](https://pmc.ncbi.nlm.nih.gov/articles/PMC11259164/#F1). It checks the reversible adder on all four inputs, then adds them in superposition with the logical, bare and encoded circuits. Read each output as `(a, low bit, carry)`. For example, `101` gives a sum of `2 × 1 + 0 = 2` for `1 + 1`. Each of `000`, `010`, `110` and `101` has ideal probability 1/4.

The encoded circuit applies a logical CCZ with eight physical `T` or `TD` gates. It reads the carry on two opposite faces and rejects shots when the readings disagree, a preparation check fails, the flag fires or the final Z parity is odd. The script reports both the fraction kept and how often the accepted sum is impossible for the observed `a`. Edit `shots`, `cx_error` and `readout_error` at the top to change the illustrative simulation.

A separate exact check inserts `X₆Y₀` just after CNOT `6→0` using the figure's wire labels. Both carry readings can flip together. The acceptance probability is 1/2, and every accepted sum is impossible. The noisy trials use the unmodified circuit with independent errors on the two CNOT operands.

To inspect all four circuits in the Julia REPL, run the following from the repository root. In panel D, `u` and `v` label the two reused ancillas.

```julia
include("examples/qec/09_one_bit_adder.jl")
plotq(adder; labels=["a", "b", "0"])
plotq(logical; labels=fill("+", 3))
plotq(bare)
plotq(encoded; labels=[string.(0:7); "u"; "v"], fold=110)
```

For derivations and API details, see [Overview](../../docs/src/qec.md) · [Noisy gadgets](../../docs/src/fault_tolerance.md) · [Codes & factories](../../docs/src/magic_factory.md).
