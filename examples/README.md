# BlueTangle Examples

Runnable scripts demonstrating BlueTangle's simulation backends and quantum error correction workflows. Run every script from the repository root:

```sh
julia --project=. examples/<path>
```

## Backends & Clifford+T Simulation

| Script | What it demonstrates |
|:--|:--|
| [camps_clifford_t.jl](camps_clifford_t.jl) | Step-by-step Clifford-Augmented MPS (`:camps`): bond-dimension compression vs. plain MPS on a nonlocal Clifford+T circuit, noisy trajectories & subsystem classical shadows, and 21-qubit Steane QEC at bond dimension 1 |

## Quantum Error Correction Track ([`examples/qec/`](qec/README.md))

Steps 1–8 progress from an ideal encoded Bell pair to a noisy 15-to-1 magic-state factory. Steps 9–12 cover colour-code arithmetic, Steane tomography, when to correct a live block, and minimal-ancilla Steane state preparation.

| Step | Script | Topic |
|:--|:--|:--|
| 1 | [qec/01_logical_bell.jl](qec/01_logical_bell.jl) | Encoded Bell pair, fault propagation across transversal CNOT, and ideal blockwise recovery |
| 2 | [qec/02_fault_propagation.jl](qec/02_fault_propagation.jl) | Exhaustive single-fault audit of transversal Cliffords vs. a bare-ancilla hook error |
| 3 | [qec/03_codes_and_distance.jl](qec/03_codes_and_distance.jl) | Comparing Shor `[[9,1,3]]`, Steane `[[7,1,3]]`, and Reed–Muller `[[15,1,3]]` codes and verifying distances |
| 4 | [qec/04_noisy_syndrome_cycle.jl](qec/04_noisy_syndrome_cycle.jl) | Verified Shor cat states, repeated-syndrome stopping rule, and a full noisy Clifford cycle |
| 5 | [qec/05_logical_teleportation.jl](qec/05_logical_teleportation.jl) | Fault-tolerant Knill logical teleportation removing a physical `Y` fault |
| 6 | [qec/06_steane_vs_knill.jl](qec/06_steane_vs_knill.jl) ([walkthrough](qec/06_steane_vs_knill.md)) | Side-by-side Steane in-place recovery vs. Knill teleportation on the same damaged qubit |
| 7 | [qec/07_distillation_walkthrough.jl](qec/07_distillation_walkthrough.jl) | 6-wire 15-to-1 magic-state distillation: single-defect rejection, triple-defect failure, and `35p³` scaling |
| 8 | [qec/08_noisy_phase_estimation.jl](qec/08_noisy_phase_estimation.jl) | Full noisy encoded factory (`steane_distill15`) → logical `T` injection → Shor recovery → Ramsey phase estimation |
| 9 | [qec/09_one_bit_adder.jl](qec/09_one_bit_adder.jl) | One-bit addition with a transversal logical CCZ, flagged readout, and a comparison of bare and postselected arithmetic errors |
| 10 | [qec/10_steane_flag_tomography.jl](qec/10_steane_flag_tomography.jl) | Flagged Steane preparation, logical S and X, Y, Z tomography with and without a live flagged recovery round |
| 11 | [qec/11_steane_depth.jl](qec/11_steane_depth.jl) | Logical error vs circuit depth for one or repeated flagged correction rounds |
| 12 | [qec/12_goto_steane_prep.jl](qec/12_goto_steane_prep.jl) | Goto's minimal-ancilla Steane `\|0_L⟩` (1 ancilla) and `\|H_L⟩` (2 Bell ancillas + ED) preparation, logical `R_Y(π/4)`, fault audits, and resource scaling |
