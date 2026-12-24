# Quantum Error Correction Learning Path

Steps 1–8 progress from an ideal encoded Bell pair to a noisy Clifford+T computation powered by a 15-to-1 magic-state factory. Steps 9–12 cover colour-code arithmetic, Steane tomography, the spacing of correction rounds, and minimal-ancilla Steane state preparation. Run each script from the repository root (`julia --project=. examples/qec/<file>`). Every script prints its intermediate records and verifies its claims with `@assert`.

## Roadmap (`01` → `12`)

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
| 10 | [10_steane_flag_tomography.jl](10_steane_flag_tomography.jl) | What changes when we correct a live Steane block between a logical S and tomography? | 7 data qubits, 1 syndrome ancilla and 1 flag, statevector and density matrix |
| 11 | [11_steane_depth.jl](11_steane_depth.jl) | How many logical gates justify a flagged round, and where should it go? | Exact probabilities over 256 Pauli classes |
| 12 | [12_goto_steane_prep.jl](12_goto_steane_prep.jl) | How few ancillas suffice for fault-tolerant Steane `\|0_L⟩` and `\|H_L⟩` preparation? | 8–14q statevectors, 256 Pauli classes, exact ED projection |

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

### Step 10 — Flagged Steane preparation, error correction and tomography

```sh
julia --project=. examples/qec/10_steane_flag_tomography.jl
```

The logical phase gate takes `|+_L⟩` to `(|0_L⟩ + i|1_L⟩)/√2`. Measuring only in Z would miss the phase change. The ideal Bloch vector moves from `(1, 0, 0)` to `(0, 1, 0)`, so the Y measurement tells us whether the phase has the right sign.

**Prepare and verify.** Starting with nine zeros, four Hadamards and nine CNOTs put data wires 1–7 into an equal superposition of all 16 Hamming codewords. This is `|+_L⟩`. Wire 8 checks its known logical X eigenvalue using `X₂X₃X₅`. For example, a Z on wire 4 after `CX(2,4)` spreads to `Z₃Z₄`, which flips this check because the operators overlap only on wire 3.

Wire 8 then measures the three Z parities on `1234`, `1256` and `1357`. Wire 9 protects each measurement using the [Chao–Reichardt flag circuit](https://arxiv.org/abs/1705.02329). The last check is shown below. Each ● controls a CNOT targeting ⊕.

```text
data 1       ───●──────────────────────────────────────
                │
data 3       ───┼───────────●──────────────────────────
                │           │
data 5       ───┼───────────┼─────●────────────────────
                │           │     │
data 7       ───┼───────────┼─────┼───────────●────────
                │           │     │           │
syndrome |0⟩ ───⊕─────⊕─────⊕─────⊕─────⊕─────⊕──[MZ]──
                      │                 │
flag     |0⟩ ─[H]─────●─────────────────●───[H]──[MZ]──
```

The two flag CNOTs cancel in a clean run. Inject a Z on the syndrome wire just after the CNOT from data wire 3. It propagates back to controls 5, 9 and 7. The syndrome still reads zero, but the final Hadamard on wire 9 turns its phase error into a one. The script checks that ignoring this flag would reverse the decoded Y result. **Keep a block only when all seven verification bits are zero.**

**Apply one gate and compare two paths.** BlueTangle implements `S_L` with seven physical `S†` gates. From the same simulated state immediately after this gate, one path goes directly to readout. The other passes through `steane_flag_round` before any basis rotation.

1. With fresh ancillas for each check, measure X on `1234`, `1256`, `1357`, then Z on the same supports. For an X check, wire 8 starts in `|+⟩` and controls CNOTs to the data and the flag. Read wire 8 in X and wire 9 in Z. The Z checks use the circuit above.
2. If all twelve recorded bits are zero, continue. Otherwise measure all six checks again without flags. This gives a fresh syndrome even if a fault occurred halfway through the first sweep. Keep every block that passed preparation.
3. Use the X checks to locate Z errors and the Z checks to locate X errors. A flag can change which correction matches the syndrome. For example, the fault illustrated above on the last Z check leaves `Z₅Z₇`. The new X syndrome `010` also fits `Z₆`. Flag 6 selects the pair, so the circuit applies physical `Z₅` and `Z₇` before readout. If several flags fire, the decoder uses the first, outside the single-fault guarantee.

**Measure.** Prepare fresh blocks for each setting. Each path uses the same transversal basis rotations and classical decoder.

| Observable | Logical rotation before measuring all seven wires in Z | Ideal mean |
|:--|:--|--:|
| X | H | 0 |
| Y | S† followed by H | +1 |
| Z | None | 0 |

For example, the word `0010000` fails checks `1234` and `1357`. Only wire 3 belongs to both of these and is absent from `1256`. Thus `steane_readout` uses syndrome `101` to restore `0000000`. Its even parity contributes +1. An odd corrected parity contributes −1.

**Reconstruct the state.** Average these signs separately to obtain `(x, y, z)`. The script prints the measured means and reconstructs `ρ_L = (I + xX + yY + zZ)/2`. If sampling pushes the vector outside the unit ball, it rescales it to unit length first. The reported fidelity describes the accepted ensemble. The script prints acceptance separately for each basis.

Edit `shots` in the script. Examples 10 and 11 share `gate_error`, `readout_error` and the preparation circuit in [steane_flag_prep.jl](steane_flag_prep.jl). The final checks insert one fault at a time. During preparation, each accepted state must agree with the ideal state up to a single-qubit Pauli and a global phase. During the logical gate and readout, the decoded means must remain unchanged. Multiple faults can still cause logical errors.

#### Full circuits

Open the [X circuit](../../docs/src/assets/figs/steane_flag_X.png), [Y circuit](../../docs/src/assets/figs/steane_flag_Y.png) or [Z circuit](../../docs/src/assets/figs/steane_flag_Z.png). These diagrams show direct readout. To see the inserted gates, plot `ec_circuits` for a clean round or `hook_circuits` for the injected fault, repeat and recovery. Each drawing shows one realized path through the adaptive circuit.

```julia
include("examples/qec/10_steane_flag_tomography.jl")
for path in (circuits, ec_circuits, hook_circuits), (basis, layers) in pairs(path)
    println("Logical $basis tomography")
    plotq(layers; labels=wire_labels, fold=110)
end

# Optional graphical rendering with PyPlot
using PyPlot
for (basis, layers) in pairs(ec_circuits)
    fig = plotq(layers; labels=wire_labels, backend=:pyplot, fold=38, show=false)
    savefigure(fig, "steane_$basis.png")
end
```

In the Y circuit, the seven physical `S†` gates implement the logical operation. The following seven physical `S` gates start the Y measurement. Although the phases cancel ideally, each gate can fail, so the noisy comparison retains both layers.

#### How much does the flag help?

For the target `|+i_L⟩`, a decoded Y result of −1 is an error. The ideal X and Z outcomes are evenly split. For direct readout, the final density-matrix calculation sums over noise and measurement outcomes, including the chance of misreading an ancilla. It computes the probability of a wrong Y result among accepted shots without finite-shot uncertainty.

| Implementation | Preparations kept | Wrong Y among those kept |
|:--|--:|--:|
| Bare qubit, H → S → S† → H → measure Z | 100% | 0.72908% |
| Steane encoder with decoded readout | 100% | 0.55653% |
| Same encoder with X and Z checks, flag wire removed | 92.652% | 0.38029% |
| Flagged Steane | 89.209% | 0.19211% |

These are simulated probabilities with independent 0.2% depolarizing noise per gate operand and 0.2% readout flips per bit. Initialization and resets are ideal. All three encoded circuits use the same seven-bit decoder. Adding the flag almost halves the remaining error, at a cost of about 3.44 percentage points in acceptance. Relative to the bare qubit, flagged preparation followed by direct readout reduces error by a factor of 3.80. This comparison includes noisy readout and averages 1.12 preparation attempts per accepted block.

#### Does a round right before measurement help?

At these noise rates the added round **increases** the conditional wrong-Y rate from about **0.19% to 1.09%**. The round has 36 extra CNOTs and 12 extra ancilla measurements even when every check passes. A repeat adds another 24 CNOTs and six measurements. The final decoder already handles one flipped bit for free. A live recovery can be useful when the block must survive for more gates, a different experiment.

The default 1,000 trials per basis are a tomography demonstration. To resolve rare wrong signs, run a larger Y-only comparison after including the example. Both simulated paths share the accepted preparation and noisy logical gate. Repeats and corrections use the same noise model and never reduce acceptance.

```julia
tomography(prepare, reset_pair, logical_s, (Y=readouts.Y,), 100_000, noise, readout_error)
```

### Step 11 — How often should we correct the Steane block?

```sh
julia --project=. examples/qec/11_steane_depth.jl
```

Starting from the same verified `|+_L⟩`, repeat the transversal logical S without cancelling any gates. Depth counts logical S layers. Include the noise on preparation, extraction, any repeat and recovery, rotations and readout. A depth of 0, 1, 2 or 3 modulo 4 gives a +X, +Y, −X or −Y target. The error is the probability of the wrong decoded sign for that target among accepted blocks.

[![Steane error vs depth and recovery interval](../../docs/src/assets/figs/steane_depth.png)](../../docs/src/assets/figs/steane_depth.png)

At the default 0.2% rates, **29 gates** is the first depth where one interior round helps. Apply it after gate 12. The error falls from 3.44364% to 3.40323%. A round after the last gate alone and recovery after every gate are both worse than direct readout throughout depths 1–300.

For 100 gates, the best fixed interval is 20. Recover after gates 20, 40, 60 and 80, then use the usual final decoder. The error falls from 17.60% to 12.44%. The preferred spacing depends on circuit length and the logical state at each check.

The calculation propagates single-location Pauli faults through the actual Clifford gates with `propagate_pauli` and combines their probabilities by XOR, including simultaneous faults. Each X or Z error pattern needs only its parity and three Hamming checks. The eight bits together label 256 classes. For an incoming error, the ideal stabilizers preserve that error and shift the recorded syndrome. The script sums the branches with and without a repeat, applying the same flag-aware decoder as `steane_flag_round`. No sampling is needed.

After including the script, `scan.one[d,k]` gives the error for one round after gate `k` and `scan.periodic[d,k]` for rounds after each multiple of `k` strictly below `d`. Use `1 ≤ k < d`. Here is a compact plot with the optional PyPlot backend.

```julia
using PyPlot
include("examples/qec/11_steane_depth.jl")
plot(1:max_depth, 100 .* scan.direct, label="No live correction")
plot(2:max_depth, 100 .* best_one[2:end], label="Best single interior round")
plot(1:max_depth, 100 .* fixed, label="Every $interval gates, omit final round")
xlabel("Logical S gates")
ylabel("Wrong decoded sign (%)")
legend()
```

### Step 12 — Minimal-ancilla fault-tolerant Steane state preparation (`12_goto_steane_prep.jl`)

```sh
julia --project=. examples/qec/12_goto_steane_prep.jl
```

Implements [Goto, *Scientific Reports* 6, 19578 (2016), Figs. 1–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4728394/), using the paper's Steane wire ordering (`IIIXXXX`, `XXIIXXI`, `XIXIXIX` and the corresponding Z checks; swapping `(1,2,3) ↔ (5,6,7)` recovers `steane_code()`).

**Single-ancilla `|0_L⟩` preparation (Fig. 1).** All three variants begin with the 8-CNOT Paetznick–Reichardt encoder. After the first six CNOTs, the intermediate stabilizers make every two-qubit error from those gates equivalent to a single-qubit error; only the last two CNOTs can create uncorrectable weight-2 `X` errors. Measuring just one stabilizer `ZIIIIZZ` with a single physical ancilla (Fig. 1c, 8 qubits total) detects every dangerous weight-2 `X` fault, while any correlated `Z` error back-propagated from the ancilla is degenerate with a single-qubit `Z` error on `|0_L⟩` and harmless under independent CSS decoding. Exhaustive single two-qubit Pauli fault audits verify:

| Method | Qubits | CNOTs | Rejected | Accepted & correctable | Uncorrectable |
|:--|--:|--:|--:|--:|--:|
| Bare 8-CNOT encoder | 7 | 8 | 0 | 92 | 28 |
| Fig. 1a (4 physical ancillas) | 11 | 21 | 212 | 103 | 0 |
| Fig. 1b (logical `\|0_L⟩` ancilla) | 14 | 23 | 224 | 121 | 0 |
| Fig. 1c (1 physical ancilla, Goto) | 8 | 11 | 88 | 77 | 0 |

**Logical CNOT benchmark (Fig. 2).** Under Goto's symmetric 15-Pauli two-qubit depolarizing model (`pe/15` per nonidentity pair, ideal single-qubit operations), the script cross-checks an exact 256-class Pauli channel against 8-qubit density-matrix evolution for Fig. 1c and simulates 10 repeated logical CNOTs with Knill error-correcting teleportation (4 `|0_L⟩` blocks per CNOT). At `pe = 10⁻³`, Fig. 1c achieves both the lowest logical error rate (`≈ 1.01 × 10⁻³`, `α ≈ 1009`) and the fewest physical qubits (`32.19` vs. `44.63` for Fig. 1a and `56.84` for Fig. 1b), with `O(pe²)` scaling across `pe`.

**Two-ancilla `|H_L⟩` magic-state preparation (Fig. 3) and `R_Y(π/4)` gate (Figs. 4–5).** Starting from `|H⟩ = R_Y(π/4)|0⟩` (the `+1` eigenstate of `H`), Fig. 3b applies an 11-CNOT non-fault-tolerant encoder, measures `H_L` with a two-qubit Bell ancilla (`CH` from wire 8 to `1..4` and wire 9 to `5..7`, unentangled by `CX(8,9)` and postselected on `MX(8) = 0`, `MZ(9) = 0`), and finishes with error-detecting Knill teleportation built from two Fig. 1c `|0_L⟩` blocks (`7 + 2 + 16 = 25` physical qubits, compared with `55` for the two-round 7-qubit cat-state circuit in Fig. 3a). Without the `H_L` check, `13` single two-qubit faults in the encoder slip past ideal error detection as wrong logical states; with Fig. 3b's Bell check, all `300` single two-qubit faults either reject (`276`) or yield exact `|H_L⟩` (`24`, `0` failures). Running 16 repeated logical `R_Y(π/4)` gates via Fig. 4 (`C(XZ)`, `MX → m`, conditional `Z^m` then `H^m`) confirms matching logical error rates (`≈ 3.6 × 10⁻⁴` at `pe = 10⁻³`, `O(pe²)`) at more than `2.2×` lower qubit cost (`25.9` vs. `58.2` physical qubits).

To inspect the circuits in the Julia REPL:

```julia
include("examples/qec/12_goto_steane_prep.jl")
plotq(prep_1c; labels=labels_1c)
plotq(prep_3b; labels=labels_3b, fold=110)
plotq(prep_3a_cat; labels=labels_3a_cat)
plotq(ry_physical; labels=["|H⟩", "|ψ⟩"])
```

For derivations and API details, see [Overview](../../docs/src/qec.md) · [Noisy gadgets](../../docs/src/fault_tolerance.md) · [Codes & factories](../../docs/src/magic_factory.md).
