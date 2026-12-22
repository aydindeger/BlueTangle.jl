# Noisy Fault-Tolerant Gadgets

This guide moves from ideal projections (`qec_round`) to **circuit-level physical gadgets** on the distance-3 Steane `[[7,1,3]]` code: verified Shor cat extraction, two-ancilla flagged recovery, physical `|0_L⟩`/`|+_L⟩` preparation, Hamming-decoded logical readout, Steane vs. Knill recovery, logical teleportation, and logical `T`/`T†` magic-state consumption.

All gadgets share a single physical noise interface:

| Keyword | Meaning |
|:--|:--|
| `noise` | `NoiseModel` applied after physical gates (for `depolarizing`, each operand fails with probability `p`) |
| `prep_error` | Probability of `X` immediately after each fresh physical `\|0⟩` preparation |
| `measurement_error` | Probability of a flipped physical `MZ` outcome (modeled as `X` just before measurement) |
| `fault` | Optional callback `(loc -> Op or Vector{Op})` injecting deterministic Pauli faults by location tag |

Idle noise, leakage, and classical-control faults are excluded unless added explicitly. Exhausting syndrome or cat retry bounds raises [`QECProtocolFailure`](@ref).

---

## Step 1 — Verified Shor syndrome extraction (`shor_qec_round`)

A bare syndrome ancilla controlling four data CNOTs can hook a single ancilla fault onto two data qubits (see `examples/qec/02_fault_propagation.jl`). Shor extraction prevents this in two ways:
1. **Verified 4-qubit cat states:** Prepare `(|0000⟩ + |1111⟩)/√2` via `H₁, CX₁₂, CX₁₃, CX₁₄` and verify `Z₁Z₂` with a 5th ancilla before touching the data; discard and retry on outcome `1`. Each cat qubit then interacts with exactly one data wire.
2. **Repeated-syndrome stopping rule:** Measure complete 6-bit syndromes until **two consecutive records agree** before applying recovery ([Tansuwannont, Pato & Brown](https://arxiv.org/abs/2208.05601)).

```@example noisy_qec
using BlueTangle, LinearAlgebra

code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
damaged = apply(code.encode(logical), Op("Y", 3))

# Zero-noise ancilla circuit check
result = shor_qec_round(code, damaged)
@assert get_N(result.state) == 7 && abs2(dot(logical, code.decode(result.state))) ≈ 1

# Deterministic fault callback: corrupt cat #1 before verification -> rejected & retried
fault = loc -> (
    loc.stage == :cat_encode && loc.round == 1 && loc.check == 1 &&
    loc.attempt == 1 && loc.op.name == "CX" && loc.op.target_qubit == code.n + 3
) ? Op("X", code.n + 1) : Op[]
checked = shor_qec_round(code, code.encode(logical); fault=fault)
@assert checked.attempts[1][1] == 2
(syndromes=result.history, cat_attempts_with_fault=checked.attempts[1])
```

Run the interactive noisy cycle walkthrough:
```sh
julia --project=. examples/qec/04_noisy_syndrome_cycle.jl
```

### Flagged recovery with two ancillas

For a single Steane block, `steane_flag_round` measures all three X and three Z stabilizers. Each measurement uses a syndrome ancilla and a flag that warns of correlated data errors. Any nonzero result triggers one complete unflagged repeat. The decoder uses the fresh syndrome and the identity of the flagged check to select a physical Pauli recovery. The block stays available for further gates.

```@example noisy_qec
r = steane_flag_round(damaged)
@assert r.repeated && abs2(dot(logical, code.decode(r.state))) ≈ 1
(r.first_syndrome, r.flags, r.syndrome, [(op.name, op.qubit) for op in r.recovery])
```

With a clean input and at most one circuit fault, a repeat can only be triggered once the fault has occurred. With one incoming error and ideal extraction, the repeated syndrome identifies that error. In a noisy simulation the repeat and physical recovery gates can also fail. [Example 10](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/10_steane_flag_tomography.jl) compares both paths immediately before destructive tomography.

---

## Step 2 — Physical preparation and destructive logical readout

- `steane_prepare(:zero | :plus; noise, prep_error, measurement_error, backend)` prepares 7 physical qubits and projects into the code space with verified Shor rounds (no ideal encoder).
- `steane_measure(code, state; block=1, basis=:Z | :X, ...)` measures all 7 physical wires, runs classical Hamming decoding (`steane_readout`) to tolerate one input or readout bit flip, and reports the corrected parity as `.outcome`.

```@example noisy_qec
prepared = steane_prepare(:plus)
@assert abs2(dot(plus_state(1), code.decode(prepared.state))) ≈ 1

readout = steane_measure(code, prepared.state; basis=:X)
@assert readout.outcome == 0 && length(readout.state) == 1
(raw_bits=readout.bits, corrected_bits=readout.corrected_bits)
```

---

## Step 3 — [Steane vs. Knill recovery on the same input](@id steane-vs-knill)

Suppose wire 3 of a Steane block suffers a physical `Y₃ = i X₃ Z₃`:
- **Steane recovery (in-place):** Couples data to encoded `|+_L⟩` (Z readout senses X errors) and `|0_L⟩` (X readout senses Z errors). Clean data leaves both ancillas unaffected on the logical subspace (`X_L|+_L⟩ = |+_L⟩` and `|0_L⟩` control does nothing), so reading out both ancillas reveals the syndrome while preserving logical amplitudes.

| Measured ancilla | Raw word | Ones on (1,2,3,4) | Ones on (1,2,5,6) | Ones on (1,3,5,7) | Syndrome |
|:--|:--|:--|:--|:--|:--|
| Plus in Z (senses X) | `0001001` | 1 | 0 | 1 | `101` |
| Zero in X (senses Z) | `0111010` | 3 | 2 | 1 | `101` |

Checks 1 and 3 are odd (shared wires 1, 3) and check 2 is even (excludes wire 1), pinpointing **wire 3** for both `X` and `Z` → apply a single physical `Y₃` in place.

```@example steane_vs_knill
using BlueTangle, LinearAlgebra

code = steane_code()
z_record = steane_readout([0, 0, 0, 1, 0, 0, 1]) # syndrome 101 -> wire 3
x_record = steane_readout([0, 1, 1, 1, 0, 1, 0]) # syndrome 101 -> wire 3
recovery = steane_decoder(code)(vcat(x_record.syndrome, z_record.syndrome))
@assert only(recovery).name == "Y" && only(recovery).qubit == 3

encoded = code.encode(normalize(ComplexF64[1, 0.2 + 0.7im]))
fid = abs2(dot(encoded, apply(apply(encoded, Op("Y", 3)), recovery)))
@assert fid ≈ 1
(recovery=(only(recovery).name, only(recovery).qubit), fidelity=fid)
```

- **Knill recovery (teleportation):** Consumes the damaged source in a transversal Bell measurement with one half of an encoded Bell pair. In a matching `Y₃` shot, raw source X (`0111101`) and sender Z (`1110001`) both yield syndrome `101` → flip bit 3 classically to obtain `0101101` (4 ones → `m_X = 0`) and `1100001` (3 ones → `m_Z = 1`), instructing **logical `X_L`** on the fresh receiver block.

Follow the complete bit-by-bit comparison:
[Walkthrough (`06_steane_vs_knill.md`)](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/06_steane_vs_knill.md) ·
[Runnable script (`06_steane_vs_knill.jl`)](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/06_steane_vs_knill.jl).

---

## Step 4 — Fault-tolerant logical teleportation (`steane_teleport`)

`steane_teleport(code, state; block=1)` executes the 3-block Knill circuit:
1. Prepare a logical Bell pair on fresh sender/receiver blocks via `steane_prepare` and transversal `CX`.
2. Couple source → sender with transversal `CX`, then destructively measure source in `X` (`x`) and sender in `Z` (`z`).
3. Apply logical `X` if `z == 1` and logical `Z` if `x == 1` on the fresh receiver.

```@example logical_teleportation
using BlueTangle, LinearAlgebra

code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
result = steane_teleport(code, code.encode(logical))
fid = abs2(dot(logical, code.decode(result.state)))
@assert get_N(result.state) == 7 && isapprox(fid, 1; atol=1e-9)
(m_x=result.x_readout.outcome, m_z=result.z_readout.outcome, fidelity=fid)
```

Run the single-fault teleportation example: `julia --project=. examples/qec/05_logical_teleportation.jl`.

---

## Step 5 — Logical `T` and `T†` by magic-state injection (`steane_t`)

Given an encoded magic resource `|A⟩ = T|+⟩ = (|0⟩ + e^{iπ/4}|1⟩)/√2`, a transversal CNOT from data `α|0⟩ + β|1⟩` to `|A⟩` followed by logical `Z` measurement yields:

```math
m = 0:\quad T|\psi\rangle/\sqrt{2}, \qquad m = 1:\quad e^{i\pi/4} T^\dagger |\psi\rangle/\sqrt{2}.
```

Applying transversal `S` when `m = 1` produces `T|ψ⟩` in both branches (up to global phase):

```@example noisy_qec
target   = apply(plus_state(1), Op("T", 1))
magic    = code.encode(target) # ideal resource to isolate consumption; see magic_factory.md for noisy distillation
prepared = steane_prepare(:plus)
injected = steane_t(code, prepared.state, magic)
repaired = shor_qec_round(code, injected.state)
@assert abs2(dot(target, code.decode(repaired.state))) ≈ 1
(injection_outcome=injected.outcome, remaining_qubits=get_N(repaired.state))
```

Pass `dagger=true` with `|A†⟩` to apply logical `T†` (conditional correction `S†`). Separate consecutive gadgets with `shor_qec_round`, and obtain noisy distilled resources from `steane_distill15` ([Codes & magic-state factories](magic_factory.md)).

### Complete end-to-end algorithm: estimating a π/4 phase
Run the full noisy factory → `steane_t` → `shor_qec_round` → Ramsey readout workflow:
```sh
julia --project=. examples/qec/08_noisy_phase_estimation.jl
```
For `T|+⟩`, the ideal logical `X` and `Y` zero-outcome probabilities are:
```math
P_X(0) = \frac{1 + \cos\phi}{2}, \qquad P_Y(0) = \frac{1 + \sin\phi}{2}, \qquad \phi = \frac{\pi}{4}.
```
Each trial distills a fresh magic state (47-wire physical peak, 42-wire entangled MPS), estimates both quadratures, and reports completed/aborted shots, 95% Wilson intervals, and raw-state counts.

> **What the tests establish.** Starting with a clean input, the Shor test propagates 2,160 single-location Pauli faults on the 288-location reference schedule. All cases reach syndrome agreement within four rounds. In 102 cases a nonzero syndrome remains, but ideal recovery restores the logical state in every case. The teleportation test checks 1,176 faults across four feed-forward branches after sender and receiver preparation. It checks that each measured word has at most one flipped bit and the receiver has at most one physical error. Separate `steane_t` tests cover single-fault containment and a faulty logical resource.

---

## Reference

```@docs
shor_qec_round
shor_syndrome_circuit
steane_flag_round
steane_flag_circuit
steane_prepare
steane_teleport
steane_t
steane_measure
steane_readout
QECProtocolFailure
```
