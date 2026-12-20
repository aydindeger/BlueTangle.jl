# Codes, Distances, and Magic-State Factories

Stabilizer QEC repairs physical faults on already encoded states, while **magic-state distillation** filters logical errors out of imperfect non-Clifford resources (`|A⟩ = T|+⟩`) before they enter a logical `T` gadget.

---

## Step 1 — Built-in CSS codes & exact/bounded distance search

| Constructor | `[[n, k, d]]` | `(dX, dZ)` | Role |
|:--|:--|:--|:--|
| `shor_code()` | `[[9, 1, 3]]` | `(3, 3)` | Repetition-based code (distinct from Shor's verified-cat extraction method) |
| `steane_code()` | `[[7, 1, 3]]` | `(3, 3)` | Transversal Clifford blocks used across noisy gadgets and the encoded factory |
| `reed_muller_code()` | `[[15, 1, 3]]` | `(7, 3)` | Transversal `T` (`15` physical `TD` gates) underlying 15-to-1 distillation |

`code_distance` searches Pauli supports in increasing weight for operators that commute with every stabilizer and anticommute with at least one logical operator:

```@example code_distance
using BlueTangle

rm = reed_muller_code()

# Exact distance search (dX = 7, dZ = 3, witness Z₁Z₂Z₃)
exact = code_distance(rm; max_weight=7)
@assert exact.exact && exact.distance == 3 && (exact.dx, exact.dz) == (7, 3)

# Bounded search stopping at weight 2 proves lower_bound d >= 3
bounded = code_distance(rm; max_weight=2)
@assert bounded.distance === nothing && bounded.lower_bound == 3

(exact_d=(exact.distance, exact.dx, exact.dz),
 witness=[(op.name, op.qubit) for op in exact.witness],
 bounded_lower=bounded.lower_bound)
```

Run the code-comparison walkthrough: `julia --project=. examples/qec/03_codes_and_distance.jl`.

---

## Step 2 — 6-wire physical 15-to-1 distillation reference (`distill15`)

Using Litinski's compressed Reed–Muller layout ([arXiv:1808.02892](https://arxiv.org/abs/1808.02892)), 15-to-1 distillation needs only **5 persistent wires** (wire 1 = output, wires 2–5 = four checks) plus **1 reusable raw-resource wire**:
1. Initialize the 5 persistent wires in `|+⟩`.
2. For each nonzero 4-bit column `j = (b₁, b₂, b₃, b₄) ∈ 1:15`, define the `Z` product
   ```math
   P_j = Z_1 Z_2^{b_1} Z_3^{b_2} Z_4^{b_3} Z_5^{b_4}.
   ```
   Compute `Pⱼ` onto wire 1 with CNOTs, consume one `raw_magic_state()` to apply `exp(-iπ Pⱼ / 8)`, and uncompute the CNOTs.
3. Summing `(-1)^(a⋅j)` over the 15 nonzero columns gives `15` for `a = 0000` and `−1` otherwise, leaving output `T†|+⟩`; measure wires 2–5 in `X` (accept only `0000`) and apply a final `S` to obtain `|A⟩ = T|+⟩`.

```@example factory_reference
using BlueTangle, LinearAlgebra

target = apply(plus_state(1), Op("T", 1))
raw = raw_magic_state()
@assert abs2(dot(target, raw.state)) ≈ 1
raw_stages = [(event.stage, event.op.name) for event in raw.trace]

reference = distill15()
@assert abs2(dot(target, reference.state)) ≈ 1 && reference.raw_states == 15
(raw_stages=raw_stages, attempts=reference.attempts,
 raw_states=reference.raw_states, checks=reference.syndromes)
```

### Ideal-Clifford acceptance and `35p³` error suppression
If each raw input has an independent `Z` defect with probability `p` (and Cliffords are ideal), all 15 single-defect and 105 double-defect patterns produce nonzero check XORs and are **rejected**. The smallest undetected patterns are 35 weight-3 triples (such as columns `1, 2, 3`, since `0001 ⊕ 0010 ⊕ 0011 = 0000`), yielding the [Bravyi–Kitaev](https://arxiv.org/abs/quant-ph/0403025) formulas (`q = 1 - 2p`):

```math
P_{\mathrm{accept}} = \frac{1 + 15q^8}{16}, \qquad
p_{\mathrm{out}} = \frac{1 + 15q^8 - q^{15} - 15q^7}{2(1 + 15q^8)} = 35p^3 + O(p^4).
```

```@example factory_reference
stats = distillation15_statistics(0.01)
@assert isapprox(stats.acceptance, 0.8600903336704239)
@assert isapprox(stats.output_error, 3.60876839653233e-5)
stats
```

Run the walkthrough (single-defect rejection, triple-defect failure, and probability table):
```sh
julia --project=. examples/qec/07_distillation_walkthrough.jl
```

---

## Step 3 — Encoded Steane 15-to-1 magic-state factory (`steane_distill15`)

`distill15` is an unencoded reference whose Clifford gates are unprotected. `steane_distill15` protects the entire distillation circuit on **five Steane `[[7,1,3]]` blocks** (using Gray-code column ordering so only 16 logical parity CNOTs are required):

1. Physically prepare 5 `|+_L⟩` blocks with `steane_prepare` and join them into a 35-wire MPS.
2. For each of the 15 Gray-code columns: toggle parity with transversal CNOTs, prepare a noisy raw encoded resource via `steane_raw_magic` (7 wires + 5 Shor ancillas), and consume it with `steane_t` (42-wire entangled MPS; **47-wire physical peak**).
3. Measure the 4 check blocks destructively in logical `X` (`steane_measure`); discard and retry if any check is nonzero.
4. Apply transversal `S` and a final noisy `shor_qec_round` to return a ready-to-consume 7-qubit encoded magic state.

```julia
using BlueTangle

p = 1e-5
noise = NoiseModel("depolarizing", p)
code  = steane_code()

# Distill one encoded magic state, then consume it in a noisy logical T gate
resource  = steane_distill15(; noise, prep_error=p, measurement_error=p, raw_error=0.01, max_attempts=20)
data      = steane_prepare(:plus; noise, prep_error=p, measurement_error=p)
injected  = steane_t(code, data.state, resource.state; noise, measurement_error=p)
corrected = shor_qec_round(code, injected.state; noise, prep_error=p, measurement_error=p)
readout   = steane_measure(code, corrected.state; basis=:X, noise, measurement_error=p)
```

### Practical notes
- **Resource accounting:** `resource.attempts`, `resource.raw_states`, `resource.history`, and `resource.trace` (tagged with `factory_attempt`, `component`, `block`, `resource`) count all discarded and aborted work. Exhausting `max_attempts` raises `QECProtocolFailure`.
- **MPS truncation:** Defaults to `cutoff = 1e-12` (uncapped bond dimension); verify numerical convergence by tightening `cutoff` separately from physical noise rates.
- **Full factory-to-algorithm demo:** Run `julia --project=. examples/qec/08_noisy_phase_estimation.jl` to execute fresh noisy factory trials feeding a Ramsey `π/4` phase estimation.

---

## Reference

```@docs
shor_code
reed_muller_code
code_distance
distillation15_supports
raw_magic_state
distill15
distillation15_statistics
steane_raw_magic
steane_distill15
```
