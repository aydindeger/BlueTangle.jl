# Backends

BlueTangle separates **circuit description** (`Op` vectors, tuple shorthands like `[("H", 1), ("CX", 1, 2)]`, or mixed lists) from **simulation representation**. Run the exact same circuit across five backends either by passing `backend=...` to `apply`, `measure`, `sample`, and `shadow`, or by passing an initialized state (`zero_state(N; backend=...)`, `plus_state`, `product_state`, etc.).

## Quick comparison

| Backend (aliases) | Representation | Best scale | Noise & measurements | Key options |
|:--|:--|:--|:--|:--|
| `:statevector` (`:state`, `:sv`) | `SparseVector` / `Vector` (`2^N`) | `N ≲ 18–20` | Single stochastic trajectory | `pars` |
| `:density_matrix` (`:density`, `:dm`, `:rho`) | `Matrix` / `SparseMatrixCSC` (`4^N`) | `N ≲ 10–12` | Exact Kraus sum; `track_measurements=true` conditions on sampled bits | `pars` |
| `:tensor` (`:mps`, `:tn`) | `ITensorMPS.MPS` (`O(N χ²)`) | Large `N`, small `χ` (1D area-law) | Single stochastic trajectory | `cutoff`, `maxdim`, `pars` |
| `:camps` (`:clifford_mps`) | `CliffordTableau` + `MPS` (`O(N²) + O(N χ²)`) | Large `N`, Clifford-rich / QEC / moderate `T` | Single trajectory (Pauli noise at zero MPS cost) | `cutoff`, `maxdim`, `disentangle`, `nsweeps` |
| `:phasepoly` (`:phase_poly`) | Affine permutations + phase polynomials (optional extension) | Large `N` (`N ≥ 80`) single-branch | **Noiseless & measurement-free only** | `max_h`, `max_cccz`, `max_ccs`, `max_nonzeros` |

### Which backend should I choose?
1. **Exact noise averages or purities (`N ≲ 10–12`)?** Use `:density_matrix`.
2. **Exact amplitudes, automatic differentiation, or small references (`N ≲ 18–20`)?** Use `:statevector`.
3. **Large `N` with 1D local entanglement and continuous rotations?** Use `:mps` (`:tensor`) and check convergence in `cutoff`/`maxdim`.
4. **Large `N` with nonlocal Cliffords, stabilizer QEC, or Clifford+`T` circuits?** Use `:camps`.
5. **Large `N` noiseless Clifford+`T`/phase-polynomial circuit with leading/trailing Hadamards?** Load `PhasePoly` and use `:phasepoly`.

### Side-by-side verification

```@example backends_overview
using BlueTangle

ops = [("H", 1), ("T", 1), ("CX", 1, 2), ("RY(0.7)", 3), ("CZ", 2, 3)]

sv   = apply(ops; backend=:statevector)
rho  = apply(ops; backend=:density_matrix)
mps  = apply(ops; backend=:mps, cutoff=1e-12)
st_c = apply(ops; backend=:camps, cutoff=1e-12)

for s in (rho, mps, st_c)
    @assert isapprox(expect(s, "Z"), expect(sv, "Z"); atol=1e-12)
    @assert isapprox(correlation(s, "X,Z", [1, 3]), correlation(sv, "X,Z", [1, 3]); atol=1e-12)
end

Dict(bk => round.(measure(ops, 10_000; backend=bk).expect; digits=2)
     for bk in (:statevector, :density_matrix, :tensor, :camps))
```

---

## [Statevector (`:statevector`)](@id backend-statevector)

Evolves a normalized `2^N` amplitude vector via matrix-free local gate kernels (preserving exact relative and global phase). Each `apply` call follows one sampled noise/measurement trajectory; `measure(ops, shots)` runs fresh independent trajectories per shot.

```@example backends_sv
using BlueTangle

ops = [("H", 1), ("CX", 1, 2), ("T", 2)]
sv = apply(ops; backend=:statevector)

exact_m = measure(sv) # exact probabilities (omit shots)
@assert exact_m.bitstr == [0, 3] && exact_m.sample ≈ [0.5, 0.5]

final_sv, bits = apply(zero_state(2), [ops; ("MZ", 1); ("MZ", 2)]; track_measurements=true)
@assert bits[1] == bits[2]
(amplitudes=Vector(sv), record=bits)
```

- **Strengths:** Universal gate/operation support, exact amplitudes and `ForwardDiff` gradients, zero truncation error, fast sparse evolution for large sparse states.
- **Limits:** Dense memory scales as `O(2^N)` (~16 MB at `N = 20`); noisy ensemble averages require Monte Carlo shots (`1/√shots` scaling).

---

## [Density matrix (`:density_matrix`)](@id backend-density-matrix)

Evolves a `2^N × 2^N` density matrix deterministically via local matrix-free conjugation and exact Kraus sums `∑ K_m ρ K_m†`:

- `apply(rho, ops; noise=nm)` sums both noise and **unobserved** measurement branches.
- `apply(rho, ops; noise=nm, track_measurements=true)` **conditions** on sampled measurement outcomes while keeping noise deterministic.
- `measure(ops, shots; backend=:density_matrix, options=Options(noise=nm))` evolves `ρ` once and draws all `shots` when no mid-circuit measurements, twirling, or callbacks are present.

```@example backends_dm
using BlueTangle, LinearAlgebra

nm = NoiseModel(Noise1("amplitude_damping", 0.3), Noise2("depolarizing", 0.1))
ops = [("H", 1), ("CX", 1, 2)]

rho = apply(ops; backend=:density_matrix, noise=nm)
rho_unobs = apply(zero_state(2; backend=:density_matrix), [ops; ("MZ", 1)])
cond_rho, bits = apply(zero_state(2; backend=:density_matrix), [ops; ("MZ", 1)]; track_measurements=true)

@assert tr(rho) ≈ 1
@assert real(tr(rho_unobs^2)) ≈ 0.5 # mixed over {00, 11}
@assert real(tr(cond_rho^2)) ≈ 1.0  # pure conditioned on observed bit
(noisy_Z=round.(expect(rho, "Z"); digits=4),
 noisy_purity=round(real(tr(rho^2)); digits=4),
 conditioned_bit=bits)
```

- **Strengths:** Exact shot-noise-free noise channels, differentiable noisy VQE, purities, partial traces, and deterministic ensemble `qec_round`.
- **Limits:** `O(4^N)` memory and runtime (`N ≲ 10–12`); not used for `shadow` (which requires shot trajectories).

---

## [Matrix Product States (`:tensor` / `:mps`)](@id backend-mps)

Stores a pure state as an `ITensorMPS.MPS` chain of rank-3 tensors (`O(N χ²)` memory, `O(χ³)` two-qubit gate cost, where `χ = maxlinkdim(psi)`). Control truncation via `cutoff` (discarded squared singular-value weight) and `maxdim` (bond cap).

```@example backends_mps
using BlueTangle

# 30-qubit 1D brickwall circuit (2^30 amplitudes — infeasible for :statevector)
N = 30
ops = Op[]
for q in 1:N;           push!(ops, Op("RY(0.35)", q));   end
for q in 1:2:(N - 1);   push!(ops, Op("CX", q, q + 1));  end
for q in 2:2:(N - 1);   push!(ops, Op("CZ", q, q + 1));  end

psi = apply(zero_state(N; backend=:mps), ops; cutoff=1e-12, maxdim=32)
@assert get_N(psi) == 30 && maxlinkdim(psi) <= 4

m = measure(psi, 500)
(qubits=get_N(psi), bond_dim=maxlinkdim(psi),
 mid_cut_entropy=round(entanglement_entropy(psi); digits=4),
 Z15=round(expect(psi, "Z", 15); digits=4),
 sampled_Z15=round(m.expect[15]; digits=3))
```

Subsystem classical shadows run directly on MPS without forming a `2^N` statevector:

```@example backends_mps
ghz_ops = [("H", 1), ("CX", 1, 2), ("CX", 2, 3), ("CX", 3, 4)]
rho_14 = shadow(ghz_ops, 2000; qubits=[1, 4], backend=:mps, cutoff=1e-12, maxdim=16)
@assert size(rho_14) == (4, 4)
round.(real.(Matrix(rho_14)); digits=2)
```

- **Strengths:** Scales to tens/hundreds of qubits for 1D low-entanglement circuits, monitored trajectories, and subsystem shadows.
- **Limits:** Nonlocal or volume-law Clifford entanglement drives `χ → 2^{N/2}` (use `:camps` instead); always check convergence in `maxdim`/`cutoff`; `measure(psi)` without `shots` caps at `max_qubits = 16`.

---

## [Clifford-Augmented MPS (`:camps`)](@id backend-camps)

Separates stabilizer entanglement from non-Clifford ("magic") entanglement by writing:

```math
|\Psi\rangle = C |\phi\rangle,
```

where `state.tableau::CliffordTableau` tracks the Clifford frame `C` in `O(N²)` bits and `state.mps::ITensorMPS.MPS` stores the disentangled non-Clifford core `|\phi\rangle`.

### How CAMPS works in 4 steps
1. **Clifford gates (`O(N)` tableau update, zero MPS cost):** All 1q/2q Cliffords, exact `π/2` rotations, and Pauli noise channels update `C` directly without touching `|\phi\rangle`.
2. **Pauli pullback:** A non-Clifford rotation `exp(-i(θ/2)P)` acts on `|\phi\rangle` as `exp(-i(θ/2)P̃)` where `P̃ = C† P C`.
3. **Free-zero Pauli reduction (exact, zero bond growth):** Untouched `|0⟩` sites in `|\phi\rangle` absorb multi-qubit `P̃` support into `C`, collapsing `P̃` to weight 1 without growing `χ`.
4. **Two-qubit Clifford disentangling sweeps:** Across each bond, CAMPS searches the 19 left cosets of `C₁^{⊗2} \ C₂`, moving any entropy-reducing Clifford `D` into `C ← C D†` while keeping `C|\phi\rangle` invariant.

| Keyword | Default | Role |
|:--|:--|:--|
| `cutoff` | `1e-12` | Singular-value truncation threshold |
| `maxdim` | `nothing` | Optional bond cap on `state.mps` (`nothing` = uncapped) |
| `disentangle` | `true` | Enable free-zero reduction and 2q Clifford disentangling sweeps |
| `nsweeps` | `2` | Maximum left/right disentangling sweeps per non-Clifford gate |

### Step 1 — Compress a nonlocal Clifford+`T` circuit vs. `:mps`

```@example backends_camps
using BlueTangle, Random

rng = MersenneTwister(7)
N = 10
ops = Op[]
for _ in 1:10
    for q in 1:N; push!(ops, Op(rand(rng, ("H", "S")), q)); end
    perm = randperm(rng, N)
    for k in 1:2:(N - 1); push!(ops, Op("CX", perm[k], perm[k + 1])); end
    push!(ops, Op("T", rand(rng, 1:N)))
end

sv        = apply(zero_state(N), ops)
mps_plain = apply(zero_state(N; backend=:mps), ops; cutoff=1e-12)
st_camps  = camps(ops; N=N, cutoff=1e-12, disentangle=true, nsweeps=2)
st_nodis  = camps(ops; N=N, cutoff=1e-12, disentangle=false)

@assert fidelity(st_camps, sv) ≈ 1 && maxlinkdim(st_camps) == 1
(plain_mps_chi=maxlinkdim(mps_plain), camps_nodis_chi=maxlinkdim(st_nodis),
 camps_chi=maxlinkdim(st_camps), fidelity=fidelity(st_camps, sv))
```

When extra non-Clifford gates push past `N`, magic entanglement grows in `state.mps`; compare two `maxdim` caps to verify convergence:

```@example backends_camps
more_ops = copy(ops)
for _ in 1:3
    for q in 1:N; push!(more_ops, Op(rand(rng, ("H", "S")), q)); end
    perm = randperm(rng, N)
    for k in 1:2:(N - 1); push!(more_ops, Op("CX", perm[k], perm[k + 1])); end
    push!(more_ops, Op("T", rand(rng, 1:N)))
    push!(more_ops, Op("T", rand(rng, 1:N)))
end
sv_more = apply(zero_state(N), more_ops)
st_chi2 = camps(more_ops; N=N, maxdim=2, cutoff=1e-12)
st_chi8 = camps(more_ops; N=N, maxdim=8, cutoff=1e-12)
@assert maxlinkdim(st_chi2) <= 2 && maxlinkdim(st_chi8) <= 8
(chi2_fid=round(fidelity(st_chi2, sv_more); digits=5),
 chi8_fid=round(fidelity(st_chi8, sv_more); digits=5))
```

### Step 2 — Noisy trajectories, feedback, and subsystem shadows

```@example backends_camps_api
using BlueTangle, LinearAlgebra

ops = [("H", 1), ("T", 1), ("CX", 1, 2), ("CX", 2, 3)]
nm = NoiseModel(Noise1("amplitude_damping", 0.25), Noise2("depolarizing", 0.1))

rho_exact = apply(ops; backend=:density_matrix, noise=nm)
m_camps   = measure(ops, 3000; backend=:camps, options=Options(noise=nm), cutoff=1e-12, maxdim=16)
rho_13    = shadow(ops, 3000; qubits=[1, 3], backend=:camps, cutoff=1e-12)

dyn_ops = [("H", 1), Op("MZ", 1; if0=Op("I", 2), if1=Op("X", 2)), ("RESET", 1), ("MZ", 1)]
_, bits = apply(dyn_ops; backend=:camps, track_measurements=true)
m_dyn   = measure(dyn_ops, 5; backend=:camps)
@assert bits[2] == 0 && all(r -> r[2] == 0, m_dyn.mid_measurements)
@assert isapprox(m_camps.expect, expect(rho_exact, "Z"); atol=0.08)
@assert size(rho_13) == (4, 4)
(camps_noisy_Z=round.(m_camps.expect; digits=3), exact_noisy_Z=round.(expect(rho_exact, "Z"); digits=3))
```

### Step 3 — 21-qubit Steane QEC at bond dimension 1

```@example backends_camps_qec
using BlueTangle

code = steane_code(3) # 21 physical qubits, 3 logical qubits
enc = code.encode(zero_state(3; backend=:camps))
enc = code.apply(enc, "H", 1)
enc = code.apply(enc, "CX", 1, 2)
enc = code.apply(enc, "CX", 2, 3)

damaged   = apply(enc, [("X", 3), ("Y", 11), ("Z", 19)])
recovered = qec_round(code, damaged; decoder=steane_decoder(code))
logical   = code.decode(recovered.state)

@assert get_N(enc) == 21 && maxlinkdim(recovered.state) == 1 && fidelity(recovered.state, enc) ≈ 1
(physical_qubits=get_N(enc), bond_dim=maxlinkdim(recovered.state),
 syndrome=recovered.syndrome, logical_XXX=correlation(logical, "X,X,X", [1, 2, 3]))
```

### Step 4 — Inspecting `clifford_ops` and converting states

Use [`clifford_ops`](@ref) to synthesize an `O(N²)` Clifford circuit for `state.tableau`, and `to_state`, `to_rho`, or `to_MPS` to materialize the state:

```@example backends_camps_qec
ops2 = [Op("H", 1), Op("T", 1), Op("CX", 1, 2), Op("S", 2)]
st2  = camps(ops2; N=2)
sv2  = apply(zero_state(2), ops2)

c_ops = clifford_ops(st2)
@assert same_up_to_global_phase(to_state(st2), sv2)[1]
@assert to_rho(st2) ≈ sv2 * sv2'
@assert abs2(inner(to_MPS(st2; cutoff=1e-12), sv2)) ≈ 1
(synthesized_clifford_gates=length(c_ops), mps_core_chi=maxlinkdim(st2))
```

!!! note "Global phase & limits"
    `CliffordTableau` tracks `C` up to a single global phase (`to_state` and `to_MPS` match up to global phase, while `to_rho`, `expect`, `correlation`, `fidelity`, `measure`, `sample`, `shadow`, and `qec_round` are exact). Non-Clifford ("magic") entanglement still grows once independent non-Clifford gates substantially exceed `N`; full-register dense `OpF` matrices above 2 qubits are unsupported. See [`examples/camps_clifford_t.jl`](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/camps_clifford_t.jl).

### [CAMPS API reference](@id CAMPS-API-reference)

```@docs
CAMPSState
CliffordTableau
camps
clifford_ops
```

### CAMPS references
- X. Qian, J. Huang, and M. Qin, *Phys. Rev. Lett.* **133**, 190402 (2024), [arXiv:2405.09217](https://arxiv.org/abs/2405.09217).
- S. Masot-Llima and A. García-Sáez, *Phys. Rev. Lett.* **133**, 230601 (2024), [arXiv:2403.08724](https://arxiv.org/abs/2403.08724).
- G. Lami, T. Haug, and J. De Nardis, *PRX Quantum* **6**, 010345 (2025), [arXiv:2404.18751](https://arxiv.org/abs/2404.18751).
- G. E. Fux, B. Béri, R. Fazio, and E. Tirrito, [arXiv:2410.09001](https://arxiv.org/abs/2410.09001) (2024).
- Z. Liu and B. K. Clark, [arXiv:2412.17209](https://arxiv.org/abs/2412.17209) (2024).

---

## [PhasePoly (`:phasepoly`)](@id backend-phasepoly)

Optional package extension based on affine basis permutations, phase polynomials, and quadratic Gauss sums. Install once and load `import PhasePoly`:

```julia
using BlueTangle
import PhasePoly

ops = [("H", 1), ("H", 2), ("CZ", 1, 2), ("T", 1)]
compact = phasepoly(ops)
expect(compact, "X")                # native Pauli expectation
correlation(compact, "X,Z", [1, 2])
amplitude(compact, [0, 1])          # exact amplitude & global phase

# Single-branch Pauli queries scale to 80+ qubits without building a 2^N vector
large = phasepoly([Op("H", q) for q in 1:80])
@assert expect(large, "X", 71) ≈ 1

# Unified backend=:phasepoly sampling & shadows
m = measure(ops, 2000; backend=:phasepoly, max_h=12, max_nonzeros=1 << 20)
```

- **Supported gates:** `H`, `X`, `Y`, `Z`, `S`, `SD`, `T`, `TD`, `HSP`, `HY`, `CX`/`CNOT`, `SWAP`, `CZ`, `CS`, `CSD`, `CT`, `CTD`, `CCZ`, `CCS`, `CCSdg`, single-qubit `P`/`U1`/`RZ` (`kπ/8`), and controlled `CP`/`P`/`U1`/`RZ` (`kπ/4`).
- **Limits:** Strictly noiseless and measurement-free; interior `H` gates branch as `2^h` (`max_h=12`); level-4 (`√T`) terms branch in expectations (`max_cccz=4`, `max_ccs=8`); `to_state`/`measure`/`sample`/`shadow` materialize a sparse vector guarded by `max_nonzeros=2^24`.
