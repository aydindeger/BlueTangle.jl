# Examples

This guide walks through **23 worked examples** organized into five progressive parts—starting from basic circuits and measurements, then moving through noise, mid-circuit feedback, entanglement and classical shadows, Hamiltonian evolution, error mitigation, layout routing, and monitored MPS circuits.

> **Plotting note:** `plotq(...)` prints boxed text diagrams with zero extra dependencies (`plotqt` renders text directly). For graphical figures (reproduced by `docs/generate_figures.jl`), install and load `PyPlot` and select `backend=:pyplot`.

---

## Part I — Building, Running & Plotting Circuits

### 1) GHZ Circuit

A Hadamard followed by two CNOTs prepares the three-qubit GHZ state `(|000⟩ + |111⟩)/√2`.

```@example ghz
using BlueTangle

# Step 1: Define the operations (tuple shorthand [("H", 1), ("CX", 1, 2), ("CX", 2, 3)] is equivalent)
ops = [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)]

# Step 2: Evolve |000⟩ and check GHZ correlations
state = apply(zero_state(get_N(ops)), ops)
@assert correlation(state, "Z,Z", [1, 2]) ≈ 1
@assert correlation(state, "X,X,X", [1, 2, 3]) ≈ 1

# Step 3: Inspect gate counts and circuit depth
get_stats(ops)
```

### 2) Measurement, Sampling, and Correlations

Continue from the GHZ circuit above to compare finite-shot sampling with exact density-matrix probabilities:

```@example ghz
# Step 1: Draw 1000 computational-basis shots
measurement = measure(ops, 1000)

# Step 2: Compare against exact probabilities (omit `shots` on a state)
rho = apply(zero_state(3; backend=:density_matrix), ops)
exact_measurement = measure(rho)

@assert correlation(measurement, [1, 2]) ≈ 1
@assert correlation(rho, "X,X,X", [1, 2, 3]) ≈ 1
(sampled_Z=measurement.expect, exact_Z=expect(rho, "Z"),
 exact_ZZ=correlation(rho, "Z,Z", [1, 2]))
```

- `measurement.bitstr` stores observed integer basis labels (**qubit 1 is the most significant bit**); `measurement.sample` stores their frequencies.
- Use `sample(ops, shots)` for raw integer draws, and `Measurement(draws, N)` to summarize an existing vector of draws without resampling.
- `X` and `Y` correlations require measurements in those bases or direct evaluation on the simulated state.

### [3) Operation Lists and Tuple Shorthand](@id Operation-lists)

`apply(state, ops)` executes operations strictly in list order. Every circuit entry point (`apply`, `measure`, `sample`, `shadow`, `camps`, `phasepoly`, `route`, `get_N`, `get_stats`, `get_layers`, `get_optimized_layers`, `plotq`, `plotqt`, `to_qasm`, `hilbert`, `save_data`, and `variational_apply`) accepts:

1. **Explicit `QuantumOps` vectors:** `[Op("H", 1), Op("CX", 1, 2)]`
2. **Tuple shorthands:** `[("H", 1), ("CX", 1, 2), ("RY(0.5)", 2), ("MZ", 1), ("RESET", 1)]` — each tuple `t` expands via `Op(t...)` (supporting 1-, 2-, and 3-qubit gates, parameterized strings, custom matrices `("U", mat, 1)`, variational gates `("RX", _RX, 1)`, measurements, and resets)
3. **Mixed lists:** combine tuples with explicit `Op(...)` (e.g., for `control=...` or `noisy=false`), `ifOp(...)`, `OpQC(...)`, or `OpF(...)`.

Single tuples also work directly with `apply(state, ("X", 2))`, `apply(("X", 2); backend=...)`, `("X", 2) * state`, and `plotq(("X", 2))`.

```@example tuple_shorthand
using BlueTangle

# Step 1: Run pure tuple shorthand across backends
ops = [("H", 1), ("CX", 1, 2), ("RY(0.5)", 2)]
sv   = apply(ops)
rho  = apply(ops; backend=:density_matrix)
st_c = apply(ops; backend=:camps)
@assert isapprox(expect(rho, "Z"), expect(sv, "Z"); atol=1e-12)
@assert isapprox(expect(st_c, "Z"), expect(sv, "Z"); atol=1e-12)

# Step 2: Sample, collect mid-circuit records, and convert to QASM
m_bell = measure([("H", 1), ("CX", 1, 2)], 200; backend=:mps)
m_mid  = measure([("X", 1), ("MZ", 1), ("RESET", 1), ("MZ", 1)], 4; backend=:camps)
@assert m_mid.mid_measurements == fill([1, 0], 4)

# Step 3: Mix tuples with explicit Op/ifOp when keywords or feedback are needed
mixed = [("X", 1), Op("H", 2; noisy=false), ifOp("MZ", 1, "I", "X")]
final_sv, bits = apply(mixed; track_measurements=true)
@assert bits == [1]

(stats=get_stats(ops), qasm_lines=length(split(to_qasm(ops), '\n')), mid_records=m_mid.mid_measurements)
```

- Pass `N=...` to include idle qubits beyond the highest operated wire, and `layout=...` to apply SWAP routing.
- Use `measure(ops, shots; options=Options(noise=noise))` for independent noisy preparations per shot (whereas `measure(apply(state, ops; noise=noise), shots)` samples one already-sampled trajectory on vector/MPS/CAMPS).
- Save circuits and measurements with `save_data(ops, measurement, other; options=options, path="results.ser")` and load them back via `load_data(path)` (`.ops`, `.options`, `.measurement`, `.other`).
  Julia serialization depends on the saved types. For older `.ser` files containing circuit operations, use the Julia environment and BlueTangle revision that created them. Changes to operation fields can prevent loading across revisions.

### [4) Unified Operation Constructors](@id Operations-through-one-entry-point)

Use `Op` as a single entry point to construct every kind of operation (returning `Op`, `ifOp`, `OpQC`, or `OpF`; each type also has a direct constructor):

| Construction | Meaning |
|:--|:--|
| `Op("H", 1)` | Local gate (`Op`) |
| `Op("RY(sin(pi/4))", 1)` | Safe numeric-expression gate (`Op`, no arbitrary Julia code execution) |
| `Op("rotation", θ -> _RX(θ), 1)` | Parameterized local gate returning a local matrix (`Op`) |
| `Op("MZ", 1; if0="I", if1="X")` | Mid-circuit measurement with classical feedback (`ifOp`) |
| `Op(Noise1("bit_flip", 0.1), 1)` | Explicit Kraus noise channel (`OpQC`) |
| `Op("block", [Op("H", 1), Op("CX", 1, 2)])` | Named operation sequence on the whole register (`OpF`) |
| `Op("full", matrix)` / `Op("transform", f)` | Whole-register matrix or state-to-state function (`OpF`) |

```@example operation_entry
using BlueTangle

block = Op("bell block", [Op("H", 1), Op("CX", 1, 2)])
state = apply(zero_state(2), block)
@assert correlation(state, "Z,Z", [1, 2]) ≈ 1

conditional_reset = Op("MZ", 1; if0="I", if1="X")
reset_state, record = apply(one_state(1), conditional_reset; track_measurements=true)
@assert record == [1] && reset_state ≈ zero_state(1)
```

> **Note:** Ideal gate cancellation (`get_optimized_layers`) preserves the ideal unitary, but removing redundant gates changes noise exposure when a gate-noise model is enabled.

### 5) Plot Circuits and Measurement Results

In circuit diagrams, qubit 1 is at the top. Controls, targets, and measurements appear on their corresponding wires.

```@example plotting_text
using BlueTangle

feedback_ops = QuantumOps[
    Op("H", 1), Op("CX", 1, 2), Op("RY(0.37)", 3),
    Op("SWAP", 2, 3), Op("MZ", 2; if1="X"),
]
plotq(feedback_ops)
nothing # hide
```

For graphical figures, install `PyPlot` once (`Pkg.add("PyPlot")`), load it, and select `backend=:pyplot`:

```julia
using PyPlot
fig = plotq(feedback_ops; backend=:pyplot)
savefigure(fig, "circuit_feedback.png")
```

![Circuit with a measurement and conditional correction](assets/figs/circuit_feedback.png)

Measurement plots also default to text. Below we compare exact Bell-state probabilities with and without gate noise:

```@example plotting_text
bell_ops = [Op("H", 1), Op("CX", 1, 2)]
rho0 = zero_state(2; backend=:density_matrix)
ideal = measure(apply(rho0, bell_ops); label="Ideal")
noisy = measure(apply(rho0, bell_ops; noise=NoiseModel("depolarizing", 0.08));
                label="With gate noise")
plotq([ideal, noisy], ["Ideal", "With gate noise"])
nothing # hide
```

```julia
fig = plotq([ideal, noisy], ["Ideal", "With gate noise"]; backend=:pyplot)
savefigure(fig, "measurement_comparison.png")
```

![Exact Bell-state probabilities with and without gate noise](assets/figs/measurement_comparison.png)

- Bitstring labels place qubit 1 on the left; pass `rep=:int` for integer labels.
- Large outcome sets display the top `max_outcomes=32` outcomes and group the tail under `Other`.
- `fold` wraps long circuits (characters in text mode, columns in graphical mode). `savefigure(path)` saves the current figure.

---

## Part II — Noise, Dynamic Measurements & Trajectories

### 6) Noise Models and Noisy Circuits

Specify 1-qubit and 2-qubit gate noise separately with `Noise1`, `Noise2`, and `NoiseModel`:

```@example noise_models
using BlueTangle, LinearAlgebra

# Step 1: Build a NoiseModel (equivalent to NoiseModel("bit_flip", 0.001, "depolarizing", 0.01))
n1 = Noise1("bit_flip", 0.001)
n2 = Noise2("depolarizing", 0.01)
noise = NoiseModel(n1, n2)

# Step 2: Evolve the complete noisy density matrix
ops = [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)]
rho = apply(zero_state(3; backend=:density_matrix), ops; noise=noise)
@assert isapprox(real(tr(rho)), 1; atol=1e-12)
@assert eigmin(Hermitian(Matrix(rho))) >= -1e-12
correlation(rho, "Z,Z", [1, 2])
```

`Noise2(model, p)` is the tensor product of two independent 1-qubit channels: for depolarizing noise `p = 0.01`, each operand has a 1% nonidentity Pauli error, so at least one operand fails with probability `1 - (1 - p)^2`.

| Model | Parameter meaning |
|:--|:--|
| `amplitude_damping` | Excited-state decay probability `p` |
| `phase_damping` | Off-diagonal entries acquire factor `sqrt(1 - p)` |
| `phase_flip`, `bit_flip`, `bit_phase_flip` | Apply `Z`, `X`, or `Y` with probability `p` |
| `depolarizing` | Apply `X`, `Y`, or `Z` with total probability `p` (`p/3` each) |
| `rot_X`, `rot_Y`, `rot_Z`, `rot_P` | Coherent rotation / phase angle in radians |

Statevectors, MPS, and CAMPS sample one Kraus branch per call; density matrices sum all branches. Final-readout channels use `Options(readout_noise=...)`.

### 7) Custom Noise Models and Custom Gates

Built-in matrices live on `gate` (`gate.X`, `gate.CNOT`, `gate.T`); parameterized matrices use `gates("RX(0.3)")`, `_RX(0.3)`, or `U1`/`U2`/`U3`; custom local matrices use `Op("my gate", matrix, qubit)`.

For a custom Kraus channel, supply operators satisfying `∑ K†K ≈ I` to `custom_noise(q, name, kraus)` (which validates dimensions and trace preservation for `q ∈ {1, 2}`):

```@example custom_channel
using BlueTangle

p = 0.3
kraus = [sqrt(1 - p) * gate.I, sqrt(p) * gate.Z]
@assert is_valid_quantum_channel(kraus)

channel = custom_noise(1, "my phase flip", kraus)
state = plus_state(1)
rho = state * state'
noisy_rho = apply(rho, Op(channel, 1))
@assert noisy_rho ≈ (1 - p) * rho + p * gate.Z * rho * gate.Z
```

### [8) Mid-Circuit Measurement and Feedback](@id conditional-measurements)

#### Step 1 — Measure in X, Y, Z, or random Pauli basis
`Op("MZ", q)`, `Op("MX", q)`, and `Op("MY", q)` project qubit `q` onto the `±1` eigenstates of Pauli `P` (**bit `0` = `+1`**, **bit `1` = `−1`**):

```math
P_b = \frac{I + (-1)^b P}{2}, \qquad p_b = \operatorname{tr}(P_b \rho), \qquad \rho_b = \frac{P_b \rho P_b}{p_b}.
```

```@example pauli_measurement
using BlueTangle

plus_y = ComplexF64[1, im] / sqrt(2)
after, bits = apply(plus_y, Op("MY", 1); track_measurements=true)
@assert bits == [0] && after * after' ≈ plus_y * plus_y'
(record=bits, state=after)
```

`Op("MR", q)` chooses `X`, `Y`, or `Z` uniformly per trajectory (or averages all three bases on an unconditioned density matrix).

#### Step 2 — Apply gates conditioned on the outcome
Both `Op("MX", 1; if0="Z", if1="H")` and `ifOp("MX", 1, "Z", "H")` measure qubit 1 in `X` and apply `Z` on outcome `0` or `H` on outcome `1`:

1. `Op("X", 1)` prepares `|100⟩`.
2. Measuring qubit 1 in `X` yields `|+⟩` or `|−⟩` with 50% probability each.
3. Outcome `0`: `Z|+⟩ = |−⟩` → CNOTs produce `(|000⟩ - |111⟩)/√2` (25% `000`, 25% `111`).
4. Outcome `1`: `H|−⟩ = |1⟩` → CNOTs produce `|111⟩` (50% `111`).
5. Total unconditioned probabilities: **25% `000`**, **75% `111`**.

```@example conditional
using BlueTangle

mid_ops = QuantumOps[
    Op("X", 1),
    Op("MX", 1; if0="Z", if1="H"),
    Op("CX", 1, 2),
    Op("CX", 2, 3),
]
mid_rho = apply(zero_state(3; backend=:density_matrix), mid_ops)
mid_measurement = measure(mid_rho; label="Conditional circuit")
@assert real(mid_rho[1, 1]) ≈ 0.25 && real(mid_rho[8, 8]) ≈ 0.75
mid_measurement.sample
```

![Exact outcome probabilities for the conditional circuit](assets/figs/measure_mid.png)

Pass `track_measurements=true` to follow a single trajectory and capture its mid-circuit bit:

```@example conditional
trajectory, record = apply(zero_state(3), mid_ops; track_measurements=true)
@assert length(record) == 1 && only(record) in (0, 1)
record
```

String branches act on the measured qubit. To target other qubits or run multi-gate sequences, pass an `Op` or `Vector{Op}`:

```julia
ifOp("MZ", 1, Op("I", 2), Op("X", 2))
Op("MZ", 1; if0=Op("I", 2), if1=[Op("X", 2), Op("H", 3)])
```

#### Step 3 — Measurements inside a conditional branch
When a taken branch contains measurements, `track_measurements=true` (and `measure(...).mid_measurements`) records the outer outcome followed by the branch's outcomes in execution order. Branch gates inherit outer `noise`, `cutoff`, and `maxdim` settings:

```@example branch_records
using BlueTangle

feedback = ifOp("MZ", 1, Op("I", 2), [Op("H", 2), Op("MZ", 2), Op("MZ", 2)])
initial = product_state([1, 0])
conditional_rho, bits = apply(initial * initial', feedback; track_measurements=true)
@assert length(bits) == 3 && bits[1] == 1 && bits[2] == bits[3]
expected = product_state([1, bits[2]])
@assert conditional_rho ≈ expected * expected'
bits
```

> **Branch limits:** Branches accept `Op` objects (including measurements); `OpQC` channels (including `RESET`), nested `ifOp`s, and `OpF` blocks are not accepted inside branches.

### [9) Reset Operation and Measurement Records](@id reset-and-records)

`Op("RESET", q)` (alias `Op("RES", q)`) performs an ideal reset to `|0⟩` via Kraus operators `K₀ = |0⟩⟨0|` and `K₁ = |0⟩⟨1|`:

```math
\mathcal{R}_1(\rho_{1B})
= \sum_{b=0}^1 (K_b \otimes I_B)\rho_{1B}(K_b^\dagger \otimes I_B)
= |0\rangle\langle 0| \otimes \operatorname{tr}_1(\rho_{1B}).
```

Resetting half of a Bell pair leaves the qubit in the register while breaking entanglement with its partner (producing an equal mixture of `|00⟩` and `|01⟩` in the ensemble, or one pure branch per trajectory):

```@example reset
using BlueTangle, LinearAlgebra

bell = apply(zero_state(2), [Op("H", 1), Op("CX", 1, 2)])
reset_rho = apply(bell * bell', Op("RES", 1))
@assert reset_rho ≈ Diagonal([0.5, 0.5, 0, 0])

trajectory = apply(bell, Op("RES", 1))
@assert expect(trajectory, "Z")[1] ≈ 1
reset_rho
```

#### Silent reset vs. recorded reset
Standalone `Op("RESET", q)` discards its internal outcome and adds **no bit** to measurement records. To retain the pre-reset bit, measure `Z` explicitly and apply conditional `X`:

```@example recorded_reset
using BlueTangle

initial = one_state(1)
silent_state, silent_bits = apply(initial, Op("RESET", 1); track_measurements=true)
recorded_reset = ifOp("MZ", 1, "I", "X") # equivalent: Op("MZ", 1; if0="I", if1="X")
recorded_state, reset_bits = apply(initial, recorded_reset; track_measurements=true)

@assert silent_state ≈ recorded_state ≈ zero_state(1)
@assert isempty(silent_bits) && reset_bits == [1]
(standalone_reset=silent_bits, explicit_measurement=reset_bits)
```

Standalone reset is ideal, whereas explicit `I`/`X` feedback gates inherit circuit gate noise unless marked `noisy=false`:

```julia
q = 1
ideal_recorded_reset = ifOp("MZ", q, Op("I", q; noisy=false), Op("X", q; noisy=false))
```

### [10) Ensemble Evolution vs. Measurement Trajectories](@id measurement-backends)

On a density matrix, `apply(rho, ops)` sums unobserved measurement branches (destroying coherence), whereas `apply(rho, ops; track_measurements=true)` conditions on the sampled outcome (retaining a normalized pure/conditional branch):

```@example ensemble_trajectory
using BlueTangle, LinearAlgebra

state = plus_state(1)
rho = state * state'
ensemble = apply(rho, Op("MZ", 1))
conditional, record = apply(rho, Op("MZ", 1); track_measurements=true)

@assert ensemble ≈ [0.5 0; 0 0.5]
@assert only(record) in (0, 1) && isapprox(real(tr(conditional^2)), 1; atol=1e-12)
(ensemble_purity=real(tr(ensemble^2)), conditional_purity=real(tr(conditional^2)))
```

| Call | Result |
|:--|:--|
| `apply(state, ops)` / `apply(ops; backend=...)` | Evolved state (or `(state, bits)` with `track_measurements=true`) |
| `sample(state, shots)` / `sample(ops, shots; backend=...)` | Raw final outcomes as integers |
| `measure(state, shots)` / `measure(ops, shots; backend=...)` | `Measurement` with `.bitstr`, `.sample`, `.expect`, `.mag_moments`, `.mid_measurements` |

All four built-in backends record matching per-shot `.mid_measurements` in execution order (with `RESET` contributing no extra bit):

```@example run_records
using BlueTangle

ops = [Op("X", 1), Op("MZ", 1), Op("RESET", 1), Op("MZ", 1)]
for backend in (:statevector, :density_matrix, :tensor, :camps)
    @assert measure(ops, 3; backend=backend).mid_measurements == [[1, 0], [1, 0], [1, 0]]
end
measure(ops, 3).mid_measurements
```

On MPS, outer `cutoff` and `maxdim` settings propagate into conditional branches automatically:

```@example mps_feedback
using BlueTangle

feedback = ifOp("MZ", 3, [Op("H", 1), Op("CX", 1, 2)], Op("I", 1))
psi, bits = apply(zero_state(3; backend=:mps), feedback;
                  track_measurements=true, cutoff=0.0, maxdim=2)
@assert bits == [0] && correlation(psi, "X,X", [1, 2]) ≈ 1
(record=bits, bond_dimension=maxlinkdim(psi))
```

---

## Part III — Entanglement, Partial Trace & Classical Shadows

### 11) Entanglement Entropy and Spectrum

For a pure global state, von Neumann entropy `entanglement_entropy` measures entanglement across a cut in **nats** (`log(2)` for a Bell pair), and the entanglement spectrum gives `-log(p)` for each nonzero reduced eigenvalue `p`:

```@example entropy
using BlueTangle

ops = [Op("H", 1), Op("CX", 1, 2)]
state = apply(zero_state(2), ops)
rho = state * state'
S_vector, spectrum = entanglement_entropy(state)
S_density = entanglement_entropy(rho; spectrum_bool=false)
psi = apply(zero_state(2; backend=:mps), ops)
S_mps = entanglement_entropy(psi, 1)

@assert isapprox(S_vector, log(2); atol=1e-12) && S_vector ≈ S_density ≈ S_mps
(entropy_nats=S_vector, entanglement_spectrum=spectrum)
```

> **Conventions:** Vector/density calls return `(entropy, spectrum)` by default (tracing over the last `floor(N/2)` qubits); MPS calls return `entropy` alone unless `spectrum_bool=true` and default to cutting after site `floor(N/2)` (specify `entanglement_entropy(psi, b)` explicitly for odd `N`). For mixed global density matrices, reduced entropy includes statistical mixing.

### [12) Reduced Density Matrices and Partial Trace](@id partial-trace)

Tracing out subsystem `B` yields `(\rho_A)_{ij} = \sum_b \rho_{(i,b),(j,b)}` without altering the input or sampling outcomes. Note the two index conventions:

| Call | Meaning |
|:--|:--|
| `partial_trace(state, [1, 3])` | **Keep** qubits 1 and 3 of a statevector (contracts amplitudes directly without building `ρ`) |
| `partial_trace(rho, [2, 2, 2], [2])` | **Discard** subsystem 2 of a 3-qubit density matrix |
| `partial_trace(state, 1)` | Keep one qubit |
| `partial_trace(state, 1, 2)` | Keep two distinct adjacent qubits |

```@example partial_trace
using BlueTangle, LinearAlgebra, SparseArrays

# Step 1: Compare vector and matrix APIs on a 3-qubit GHZ state
state = apply(zero_state(3), [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)])
rho = state * state'
rho13 = partial_trace(state, [1, 3])

@assert rho13 ≈ Diagonal([0.5, 0, 0, 0.5])
@assert partial_trace(rho, [2, 2, 2], [2]) ≈ rho13
@assert partial_trace(state, [3, 1]) ≈ rho13 # preserves ascending qubit order (1 then 3)
@assert partial_trace(state, 1) ≈ Matrix{ComplexF64}(I, 2, 2) / 2
@assert partial_trace(state, 1, 2) ≈ partial_trace(state, [1, 2])
@assert partial_trace(Vector(state), [1, 3]) ≈ partial_trace(sparse(state), [1, 3])
@assert partial_trace(Matrix(rho), [2, 2, 2], [2]) ≈ rho13
rho13
```

Empty and full selections return a `1×1` matrix (preserving norm² / trace) or the full state:

```@example partial_trace
@assert partial_trace(state, Int[]) ≈ fill(sum(abs2, state), 1, 1)
@assert partial_trace(state, [1, 2, 3]) ≈ rho
@assert partial_trace(rho, [2, 2, 2], Int[]) ≈ rho
@assert partial_trace(rho, [2, 2, 2], [1, 2, 3]) ≈ fill(tr(rho), 1, 1)
nothing # hide
```

The density-matrix API also supports unequal subsystem dimensions (e.g., qubit `⊗` qutrit):

```@example partial_trace
plus_y = ComplexF64[1, im] / sqrt(2)
rhoA = plus_y * plus_y'
rhoB = Diagonal([0.2, 0.3, 0.5])
rhoAB = kron(rhoA, rhoB)
@assert partial_trace(rhoAB, [2, 3], [2]) ≈ rhoA
@assert partial_trace(rhoAB, [2, 3], [1]) ≈ rhoB
partial_trace(rhoAB, [2, 3], [2])
```

### 13) Classical Shadow Experiment

[`shadow`](@ref) samples random local `X`, `Y`, or `Z` bases per shot and averages tensor products of single-qubit inverse-channel estimators `(I + 3(-1)^b P)/2` ([Huang, Kueng & Preskill](https://arxiv.org/abs/2002.08953)). Pass `qubits` to reconstruct only a `2^k × 2^k` subsystem matrix:

```@example shadows
using BlueTangle, LinearAlgebra

ops = [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)]
rho_estimate = shadow(ops, 1000; qubits=[1, 3]) # subsystem positions 1, 2 -> circuit qubits 1, 3
ZZ_estimate = correlation(rho_estimate, "Z,Z", [1, 2])
rho_2 = shadow(ops, 1000; qubits=2)

@assert size(rho_estimate) == (4, 4) && size(rho_2) == (2, 2)
@assert isapprox(real(tr(rho_estimate)), 1; atol=1e-10)
(estimated_ZZ=ZZ_estimate, exact_ZZ=1.0)
```

With `backend=:mps` (or `:camps`), the simulator never constructs a `2^N` statevector:

```julia
rho_13 = shadow(ops, 1000; qubits=[1, 3], backend=:mps, cutoff=1e-12, maxdim=128)
```

#### Two-qubit MPS estimate versus the exact state

For the 3-qubit GHZ reduced state `ρ₁₃ = Diagonal([0.5, 0, 0, 0.5])` (purity `tr(ρ₁₃²) = 1/2`), each single-qubit snapshot has eigenvalues `2` and `−1` (squared Frobenius norm `5`), so a 2-qubit snapshot has squared norm `25` and independent unbiased `M`-shot estimates satisfy:

```math
\mathbb{E}\|\hat\rho_M - \rho\|_F^2 = \frac{25 - \operatorname{tr}(\rho^2)}{M} = \frac{24.5}{M}.
```

```@example shadow_convergence
using BlueTangle, LinearAlgebra, Random, Statistics

shadow_ops = [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)]
kept_qubits = [1, 3]
rho_exact = partial_trace(apply(zero_state(3), shadow_ops), kept_qubits)
@assert rho_exact ≈ Diagonal([0.5, 0.0, 0.0, 0.5])

shot_counts = [100, 300, 1000, 3000]
repetitions = 3
shadow_errors = zeros(length(shot_counts), repetitions)
Random.seed!(2026)
for (i, shots) in enumerate(shot_counts), repetition in 1:repetitions
    rho_hat = shadow(shadow_ops, shots; qubits=kept_qubits,
                     backend=:mps, cutoff=0.0, maxdim=2)
    shadow_errors[i, repetition] = norm(rho_hat - rho_exact) # Frobenius norm
end
rms_error = sqrt.(vec(mean(shadow_errors .^ 2; dims=2)))
expected_rms = sqrt.((25 - real(tr(rho_exact * rho_exact))) ./ shot_counts)
[(shots=shot_counts[i], rms_error=rms_error[i], expected_rms=expected_rms[i])
 for i in eachindex(shot_counts)]
```

![Two-qubit MPS shadow error versus shots, compared with the exact expected RMS](assets/figs/shadow_mps_convergence.png)

*Grey points: individual estimates. Blue: RMS over 3 runs per budget. Dashed orange: exact expected RMS `sqrt(24.5 / shots)`.*

To plot the convergence arrays with `PyPlot`:

```julia
using PyPlot
fig, ax = subplots()
ax.loglog(shot_counts, rms_error, "o-"; label="MPS: RMS over 3 runs")
ax.loglog(shot_counts, expected_rms, "--"; label="Expected RMS")
ax.set_xlabel("Shots per estimate")
ax.set_ylabel("Frobenius error")
ax.legend()
fig.tight_layout()
```

> **Note:** Finite-shot shadow estimates can have negative eigenvalues; `shadow` assumes ideal readout and rejects `readout_noise` and `measurement_mitigate`.

---

## Part IV — Time Evolution, Error Mitigation & Layout Routing

### 14) Time Evolution of Hamiltonians

Consider the open-chain Ising Hamiltonian (ℏ = 1):

```math
H = -J \sum_{i=1}^{N-1} X_i X_{i+1} - h \sum_{i=1}^{N} Z_i.
```

`hamiltonian_exp` approximates `exp(-im * time * H)` using `order=1` (first-order), `order=2` (symmetric Strang), or `order=4` ([Yoshida's 4th-order composition](https://doi.org/10.1016/0375-9601(90)90092-3)).

#### Step 1 — First-order Trotter vs. exact evolution
```@example trotter
using BlueTangle, LinearAlgebra

N = 4
terms = [-1.0, "X,X", -0.8, "Z"]
time = 0.6
H = hamiltonian(N, terms)
exact_state = evolve(zero_state(N), H, time)

trotter_ops = hamiltonian_exp(N, time, terms; dt=0.05, order=1)
trotter_state = apply(zero_state(N), trotter_ops)
trotter_measurement = measure(trotter_state; label="Trotter dt=0.05")
exact_measurement   = measure(exact_state;   label="Exact")

finer_state = apply(zero_state(N), hamiltonian_exp(N, time, terms; dt=0.025))
@assert norm(finer_state - exact_state) < norm(trotter_state - exact_state)
@assert isapprox(norm(trotter_state), 1; atol=1e-12)
(fidelity=abs2(dot(exact_state, trotter_state)),
 error_dt=norm(trotter_state - exact_state),
 error_half_dt=norm(finer_state - exact_state))
```

#### Step 2 — Compare 1st-, 2nd-, and 4th-order gate counts and errors
```@example trotter
second_order_ops = hamiltonian_exp(N, time, terms; dt=0.05, order=2)
fourth_order_ops = hamiltonian_exp(N, time, terms; dt=0.05, order=4)

map(((1, trotter_ops), (2, second_order_ops), (4, fourth_order_ops))) do (order, ops)
    state = apply(zero_state(N), ops)
    (order=order, gates=length(ops), cnots=count(op -> op.name == "CX", ops),
     error=norm(state - exact_state))
end
```

#### Step 3 — Verify step-halving convergence ratios (`~2`, `~4`, `~16`)
```@example trotter
map((1, 2, 4)) do order
    errors = map((0.05, 0.025)) do dt
        ops = hamiltonian_exp(N, time, terms; dt=dt, order=order)
        norm(apply(zero_state(N), ops) - exact_state)
    end
    ratio = errors[1] / errors[2]
    @assert isapprox(ratio, 2.0^order; rtol=0.1)
    (order=order, error_dt=errors[1], error_half_dt=errors[2], ratio=ratio)
end
```

#### Step 4 — Single symmetric step (`full=false`) and backwards evolution
When `time` is not a multiple of `dt`, the final step is shortened to hit `time` exactly. Passing `full=false` generates one step of duration `dt` (taking the sign of `time`):

```@example trotter
dt = 0.05
step_ops     = hamiltonian_exp(N,  time, terms; dt=dt, order=2, full=false)
backward_ops = hamiltonian_exp(N, -time, terms; dt=dt, order=2, full=false)
restored_state = apply(apply(zero_state(N), step_ops), backward_ops)
@assert isapprox(restored_state, zero_state(N); atol=1e-12)

# Full backwards evolution (four steps of -0.05 plus final -0.03)
backward_time  = -0.23
backward_full  = hamiltonian_exp(N, backward_time, terms; dt=dt, order=4)
backward_exact = evolve(zero_state(N), H, backward_time)
(round_trip_error=norm(restored_state - zero_state(N)),
 backward_error=norm(apply(zero_state(N), backward_full) - backward_exact))
```

#### Step 5 — Inspect the circuit and distributions graphically
```julia
using PyPlot
plotq(get_layers(trotter_ops)[1:16]; backend=:pyplot, fold=6)
plotq([trotter_measurement, exact_measurement]; backend=:pyplot)
```

![First 16 Trotter circuit layers](assets/figs/trotter_circuit.png)

![Exact and Trotterized outcome probabilities](assets/figs/trotter_comparison.png)

![Local Z expectations for exact and Trotterized evolution](assets/figs/trotter_expect.png)

### 15) Error Mitigation: Pauli Twirling

`Options(twirl=true)` surrounds standard `CX`/`CNOT`/`ECR` gates with random single-qubit Pauli frames on every shot, converting coherent two-qubit errors into stochastic Pauli channels:

```@example twirling
using BlueTangle

rotation_error = 0.2 # radians on each operand of the two-qubit channel
noise = NoiseModel(false, Noise2("rot_z", rotation_error))
twirl_ops = [Op("H", 1), Op("H", 2), Op("CX", 1, 2),
             Op("CX", 2, 1), Op("H", 1), Op("H", 2)]
twirl_options = [
    Options(circuit_name="Ideal"),
    Options(circuit_name="Coherent noise", noise=noise),
    Options(circuit_name="Randomized frames", noise=noise, twirl=true),
]
twirl_measurements = [measure(twirl_ops, 4000; options=options) for options in twirl_options]
@assert all(m -> isapprox(sum(m.sample), 1; atol=1e-12), twirl_measurements)
[m.expect for m in twirl_measurements]
```

```julia
plotq(twirl_ops; backend=:pyplot)
plotq(twirl_measurements; backend=:pyplot)
```

![Circuit used for the coherent-noise comparison](assets/figs/circuit_noisy.png)

![One finite-shot comparison of ideal, coherent-noise, and randomized circuits](assets/figs/twirl_measure.png)

### 16) Manual Noise Amplification and Extrapolation

Because `CNOT² = I`, replacing each CNOT with `2pairs + 1` copies via [`cnot_amplifier!`](@ref) preserves the ideal unitary while scaling its two-qubit gate noise exposure for linear extrapolation:

```@example manual_folding
using BlueTangle

base_ops = [Op("H", 1), Op("CX", 1, 2)]
noise = NoiseModel(false, Noise2("depolarizing", 0.01))
scales = [1, 3, 5]
measurements = Measurement[]
for pairs in 0:2
    folded = copy(base_ops)
    cnot_amplifier!(folded, pairs)
    @assert apply(zero_state(2), folded) ≈ apply(zero_state(2), base_ops)
    push!(measurements, measure(folded, 2000;
          options=Options(noise=noise), backend=:density_matrix))
end
values = [correlation(m, [1, 2]) for m in measurements]
intercept, slope, se_intercept, se_slope = linear_fit(scales, values)
(scales=scales, sampled_ZZ=values, extrapolated_ZZ=intercept)
```

[`op_amplifier!`](@ref) repeats every gate (only preserving ideal evolution when every gate squares to `I`); use [`cnot_amplifier!`](@ref) for general circuits.

### 17) Error Mitigation: Measurement Errors

For known independent classical readout errors, `Options(readout_noise=..., measurement_mitigate=true)` applies the exact inverse response matrix to the sampled distribution:

```@example readout
using BlueTangle

readout_ops = [Op("H", 1), Op("CX", 1, 2)]
readout_error = Noise1("bit_flip", 0.1)
readout_options = [
    Options(circuit_name="Ideal"),
    Options(circuit_name="Readout error", readout_noise=readout_error),
    Options(circuit_name="Inverse corrected",
            readout_noise=readout_error, measurement_mitigate=true),
]
readout_measurements = [measure(readout_ops, 4000; options=options, backend=:density_matrix)
                        for options in readout_options]
@assert all(m -> isapprox(sum(m.sample), 1; atol=1e-12), readout_measurements)
[correlation(m, [1, 2]) for m in readout_measurements]
```

```julia
plotq(readout_measurements; backend=:pyplot)
```

![Readout distributions before and after response inversion](assets/figs/measurement_mitigate.png)

> **Note:** Inverse response correction amplifies finite-shot variance and can produce negative quasiprobabilities; singular channels (e.g., 50% bit flip) cannot be inverted.

### 18) Hardware Layouts and Optional SWAP Routing

`Layout` builds a nearest-neighbor graph from a site-occupancy grid numbered in column-major order. Below, `[1 1 1; 1 0 1]` places five qubits connected as `2—1—3—4—5`:

```@example layout
using BlueTangle, SparseArrays

layout = Layout(sparse([1 1 1; 1 0 1]))
layout.geometry
```

`route(ops, layout)` inserts SWAPs for nonlocal two-qubit and controlled gates, then restores the original wire order (pass `Layout(...; noisy_swap=true)` to include inserted SWAPs in gate noise):

```@example layout
nonlocal_ops   = [Op("H", 1), Op("CX", 1, 5)]
local_ops      = [Op("H", 1), Op("CX", 1, 3), Op("I", 5)]
controlled_ops = [Op("H", 1), Op("X", 5; control=1)]

routed_nonlocal   = route(nonlocal_ops, layout)
routed_local      = route(local_ops, layout)
routed_controlled = route(controlled_ops, layout)

@assert apply(zero_state(5), routed_nonlocal) ≈ apply(zero_state(5), nonlocal_ops)
@assert apply(zero_state(5), routed_controlled) ≈ apply(zero_state(5), controlled_ops)
@assert get_stats(routed_nonlocal).swap_count > 0
@assert get_stats(routed_local).swap_count == 0
@assert get_stats(routed_controlled).swap_count > 0
plotq(routed_controlled)
nothing # hide
```

![Routed nonlocal two-qubit gate](assets/figs/layout1.png)

![Local gate requiring no swaps](assets/figs/layout2.png)

![Routed single-qubit gate with an extra control](assets/figs/layout3.png)

---

## Part V — Textbook Circuits, Monitored MPS & Extensions

### 19) Hadamard Test

Prepare an ancilla (qubit 1) in `|+⟩`, apply controlled-`U` to the system (qubit 2), and apply a second Hadamard to the ancilla. Its `Z` expectation equals:

```math
\langle Z_{\mathrm{anc}} \rangle = \operatorname{Re}\langle \psi | U | \psi \rangle.
```

With `U = Z` and `|ψ⟩ = |1⟩`, `⟨Z_anc⟩ = -1`:

```@example hadamard
using BlueTangle

hadamard_ops = [Op("X", 2), Op("H", 1), Op("Z", 2; control=1), Op("H", 1)]
state = apply(zero_state(2), hadamard_ops)
ancilla_Z = expect(state, "Z")[1]
@assert isapprox(ancilla_Z, -1; atol=1e-12)
ancilla_Z
```

![Hadamard test for Z on the state one](assets/figs/hadamard_test.png)

For finite-shot estimation, call `p0, p1 = prob(state, shots, 1)` and compute `p0 - p1`.

### 20) Swap Test

A controlled-SWAP between two input states (qubits 2 and 3) with ancilla qubit 1 satisfies `⟨Z_anc⟩ = 2 Pr(ancilla = 0) - 1 = |⟨ψ|φ⟩|²`. Comparing `|0⟩` and `|+⟩` gives `1/2`:

```@example swap_test
using BlueTangle

swap_ops = [Op("H", 3), Op("H", 1), Op("SWAP", 2, 3; control=1), Op("H", 1)]
state = apply(zero_state(3), swap_ops)
overlap_squared = expect(state, "Z")[1]
@assert isapprox(overlap_squared, 0.5; atol=1e-12)
(p_ancilla_zero=(1 + overlap_squared) / 2, overlap_squared=overlap_squared)
```

![Swap test comparing zero and plus](assets/figs/swap.png)

### 21) Random Quantum Circuits

`random_clifford(N, len; measure_prob=...)` generates `len` adjacent Clifford gates with optional measurements; `random_ops(N, depth; measure_prob=...)` builds `depth` disjoint mixed-gate layers followed by probabilistic per-site measurements:

```@example random_circuits
using BlueTangle

random_ops_example = random_clifford(5, 20; measure_prob=0.2, measure_basis=["MX", "MZ"])
plotq(random_ops_example)
nothing # hide
```

![One random Clifford circuit with measurements](assets/figs/random_circuit.png)

```@raw html
<a id="19)-Measurement-induced-entanglement-transition-using-MPS"></a>
```

### [22) Entanglement in Monitored Circuits using MPS](@id monitored-circuits)

This experiment studies the competition between entangling random unitary layers and disentangling local `Z` measurements across finite-depth MPS trajectories.

#### Step 1 — Verify exact MPS vs. statevector on a unitary circuit and inspect a monitored circuit
```@example monitored_mps
using BlueTangle, LinearAlgebra, Statistics

unitary_ops = random_ops(6, 4)
dense = apply(zero_state(6), unitary_ops)
psi = apply(zero_state(6; backend=:mps), unitary_ops; cutoff=0.0, maxdim=8)
@assert isapprox(abs2(dot(dense, to_state(psi))), 1; atol=1e-10)

illustrative_ops = random_ops(6, 3; measure_prob=0.2, measure_basis=["MZ"])
plotq(illustrative_ops)
nothing # hide
```

![One random circuit with Z measurements](assets/figs/random_ops_m.png)

#### Step 2 — Sweep measurement probability `p ∈ [0, 1]` and compute mean trajectory entropy
At `p = 1`, the final measurement layer leaves a product state with zero entropy (`maxdim = 2^(N÷2)` and `cutoff = 0.0` retain the full exact state for `N = 4, 6`):

```@example monitored_mps
sizes = [4, 6]
probabilities = [0.0, 0.25, 0.5, 0.75, 1.0]
depth = 8
trajectories = 24
entropy_samples = Dict{Tuple{Int,Float64},Vector{Float64}}()
for N in sizes, p in probabilities
    samples = Float64[]
    for _ in 1:trajectories
        ops = random_ops(N, depth; measure_prob=p, measure_basis=["MZ"])
        trajectory_state = apply(zero_state(N; backend=:mps), ops;
                                 cutoff=0.0, maxdim=2^(N ÷ 2))
        push!(samples, entanglement_entropy(trajectory_state, N ÷ 2))
    end
    @assert all(S -> -1e-10 <= S <= (N ÷ 2) * log(2) + 1e-10, samples)
    entropy_samples[N, p] = samples
end
@assert all(N -> maximum(abs, entropy_samples[N, 1.0]) < 1e-10, sizes)
[(N=N, p=p, mean_entropy=mean(entropy_samples[N, p]),
  standard_error=std(entropy_samples[N, p]) / sqrt(trajectories))
 for N in sizes for p in probabilities]
```

To plot the mean trajectory entropies with standard-error bars using `PyPlot`:

```julia
using PyPlot
fig, ax = subplots()
for N in sizes
    means  = [mean(entropy_samples[N, p]) for p in probabilities]
    errors = [std(entropy_samples[N, p]) / sqrt(trajectories) for p in probabilities]
    ax.errorbar(probabilities, means; yerr=errors, marker="o", capsize=3, label="N=$N")
end
ax.set_xlabel("Z-measurement probability per site per layer")
ax.set_ylabel("Mean half-chain trajectory entropy (nats)")
ax.legend()
fig.tight_layout()
```

![Mean finite-depth trajectory entropies with standard-error bars](assets/figs/mie.png)

### [23) Optional PhasePoly Backend](@id Optional-PhasePoly-backend)

Install `PhasePoly` separately and `import PhasePoly` to enable the compact noiseless backend:

```julia
using Pkg
Pkg.add(url="https://github.com/aydindeger/PhasePoly.jl") # optional, once
using BlueTangle
import PhasePoly

ops = [Op("H", 1), Op("H", 2), Op("CZ", 1, 2), Op("T", 1)]
compact = phasepoly(ops)
expect(compact, "X")                     # one expectation per physical qubit
correlation(compact, "X,Z", [1, 2])      # native compact Pauli calculation
amplitude(compact, [0, 1])               # amplitude of |01⟩ with exact global phase
state = to_state(compact)                # explicitly materialize the sparse state
@assert state ≈ apply(zero_state(2), ops)

# Unified backend=:phasepoly interface for sampling and shadows
m = measure(ops, 1000; backend=:phasepoly)
rho_12 = shadow(ops, 1000; qubits=[1, 2], backend=:phasepoly)
```

See [Backends → PhasePoly](@ref backend-phasepoly) for supported gates, branching guards, and scaling limits. For variational circuits and VQE, see the dedicated [Quantum Machine Learning](qml.md) guide.
