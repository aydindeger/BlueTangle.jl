# BlueTangle.jl

BlueTangle is a Julia toolkit for simulating quantum circuits with unitary gates,
Kraus noise channels, mid-circuit measurements, and classical feed-forward. The
same circuit description runs across statevectors, density matrices, matrix
product states (MPS), Clifford-augmented MPS (CAMPS), and an optional PhasePoly
extension, alongside stabilizer-code QEC, Hamiltonian evolution, and variational
circuits.

## Step-by-step quickstart

### Step 1 — Build a circuit
Write circuits with explicit `Op(...)` objects or concise tuple shorthands (each
tuple `t` expands via `Op(t...)`). Both styles can be mixed freely with
`ifOp(...)`, `OpQC(...)`, and `OpF(...)` in the same vector.

```@example home
using BlueTangle

# Explicit Op constructors
ops = [Op("H", 1), Op("CX", 1, 2)]

# Equivalent tuple shorthand (single-qubit, two-qubit, parameterized, reset, measure)
bell = [("H", 1), ("CX", 1, 2)]

# Mix tuples with explicit Op/ifOp whenever you need keyword arguments or feedback
mixed = [("H", 1), ("CX", 1, 2), Op("Z", 2; control=1), ifOp("MZ", 1, "I", "X")]
get_stats(mixed)
```

### Step 2 — Run, sample, or measure
Pick the entry point that matches the output you want:

| Call | Returns |
|:--|:--|
| `apply(state, ops)` / `apply(ops; backend=...)` | Evolved state (or `(state, bits)` with `track_measurements=true`) |
| `sample(state, shots)` / `sample(ops, shots; backend=...)` | Raw computational-basis outcomes as integers |
| `measure(state, shots)` / `measure(ops, shots; backend=...)` | `Measurement` with `.bitstr`, `.sample`, `.expect`, `.mag_moments`, and `.mid_measurements` |

```@example home
state = apply(bell)                                # default backend: :statevector
@assert correlation(state, "Z,Z", [1, 2]) ≈ 1
@assert correlation(state, "X,X", [1, 2]) ≈ 1

exact_m = measure(state)                           # omit `shots` for exact probabilities
sampled = measure(bell, 1000; backend=:camps)      # 1000 finite shots on CAMPS
(exact_probs=exact_m.sample, sampled_Z=round.(sampled.expect; digits=2))
```

### Step 3 — Know the core conventions
- **Qubit ordering:** 1-based indexing with **qubit 1 as the most significant bit** in statevectors, density matrices, and integer measurement outcomes.
- **Execution order:** Operations run strictly in list order. Hardware SWAP routing is opt-in via `route(ops, layout)` or `layout=...`.
- **Trajectory vs. ensemble:** `:statevector`, `:tensor` (`:mps`), and `:camps` simulate one sampled noise/measurement trajectory per `apply` call; `:density_matrix` sums Kraus branches deterministically (and conditions on measurements when `track_measurements=true`).
- **Noise & configuration:** Pass `noise=NoiseModel(...)` to `apply`, or `options=Options(noise=..., readout_noise=..., twirl=...)` to `sample` / `measure`.

## Documentation roadmap

1. **[Examples](examples.md)** — Progressive walkthroughs from basic circuits ([operation lists](examples.md#Operation-lists), [constructors](examples.md#Operations-through-one-entry-point), plotting) through [noise & conditional measurements](@ref conditional-measurements), [reset](@ref reset-and-records), [partial trace](@ref partial-trace), classical shadows, Trotter evolution, error mitigation, routing, and [monitored MPS circuits](@ref monitored-circuits).
2. **[Backends](backends.md)** — Detailed comparison, examples, and limits of `:statevector`, `:density_matrix`, `:tensor` (`:mps`), `:camps`, and `:phasepoly`.
3. **[Quantum Machine Learning](qml.md)** — Trainable gates, VQE, regression, XOR classification, gradient verification, noisy density-matrix training, and MPS truncation checks.
4. **[Quantum Error Correction](qec.md)** — Three-part progression: [stabilizer codes & ideal rounds](qec.md) → [noisy Shor/Steane/Knill gadgets & logical `T`](fault_tolerance.md) → [code distances & 15-to-1 magic-state factories](magic_factory.md).
5. **[OpenQASM](qasm.md)** — Importing/exporting the [supported OpenQASM 2 subset](qasm.md#Supported-subset), multi-register broadcasts, and error diagnostics.
6. **[Functions](functions.md)** — Organized API reference for every exported type and function.

## Installation & optional packages

Julia 1.10 or later is required:

```julia
using Pkg
Pkg.add(url="https://github.com/aydindeger/BlueTangle.jl")
using BlueTangle
```

- **Local development & tests:** `julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'`
- **Graphical plots (optional):** `plotq(ops)` prints boxed text diagrams with zero extra dependencies. Install `PyPlot` (`Pkg.add("PyPlot")`), load `using PyPlot`, and pass `backend=:pyplot` to `plotq` (or call `savefigure`).
- **PhasePoly backend (optional):** Install `Pkg.add(url="https://github.com/aydindeger/PhasePoly.jl")` and `import PhasePoly` to enable `phasepoly` and `backend=:phasepoly` ([PhasePoly example](examples.md#Optional-PhasePoly-backend)).
- **Linux glibc ≥ 2.41 note:** `PRIMA_jll 0.7.1` can fail to load with `cannot enable executable stack` ([PRIMA.jl#46](https://github.com/libprima/PRIMA.jl/issues/46)). Linux CI uses Ubuntu 24.04 pending an upstream binary rebuild.

## Citation

Aydin Deger, *"BlueTangle.jl: A Noisy and Dynamic Quantum Circuit Simulator"*,
[repository](https://github.com/aydindeger/BlueTangle.jl/) (2024).
