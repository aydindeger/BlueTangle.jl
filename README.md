# BlueTangle.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://deger.xyz/BlueTangle.jl)
[![Build Status](https://github.com/aydindeger/BlueTangle.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/aydindeger/BlueTangle.jl/actions/workflows/CI.yml?query=branch%3Amain)

**BlueTangle.jl** is a Julia toolkit for simulating noisy and dynamic quantum circuits—with unitary gates, Kraus noise channels, mid-circuit measurements, classical feed-forward, quantum error correction, Hamiltonian evolution, and variational circuits.

Write one circuit description and run it across five backends: **statevectors**, **density matrices**, **matrix product states (MPS)**, **Clifford-augmented MPS (CAMPS)**, and the optional **PhasePoly** extension.

Developed by [Aydin Deger](https://deger.xyz). Full guide: [**BlueTangle.jl Documentation**](https://deger.xyz/BlueTangle.jl).

---

## Installation

Requires **Julia 1.10+**.

```julia
using Pkg
Pkg.add(url="https://github.com/aydindeger/BlueTangle.jl")
using BlueTangle
```

Optional extensions (install only if needed):
```julia
Pkg.add("PyPlot")                                          # graphical circuit & measurement plots
Pkg.add(url="https://github.com/aydindeger/PhasePoly.jl")  # compact noiseless PhasePoly backend
```

For a local checkout (development, tests, and local docs):
```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=docs -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

> **Linux glibc ≥ 2.41 note:** `PRIMA_jll 0.7.1` can fail to load with `cannot enable executable stack` ([PRIMA.jl#46](https://github.com/libprima/PRIMA.jl/issues/46)). Linux CI uses Ubuntu 24.04 pending an upstream binary rebuild.

---

## Quickstart (Step by Step)

### Step 1 — Build a circuit (GHZ state)
Write circuits with explicit `Op(...)` objects or concise tuple shorthands (mixable with `ifOp` and `OpQC`). Qubit indices are 1-based, with qubit 1 as the most significant bit.

```julia
using BlueTangle

ops = [Op("H", 1), Op("CX", 1, 2), Op("CX", 2, 3)]
# Equivalent tuple shorthand: ops = [("H", 1), ("CX", 1, 2), ("CX", 2, 3)]

plotq(ops)       # boxed ASCII diagram (no plotting package needed)
get_stats(ops)   # qubit count, gate count, depth, 2-qubit counts
```

### Step 2 — Evolve, sample, and collect measurement records

| Call | Returns |
|:--|:--|
| `apply(state, ops)` / `apply(ops; backend=...)` | Evolved state (or `(state, bits)` with `track_measurements=true`) |
| `sample(state, shots)` / `sample(ops, shots; backend=...)` | Raw integer basis outcomes |
| `measure(state, shots)` / `measure(ops, shots; backend=...)` | `Measurement` with `.bitstr`, `.sample`, `.expect`, `.mag_moments`, `.mid_measurements` |

```julia
# Evolve directly or collect finite-shot statistics
state = apply(zero_state(3), ops)
m = measure(ops, 1000)
println("Expectation values: ", m.expect)
println("Magnetization moments: ", m.mag_moments)
println("⟨Z₁Z₂⟩ correlation: ", correlation(m, [1, 2]))

# Summarize existing raw draws, or request exact probabilities by omitting `shots`
draws = sample([("H", 1), ("CX", 1, 2)], 1000)
summary = Measurement(draws, 2)       # summary.bitstr == [0, 3], summary.sample ≈ [0.5, 0.5]
exact = measure(state)                # exact probabilities (MPS/CAMPS up to 16 qubits)

# Track mid-circuit measurements on single trajectories or across shots
measured_ops = [ops; Op("MZ", 1)]
final_state, bits = apply(zero_state(3), measured_ops; track_measurements=true)
m_mid = measure(measured_ops, 100)    # 100 per-shot bit vectors in m_mid.mid_measurements
```

### Step 3 — Switch backends, use CAMPS, and run MPS classical shadows
```julia
bell = [("H", 1), ("CX", 1, 2)]
measure(bell, 1000; backend=:statevector)
measure(bell, 1000; backend=:density_matrix)
measure(bell, 1000; backend=:tensor, cutoff=1e-12)
measure(bell, 1000; backend=:camps, cutoff=1e-12, maxdim=64)

# Clifford-Augmented MPS (`:camps`): separates Clifford tableau C from MPS core |φ⟩
st = camps([("H", 1), ("CX", 1, 2), ("CX", 2, 3), ("T", 2), ("CZ", 1, 3)]; N=3) # maxlinkdim(st) == 1
expect(st, "Z")
correlation(st, "X,Z", [1, 3])

# Subsystem classical shadows directly on MPS (reconstructs a 4×4 matrix without a 2^N statevector)
rho12 = shadow(ops, 1000; qubits=[1, 2], backend=:mps, cutoff=1e-12, maxdim=128)
```

### Step 4 — Add noise, mid-circuit feedback, and layout routing
```julia
noise = NoiseModel(Noise1("bit_flip", 0.002), Noise2("depolarizing", 0.01))

# Exact mixed-state ensemble (density matrix sums all Kraus branches)
rho = apply(ops; backend=:density_matrix, noise=noise)

# Dynamic circuit: measure q1 in Z, flip q2 if outcome is 1, then reset q1
dynamic = [("H", 1), Op("MZ", 1; if0="I", if1=Op("X", 2)), ("RESET", 1)]
m_dyn = measure(dynamic, 200; options=Options(noise=noise, twirl=true))

# Opt-in hardware routing & persistence
routed = route([("H", 1), ("CX", 1, 5)], Layout([1 1 1; 1 0 1]))
save_data(ops, m; options=Options(noise=noise), path="results.ser")
```

### Step 5 — Quantum Error Correction (ideal & noisy Steane `[[7,1,3]]`)

**Ideal encoding and recovery:**
```julia
using BlueTangle, LinearAlgebra

code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
damaged = apply(code.encode(logical), Op("Y", 3))
corrected = qec_round(code, damaged)
@assert abs2(dot(logical, code.decode(corrected.state))) ≈ 1
println("Measured syndrome: ", corrected.syndrome)
```

**Noisy physical preparation, Shor syndrome extraction, and logical readout:**
```julia
p = 1e-4
noise = NoiseModel("depolarizing", p)
prepared  = steane_prepare(:zero; noise, prep_error=p, measurement_error=p)
after_H   = code.apply(prepared.state, "H", 1; noise)
corrected = shor_qec_round(code, after_H; noise, prep_error=p, measurement_error=p)
readout   = steane_measure(code, corrected.state; basis=:X, noise, measurement_error=p)
println("Syndrome history: ", corrected.history, " | Logical X outcome: ", readout.outcome)
```

The [QEC learning path](examples/qec/README.md) covers encoded Bell pairs, a noisy 15-to-1 magic-state factory (`steane_distill15`), [one-bit addition with the `[[8,3,2]]` colour code](examples/qec/09_one_bit_adder.jl), [flagged Steane preparation, error correction and logical state tomography](examples/qec/10_steane_flag_tomography.jl), and [Goto's minimal-ancilla Steane `|0_L⟩` and `|H_L⟩` preparation](examples/qec/12_goto_steane_prep.jl).

### Step 6 — Hamiltonian Evolution, QML, OpenQASM & Optional Extensions

**Hamiltonian evolution (exact & Trotter):**
```julia
terms = [-1.0, "X,X", -0.8, "Z"]
exact_st = evolve(zero_state(4), hamiltonian(4, terms), 0.6)
trotter_st = apply(hamiltonian_exp(4, 0.6, terms; dt=0.05, order=2))
```

**Quantum Machine Learning (VQE / variational training):**
```julia
ansatz = [Op("RY", _RY, 1)]
energy(p) = real(expect(variational_apply(p, ansatz), gate.Z))
result = train(energy, [0.3]; iterations=30) # returns (loss, parameters, history)
```

**OpenQASM 2 import & export:**
```julia
source = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
h q[0];
cx q[0], q[1];
"""
qasm_ops = from_qasm(source; is_file=false)
to_qasm(qasm_ops, "bell.qasm")
@assert apply(from_qasm("bell.qasm"; is_file=true)) ≈ apply(qasm_ops)
```

**Optional graphical plotting (`PyPlot`) & `PhasePoly` backend:**
```julia
# With PyPlot installed:
using PyPlot
fig = plotq(ops; backend=:pyplot)
savefigure(fig, "circuit.png")

# With PhasePoly installed (noiseless supported gate set):
import PhasePoly
compact = phasepoly([("H", 1), ("H", 2), ("CZ", 1, 2), ("T", 1)])
expect(compact, "X"), correlation(compact, "X,Z", [1, 2])
```

---

## Documentation & Runnable Examples

| Guide | Topics covered |
|:--|:--|
| [Examples](docs/src/examples.md) | 23 step-by-step walkthroughs: operations, plotting, noise, feedback, resets, partial trace, shadows, Trotter, error mitigation, routing, monitored MPS |
| [Backends](docs/src/backends.md) | Side-by-side comparison and limits of `:statevector`, `:density_matrix`, `:mps`, `:camps`, and `:phasepoly` |
| [Quantum Machine Learning](docs/src/qml.md) | Trainable gates, VQE, regression, XOR classification, gradient checks, noisy & MPS training |
| [Quantum Error Correction](docs/src/qec.md) | Stabilizer codes, transversal gates, [noisy Shor/Steane/Knill gadgets](docs/src/fault_tolerance.md), [code distances & 15-to-1 factories](docs/src/magic_factory.md) |
| [OpenQASM](docs/src/qasm.md) | Importing/exporting OpenQASM 2, registers, measurements, and diagnostics |
| [Runnable Scripts](examples/README.md) | [`camps_clifford_t.jl`](examples/camps_clifford_t.jl) and the [QEC learning path (`01`–`12`)](examples/qec/README.md) |

---

## Citation

> Aydin Deger, *"BlueTangle.jl: A Noisy and Dynamic Quantum Circuit Simulator"*, [GitHub repository](https://github.com/aydindeger/BlueTangle.jl) (2024).
