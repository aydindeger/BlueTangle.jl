# Quantum Machine Learning

Every variational workflow in BlueTangle has three pieces:
1. An **operation list** containing trainable (function-valued) gates and fixed gates.
2. **`variational_apply(parameters, ops; init=...)`** to map a parameter vector to a state.
3. **`train(loss, initial_parameters; ...)`** to minimize any real scalar loss and return `(loss, parameters, history)`.

---

## Step 1 — Define trainable gates and ansätze

A function-valued gate (`Op("RY", _RY, q)` or custom `Op("rot", θ -> _RY(θ), q)`) consumes parameters in list order; fixed gates like `Op("RY(0.3)", q)` consume none.

```@example qml_gate
using BlueTangle

ops   = [Op("RY", _RY, 1)]    # 1 trainable parameter
fixed = [Op("RY(0.3)", 1)]    # 0 trainable parameters
@assert variational_apply([0.3], ops) ≈ apply(zero_state(1), fixed)
plotq(ops)
nothing # hide
```

Use built-in ansatz helpers for repeated layers:
- `EfficientSU2(N, reps, gates; deep_circuit=true)`: `reps + 1` rotation layers interleaved with `reps` CX layers.
- `generate_ansatz_circuit(N, reps, gates; deep_circuit=true)`: repeats `gates` exactly `reps` times.

```@example qml_generators
using BlueTangle

su2      = EfficientSU2(2, 1, ["RY"])
repeated = generate_ansatz_circuit(2, 2, ["RY", "CX"])
initial  = fill(0.3, 4) # two RY layers on two qubits
su2_state      = variational_apply(initial, su2)
repeated_state = variational_apply(initial, repeated)

custom = QuantumOps[Op("local RY", θ -> _RY(θ), 1), Op("CX", 1, 2), Op("local RZ", θ -> _RZ(θ), 2)]
@assert get_N(variational_apply([0.2, 0.4], custom)) == 2
plotq(custom)
nothing # hide
```

![Custom local parameterized gates in an ansatz](assets/figs/vqe_c2.png)

---

## Step 2 — Run VQE on a spin chain

Minimize `⟨ψ(θ)|H|ψ(θ)⟩` for the transverse-field Ising model `H = -∑ ZᵢZᵢ₊₁ - h ∑ Xᵢ` and compare against exact diagonalization:

```@example qml_vqe
using BlueTangle, LinearAlgebra

# 2-qubit exact ground state
H = hamiltonian(2, [-1.0, "Z,Z", -0.7, "X"])
ops = [Op("RY", _RY, 1), Op("RY", _RY, 2), Op("CX", 1, 2),
       Op("RY", _RY, 1), Op("RY", _RY, 2)]
energy(p) = real(expect(variational_apply(p, ops), H))

result = train(energy, fill(0.3, 4); iterations=40) # default optimizer: :lbfgs
exact_E = eigmin(Hermitian(Matrix(H)))
@assert isapprox(result.loss, exact_E; atol=1e-8)
(trained_energy=result.loss, exact_energy=exact_E)
```

For a 3-site chain with a shallower single-layer ansatz:

```@example vqe
using BlueTangle, LinearAlgebra

N = 3
H = hamiltonian(N, [-1.0, "Z,Z", -0.9, "X"])
exact_E = eigmin(Hermitian(Matrix(H)))
ops = vcat(QuantumOps[Op("RY", _RY, q) for q in 1:N], [Op("CX", q, q + 1) for q in 1:(N - 1)])
energy(p) = real(expect(variational_apply(p, ops), H))
result = train(energy, fill(0.3, N); iterations=40)
@assert exact_E - 1e-10 <= result.loss <= energy(fill(0.3, N)) + 1e-10
(exact=exact_E, variational=result.loss)
```

![Variational circuit for the three-site Ising model](assets/figs/vqe_c.png)

![Recorded energies compared with the exact ground-state energy](assets/figs/vqe_ising.png)

> **Optimizers:** `train` supports `:lbfgs` (default), `:adam`, `:descent`, `:radam`, `:momentum`, `:nesterov`, and derivative-free PRIMA methods (`:prima`, `:cobyla`, `:bobyqa`, `:newuoa`, `:uobyqa`, `:lincoa`). Pass `history=false` when you don't need the loss trace.

---

## Step 3 — Supervised regression (1D phase fit)

Pass `init=encoded_state` to `variational_apply` to evaluate the same trainable circuit on many data points. Here `RY(θ) RY(x)|0⟩` predicts `⟨Z⟩ = cos(x + θ)`:

```@example qml_regression
using BlueTangle

ops = [Op("RY", _RY, 1)]
xtrain = collect(range(-pi, pi; length=13))[1:12]
ytrain = cos.(xtrain .+ 0.65)
xtest  = xtrain .+ pi / 12
ytest  = cos.(xtest .+ 0.65)

predict(p, x) = real(expect(variational_apply(p, ops; init=_RY(x) * zero_state(1)), gate.Z))
loss(p) = sum((predict(p, x) - y)^2 for (x, y) in zip(xtrain, ytrain)) / length(xtrain)

fit = train(loss, [0.2]; iterations=30)
predictions = [predict(fit.parameters, x) for x in xtest]
test_mse = sum(abs2, predictions .- ytest) / length(ytest)
@assert loss([0.2]) ≈ 1 - cos(0.2 - 0.65)
@assert test_mse < 1e-10 && predictions ≈ cos.(xtest .+ only(fit.parameters))
(initial_mse=loss([0.2]), training_mse=fit.loss, heldout_mse=test_mse, fitted_phase=only(fit.parameters))
```

![Training loss and predictions at held-out feature values](assets/figs/qml_training.png)

---

## Step 4 — Two-qubit XOR classification

Encode two features `(x₁, x₂)` once into fixed input states, train a 3-parameter entangling ansatz with binary cross-entropy on 16 points, and evaluate on a 400-point held-out grid:

```@example qml_classification
using BlueTangle, Statistics

# Step 1: Prepare non-overlapping train (16 pts) and held-out test (400 pts) grids
train_levels = [-0.8, -0.3, 0.3, 0.8]
test_levels  = collect(range(-0.95, 0.95; length=20))
train_x = [[a, b] for a in train_levels for b in train_levels]
test_x  = [[a, b] for a in test_levels  for b in test_levels]
label(x) = Int(xor(x[1] > 0, x[2] > 0))
train_y, test_y = label.(train_x), label.(test_x)

# Step 2: Precompute feature-encoded input states
encoding = [Op("RY", _RY, 1), Op("RY", _RY, 2)]
encode(x) = variational_apply((pi / 2) .* x, encoding)
train_states, test_states = encode.(train_x), encode.(test_x)

# Step 3: Train 3-parameter ansatz on P(q2 = 1)
ansatz = [Op("RY", _RY, 1), Op("RY", _RY, 2), Op("CX", 1, 2), Op("RY", _RY, 2)]
function prob_class1(p, state)
    psi = variational_apply(p, ansatz; init=state)
    return abs2(psi[2]) + abs2(psi[4])
end
function loss(p)
    mean(eachindex(train_states)) do i
        pr = clamp(prob_class1(p, train_states[i]), 1e-12, 1 - 1e-12)
        y = train_y[i]
        -y * log(pr) - (1 - y) * log1p(-pr)
    end
end

result = train(loss, [0.2, 0.4, -0.1]; iterations=80)
train_probs = prob_class1.(Ref(result.parameters), train_states)
test_probs  = prob_class1.(Ref(result.parameters), test_states)
train_accuracy = mean((train_probs .>= 0.5) .== train_y)
test_accuracy  = mean((test_probs  .>= 0.5) .== test_y)
test_cross_entropy = mean(-y * log(p) - (1 - y) * log1p(-p) for (p, y) in zip(test_probs, test_y))
@assert test_accuracy >= 0.98

# Analytic sanity check at [π/2, π/2, 0]: p(x₁, x₂) = (1 - sin(πx₁/2)sin(πx₂/2))/2
@assert all(isapprox(prob_class1([pi / 2, pi / 2, 0.0], encode(x)),
                     (1 - sin(pi * x[1] / 2) * sin(pi * x[2] / 2)) / 2; atol=1e-12) for x in test_x)
(train_accuracy=train_accuracy, test_accuracy=test_accuracy,
 heldout_cross_entropy=round(test_cross_entropy; digits=4),
 min_confidence=round(minimum(max.(test_probs, 1 .- test_probs)); digits=4))
```

![Learned class-1 probabilities and the analytic XOR boundary](assets/figs/qml_classifier.png)

---

## Step 5 — Gradients, noisy training, and MPS truncation

| `gradient` option | Use when |
|:--|:--|
| `:forward` (default) | Differentiable statevector or deterministic density-matrix loss (`ForwardDiff`) |
| `:finite_difference` | Deterministic losses where `ForwardDiff` does not apply (e.g., MPS SVD truncation) |
| `p -> grad_vector` | Custom analytic or parameter-shift gradient of the full scalar loss |

### Check automatic differentiation vs. finite differences
```@example qml_gradient
using BlueTangle, ForwardDiff

ops = [Op("RY", _RY, 1)]
loss(p) = real(expect(variational_apply(p, ops), gate.Z))^2 # cos(θ)², derivative -sin(2θ)
p0, h = [0.37], 1e-5
ad = ForwardDiff.gradient(loss, p0)
fd = [(loss(p0 .+ h) - loss(p0 .- h)) / (2h)]
@assert isapprox(ad, fd; atol=1e-8) && ad ≈ [-sin(2 * only(p0))]
(automatic=ad, finite_difference=fd, analytic=[-sin(2 * only(p0))])
```

### Differentiable noisy training (density matrix)
Use a density-matrix initial state (`init=zero_state(N; backend=:density_matrix)`) so noise is a deterministic Kraus sum compatible with `ForwardDiff`:

```@example qml_noise
using BlueTangle

ops   = [Op("RY", _RY, 1)]
rho0  = zero_state(1; backend=:density_matrix)
noise = NoiseModel(Noise1("bit_flip", 0.02), false)
noisy_energy(p) = real(expect(variational_apply(p, ops; init=rho0, noise=noise), gate.Z))

fit = train(noisy_energy, [0.3]; iterations=30)
@assert isapprox(fit.loss, -(1 - 2 * 0.02); atol=1e-8)
fit.loss
```

### MPS training and checking truncation bias
Use `gradient=:finite_difference` for MPS losses and verify that tightening `maxdim` / `cutoff` does not change the optimum:

```@example qml_mps
using BlueTangle

ops = [Op("RY(0.8)", 1), Op("CX", 1, 2), Op("RY", _RY, 1)]
psi0 = zero_state(2; backend=:mps)
mps_energy(p; maxdim=1) = expect(variational_apply(p, ops; init=psi0, cutoff=0.0, maxdim=maxdim), "Z", 1)

fit = train(p -> mps_energy(p; maxdim=1), [0.3]; gradient=:finite_difference, iterations=30)
untruncated = mps_energy(fit.parameters; maxdim=2)
@assert isapprox(fit.loss, -1; atol=1e-8) && untruncated ≈ -cos(0.8)
(truncated_loss=fit.loss, untruncated_loss=untruncated)
```

---

## API reference

```@docs
variational_apply
train
EfficientSU2
generate_ansatz_circuit
```
