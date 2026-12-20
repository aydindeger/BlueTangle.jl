# Variational quantum algorithms: ansatz constructors, differentiable state
# evaluation (`variational_apply`), and unified optimization (`train`).

_parameter_count(op::QuantumOps) = op isa Op && op.mat isa Function ? _find_argument_number(op.mat) : 0

const _prima_models = (:prima, :cobyla, :uobyqa, :newuoa, :bobyqa, :lincoa)
const _gradient_models = (:adam, :descent, :gradient, :radam, :momentum, :nesterov, :lbfgs)
_optimizer_name(model) = Symbol(lowercase(String(model)))

function _new_optimizer(model::Symbol, parameters, iterations::Int, learning_rate::Real)
    model === :lbfgs && return OptimKit.LBFGS(; maxiter=iterations, verbosity=0)
    rule = if model === :adam
        Optimisers.Adam(learning_rate)
    elseif model === :descent || model === :gradient
        Optimisers.Descent(learning_rate)
    elseif model === :radam
        Optimisers.RAdam(learning_rate)
    elseif model === :momentum
        Optimisers.Momentum(learning_rate)
    elseif model === :nesterov
        Optimisers.Nesterov(learning_rate)
    else
        throw(ArgumentError("unknown optimizer: $model"))
    end
    return Optimisers.setup(rule, parameters)
end

"""
    EfficientSU2(N, reps=1, gates=["RY", "RZ"]; deep_circuit=true)

Return `reps+1` local rotation layers, separated by `reps` CX layers. Adjacent
CXs form a chain when `deep_circuit=true`; otherwise their bonds alternate in
disjoint layers.
"""
function EfficientSU2(N::Int, reps::Int=1, gates::Vector{String}=["RY", "RZ"];
                      deep_circuit::Bool=true)
    reps >= 0 || throw(ArgumentError("reps must be nonnegative"))
    names = String[]
    for layer in 0:reps
        append!(names, gates)
        layer < reps && push!(names, "CX")
    end
    return _variational_circuit_from_string(N, names; deep_circuit=deep_circuit)
end

"""
    generate_ansatz_circuit(N, reps=1, gates=["RY", "RZ", "CX"]; deep_circuit=true)

Repeat the supplied gate-name layers `reps` times. Bare rotation names make
trainable gates; explicit angles such as `"RY(0.3)"` remain fixed. Unlike
`EfficientSU2`, no final rotation layer is added automatically.
"""
function generate_ansatz_circuit(N::Int, reps::Int=1, gates::Vector{String}=["RY", "RZ", "CX"];
                                 deep_circuit::Bool=true)
    reps >= 0 || throw(ArgumentError("reps must be nonnegative"))
    return _variational_circuit_from_string(N, repeat(gates, reps); deep_circuit=deep_circuit)
end

function _variational_circuit_from_string(N::Int, names::Vector{String}; deep_circuit::Bool=false)
    N > 0 || throw(ArgumentError("N must be positive"))
    operations = QuantumOps[]
    two_qubit_layer = 0
    for raw_name in names
        # Preserve case-sensitive numeric expressions such as sin(pi/4).
        base = _clean_name(raw_name)
        name = occursin('(', raw_name) ? String(strip(raw_name)) : base
        two_qubit = _name_with_two_qubit_gates_bool(name)
        trainable = _name_with_arg_bool(name) && !occursin('(', name)
        first_site = two_qubit && !deep_circuit ? 1 + mod(two_qubit_layer, 2) : 1
        stride = two_qubit && !deep_circuit ? 2 : 1
        last_site = two_qubit ? N - 1 : N
        for site in first_site:stride:last_site
            target = two_qubit ? site + 1 : -1
            op = trainable ? Op(base, _parameterized_gates[base], site, target) : Op(name, site, target)
            push!(operations, op)
        end
        two_qubit_layer += two_qubit
    end
    return operations
end

_stochastic_operation(op::QuantumOps) = op isa Union{OpQC,ifOp} || (op isa Op && op.type == "🔬")
_stochastic_operation(op::OpF) = op.data isa Vector{<:QuantumOps} && any(_stochastic_operation, op.data)
_has_dual_numbers(x::AbstractArray) = eltype(x) <: Union{ForwardDiff.Dual,Complex{<:ForwardDiff.Dual}}
_has_dual_numbers(x) = false
_has_dual_gate(op::QuantumOps) = false
_has_dual_gate(op::Op) = op.mat isa AbstractMatrix && _has_dual_numbers(op.mat)
_has_dual_gate(op::OpF) = op.data isa Vector{<:QuantumOps} && any(_has_dual_gate, op.data)
_has_dual_gate(op::ifOp) = any(branch -> any(_has_dual_gate, branch), op.if01)

function _check_variational_gradient(state, differentiating::Bool, noise, stochastic::Bool)
    differentiating || return nothing
    if !(state isa AbstractMatrix) && (noise isa NoiseModel || stochastic)
        throw(ArgumentError("automatic differentiation through sampled noise/measurements is not an ensemble gradient; use a density-matrix initial state"))
    end
    state isa it.MPS &&
        throw(ArgumentError("ForwardDiff cannot reliably differentiate MPS decompositions; use train(...; gradient=:finite_difference)"))
    return nothing
end

"""
    variational_apply(parameters, ops; init=nothing, N=get_N(ops), noise=false, kwargs...)

Apply consecutive parameters to an operation list and return the final state.
The default input is `zero_state(N)`; explicit vector, density-matrix, and MPS
inputs are supported and are not modified. Each function-valued local gate
consumes one parameter per argument; fixed operations consume none. Vector
gates act directly on amplitudes without building full-register operators.
Differentiating sampled trajectories is rejected: use a density matrix for an
exact noisy ensemble, or define an explicit sampling estimator.
"""
function variational_apply(parameters::AbstractVector, ops::Vector{<:QuantumOps};
                           init=nothing, N::Int=isnothing(init) ? get_N(ops) : get_N(init),
                           noise::Union{Bool,NoiseModel}=false, kwargs...)
    N > 0 || throw(ArgumentError("supply N or an initial state for an empty circuit"))
    state = isnothing(init) ? zero_state(N) : init
    state isa Union{AbstractVector,AbstractMatrix,it.MPS} || throw(ArgumentError("invalid initial state"))
    get_N(state) == N || throw(DimensionMismatch("initial state does not have N qubits"))
    get_N(ops) <= N || throw(DimensionMismatch("an operation exceeds N qubits"))
    counts = Int[_parameter_count(op) for op in ops]
    dim = sum(counts)
    length(parameters) == dim || throw(DimensionMismatch("the circuit requires $dim parameters"))
    differentiating = _has_dual_numbers(parameters) || _has_dual_numbers(state) ||
                      any(_has_dual_gate, ops)
    _check_variational_gradient(state, differentiating, noise, any(_stochastic_operation, ops))
    state = state isa AbstractVector ? Vector(state) : copy(state)

    offset = 1
    for (op, count) in zip(ops, counts)
        _check_variational_gradient(state, _has_dual_numbers(state), noise, _stochastic_operation(op))
        parameters_for_gate = @view parameters[offset:(offset + count - 1)]
        if state isa Vector && op isa Op && op.type != "🔬"
            isempty(kwargs) || _unsupported_keyword_check(kwargs, ())
            state = _variational_gate!(state, op, parameters_for_gate)
            _check_variational_gradient(state, _has_dual_numbers(state), noise, false)
            noise isa NoiseModel && (state = _apply_noise_owned!(state, op, noise))
        elseif count > 0
            state = apply(state, op; pars=parameters_for_gate, noise=noise, kwargs...)
        else
            state = apply(state, op; noise=noise, kwargs...)
            # The next variational gate updates dense vectors in place.
            state isa Vector && _has_state_callback(op) && (state = copy(state))
        end
        offset += count
    end
    return state
end

variational_apply(parameters::AbstractVector, ops::Union{_OpList,AbstractVector{Any}}; kwargs...) =
    variational_apply(parameters, _as_ops(ops); kwargs...)

function _value_gradient(loss, parameters, gradient)
    if gradient === :forward
        result = ForwardDiff.DiffResults.GradientResult(parameters)
        config = ForwardDiff.GradientConfig(loss, parameters)
        return p -> begin
            ForwardDiff.gradient!(result, loss, p, config)
            # OptimKit retains old gradients, so return an independent copy.
            ForwardDiff.DiffResults.value(result), copy(ForwardDiff.DiffResults.gradient(result))
        end
    elseif gradient === :finite_difference
        return p -> begin
            g = similar(p)
            shifted = copy(p)
            for i in eachindex(p)
                step = cbrt(eps(eltype(p))) * max(one(eltype(p)), abs(p[i]))
                shifted[i] = p[i] + step
                plus = loss(shifted)
                shifted[i] = p[i] - step
                minus = loss(shifted)
                shifted[i] = p[i]
                g[i] = (plus - minus) / (2 * step)
            end
            loss(p), g
        end
    elseif gradient isa Function
        return p -> (loss(p), gradient(p))
    end
    throw(ArgumentError("gradient must be :forward, :finite_difference, or a gradient function"))
end

"""
    train(loss, initial_parameters; optimizer=:lbfgs, iterations=100,
          learning_rate=0.01, gradient=:forward, history=true)

Minimize a real scalar function of parameters. Returns `(loss, parameters, history)`
for every optimizer; inputs are not modified. Supported optimizers are LBFGS,
Adam, descent, RAdam, momentum, Nesterov, and derivative-free PRIMA methods.
"""
function train(loss, initial_parameters::AbstractVector; optimizer=:lbfgs,
               iterations::Int=100, learning_rate::Real=0.01,
               gradient=:forward, history::Bool=true)
    iterations >= 0 || throw(ArgumentError("iterations must be nonnegative"))
    (isfinite(learning_rate) && learning_rate > 0) ||
        throw(ArgumentError("learning_rate must be positive and finite"))
    all(p -> p isa Real && isfinite(p), initial_parameters) ||
        throw(ArgumentError("initial parameters must be finite real numbers"))
    parameters = collect(float.(initial_parameters))
    model = _optimizer_name(optimizer)
    model in (_prima_models..., _gradient_models...) || throw(ArgumentError("unknown optimizer: $optimizer"))
    losses = Float64[]
    if isempty(parameters) || iterations == 0
        value = loss(parameters)
        history && push!(losses, value)
        return (loss=value, parameters=parameters, history=losses)
    end
    if model in _prima_models
        objective = p -> begin
            value = loss(p)
            history && push!(losses, value)
            value
        end
        parameters, info = getproperty(pr, model)(objective, parameters; maxfun=iterations)
        return (loss=info.fx, parameters=parameters, history=losses)
    end
    fg = _value_gradient(loss, parameters, gradient)
    state = _new_optimizer(model, parameters, iterations, learning_rate)
    if model === :lbfgs
        parameters, value, _, _, trace = OptimKit.optimize(fg, parameters, state)
        history && append!(losses, trace[:, 1])
    else
        for _ in 1:iterations
            _, derivative = fg(parameters)
            state, parameters = Optimisers.update(state, parameters, derivative)
            history && push!(losses, loss(parameters))
        end
        value = history ? last(losses) : loss(parameters)
    end
    return (loss=value, parameters=parameters, history=losses)
end
