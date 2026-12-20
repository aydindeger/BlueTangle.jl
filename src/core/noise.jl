# Quantum noise channels, NoiseModel, Kraus validation, and Pauli twirling.

"""
    noise_model1(model::String, p::Float64)

Return the single-qubit Kraus operators for the named noise `model` and parameter `p`.
"""
noise_model1(model::String, p::Float64) = noise_model(model, p; two_qubit=false)

"""
    noise_model2(model::String, p::Float64)

Return the independent two-qubit Kraus operators (`Kᵢ ⊗ Kⱼ`) for `model` and `p`.
"""
noise_model2(model::String, p::Float64) = noise_model(model, p; two_qubit=true)

"""
    noise_model(model::String, p::Union{Float64,ComplexF64}; two_qubit::Bool=false) -> Vector

Generate Kraus operators for a named single-qubit or independent two-qubit noise model:
- `"amplitude_damping"`: energy relaxation with damping parameter `γ = p`.
- `"phase_damping"`: pure dephasing scaling coherences by `sqrt(1 - p)`.
- `"phase_flip"`, `"bit_flip"`, `"bit_phase_flip"`: Z, X, or Y error with probability `p`.
- `"depolarizing"`: X, Y, or Z each with probability `p/3` (total error probability `p`).
- `"depolarizing_amp"`: X, Y, or Z each with probability `p/4`.
- `"rot_x"`, `"rot_y"`, `"rot_z"`, `"rot_p"`: coherent rotation/phase error by angle `p` (radians).
- `"rot_xyz"`: equal-probability coherent X, Y, Z rotations by angle `p`.
"""
function noise_model(model::String, p::Union{Float64,ComplexF64}; two_qubit::Bool=false)
    m = lowercase(model)
    ops = if m == "amplitude_damping"
        [[1.0 0.0; 0.0 sqrt(1 - p)], [0.0 sqrt(p); 0.0 0.0]]
    elseif m == "phase_damping"
        [[1.0 0.0; 0.0 sqrt(1 - p)], [0.0 0.0; 0.0 sqrt(p)]]
    elseif m == "phase_flip"
        [sqrt(1 - p) * gate.I, sqrt(p) * gate.Z]
    elseif m == "bit_flip"
        [sqrt(1 - p) * gate.I, sqrt(p) * gate.X]
    elseif m == "bit_phase_flip"
        [sqrt(1 - p) * gate.I, sqrt(p) * gate.Y]
    elseif m == "depolarizing_amp"
        [sqrt(1 - 3p / 4) * gate.I, sqrt(p / 4) * gate.X, sqrt(p / 4) * gate.Y, sqrt(p / 4) * gate.Z]
    elseif m == "depolarizing"
        [sqrt(1 - p) * gate.I, sqrt(p / 3) * gate.X, sqrt(p / 3) * gate.Y, sqrt(p / 3) * gate.Z]
    elseif m == "rot_z"
        [_RZ(p)]
    elseif m == "rot_y"
        [_RY(p)]
    elseif m == "rot_x"
        [_RX(p)]
    elseif m == "rot_p"
        [_P(p)]
    elseif m == "rot_xyz"
        [_RX(p), _RY(p), _RZ(p)] ./ sqrt(3)
    elseif _is_it_measurement(m)
        [gate.P0, gate.P1]
    else
        throw(ArgumentError("Unknown quantum error model: $model"))
    end

    return two_qubit ? [kron(Ki, Kj) for Ki in ops for Kj in ops] : ops
end

"""
    is_valid_quantum_channel(kraus::Vector) -> Bool

Checks for a nonempty list of finite square matrices of the same size and the
trace-preserving condition `sum(K' * K for K in kraus) ≈ I`. Complete positivity
already follows from the Kraus representation. Returns `false` for malformed
operators; supported qubit counts are checked separately by the constructors.
"""
function is_valid_quantum_channel(kraus_operators::Vector)
    isempty(kraus_operators) && return false
    first(kraus_operators) isa AbstractMatrix || return false
    n = size(kraus_operators[1], 1)
    n > 0 || return false
    all(K -> K isa AbstractMatrix{<:Number} && size(K) == (n, n) && all(isfinite, K),
        kraus_operators) || return false
    return isapprox(sum(K' * K for K in kraus_operators), la.I)
end

"""
    QuantumChannel(q::Int, model::String, p::Float64)
    QuantumChannel(model::String, kraus_ops::Vector{<:AbstractMatrix}, p::Float64)

Construct a channel acting on one or two qubits. A named model interprets `p`
as its noise-strength parameter; rotation models use radians. The Kraus
constructor infers the qubit count from the matrices and
checks trace preservation; its `p` argument is stored as metadata.

Kraus operators are copied on construction. The stored `kraus` list is shared
by the application and probability methods; direct edits are not revalidated.
Construct a new channel to validate changed operators.
"""
struct QuantumChannel
    q::Int
    name::String
    p::Float64
    kraus::Vector{AbstractMatrix}

    function QuantumChannel(model::String, kraus_ops::Vector{<:AbstractMatrix}, p::Float64)
        is_valid_quantum_channel(kraus_ops) ||
            throw(ArgumentError("Kraus operators must be nonempty, finite square matrices satisfying sum(K' * K) ≈ I"))
        d = size(kraus_ops[1], 1)
        d in (2, 4) ||
            throw(ArgumentError("QuantumChannel supports one or two qubits (2×2 or 4×4 Kraus operators)"))
        owned = AbstractMatrix[copy(K) for K in kraus_ops]
        q = trailing_zeros(d)
        return new(q, lowercase(model), p, owned)
    end

    function QuantumChannel(q::Int, model::String, p::Float64)
        q in (1, 2) || throw(ArgumentError("QuantumChannel supports one or two qubits"))
        m = lowercase(model)
        kraus_ops = q == 1 ? noise_model1(m, p) : noise_model2(m, p)
        return QuantumChannel(m, kraus_ops, p)
    end

    function QuantumChannel(model::String, p::Float64)
        m = lowercase(model)
        return QuantumChannel(m, noise_model1(m, p), p)
    end
end

# Zero-allocation callable proxies preserving `channel.prob(...)` and `channel.apply(...)`.
struct _ChannelProb <: Function
    ch::QuantumChannel
end
struct _ChannelApply <: Function
    ch::QuantumChannel
end

function (f::_ChannelProb)(state::Union{AbstractVector,AbstractMatrix}, qubit::Int)
    f.ch.q == 1 || throw(ArgumentError("2-qubit channel requires two qubit indices"))
    return __calc_prob(state, f.ch.kraus, qubit)
end
function (f::_ChannelProb)(state::Union{AbstractVector,AbstractMatrix}, qubit::Int, target_qubit::Int)
    f.ch.q == 2 || throw(ArgumentError("1-qubit channel accepts only one qubit index"))
    return __calc_prob(state, f.ch.kraus, qubit, target_qubit)
end

function (f::_ChannelApply)(state::Union{AbstractVector,AbstractMatrix}, qubit::Int)
    f.ch.q == 1 || throw(ArgumentError("2-qubit channel requires two qubit indices"))
    return __QuantumChannel_new_apply(state, f.ch.kraus, qubit)
end
function (f::_ChannelApply)(state::Union{AbstractVector,AbstractMatrix}, qubit::Int, target_qubit::Int)
    f.ch.q == 2 || throw(ArgumentError("1-qubit channel accepts only one qubit index"))
    return __QuantumChannel_new_apply(state, f.ch.kraus, qubit, target_qubit)
end

function Base.getproperty(ch::QuantumChannel, sym::Symbol)
    sym === :prob && return _ChannelProb(ch)
    sym === :apply && return _ChannelApply(ch)
    return getfield(ch, sym)
end
Base.propertynames(::QuantumChannel, private::Bool=false) = (:q, :name, :p, :kraus, :prob, :apply)

const AbstractQuantumChannel = Union{QuantumChannel, Bool}

"""
    Noise1(model::String, p::Float64)

Construct a one-qubit `QuantumChannel`. The meaning of `p` depends on the model:
for `"depolarizing"` it is the total probability of a nonidentity Pauli error;
for `"rot_x"`, `"rot_y"`, `"rot_z"`, and `"rot_p"` it is an angle in radians.
"""
Noise1(model::String, p::Float64) = QuantumChannel(1, model, p)

"""
    Noise2(model::String, p::Float64)

Construct a two-qubit `QuantumChannel` by taking tensor products of the
one-qubit model's Kraus operators. The same channel acts independently on
each operand, so `p` retains its per-qubit meaning from `Noise1`.
"""
Noise2(model::String, p::Float64) = QuantumChannel(2, model, p)

"""
    custom_noise(q::Int, name_of_model::String, kraus::Vector{<:AbstractMatrix}) -> QuantumChannel

Create a validated `q`-qubit (`q ∈ {1, 2}`) `QuantumChannel` from custom Kraus operators.
"""
function custom_noise(q::Int, name_of_model::String, kraus::Vector{<:AbstractMatrix})
    q in (1, 2) || throw(ArgumentError("custom noise supports one or two qubits"))
    all(K -> size(K) == (1 << q, 1 << q), kraus) ||
        throw(ArgumentError("Kraus dimensions do not match the requested qubit count"))
    return QuantumChannel(name_of_model, kraus, 0.0)
end

"""
    NoiseModel(one_qubit_channel, two_qubit_channel)
    NoiseModel(model::String, p::Float64)

Assign channels to noisy one- and two-qubit gates. Use `false` in either
channel slot to disable that part of the model. The named constructor uses
`Noise1(model, p)` and `Noise2(model, p)` with the same parameter.
Pass the result as `apply(state, ops; noise=model)` or through `Options`.
"""
struct NoiseModel
    q1::AbstractQuantumChannel
    q2::AbstractQuantumChannel

    function NoiseModel(n1::AbstractQuantumChannel, n2::AbstractQuantumChannel)
        if n1 isa QuantumChannel && n1.q != 1
            throw(ArgumentError("first channel of NoiseModel must act on 1 qubit, got $(n1.q)"))
        end
        if n2 isa QuantumChannel && n2.q != 2
            throw(ArgumentError("second channel of NoiseModel must act on 2 qubits, got $(n2.q)"))
        end
        return new(n1, n2)
    end

    NoiseModel(q1str::Vector, q2str::Vector) = NoiseModel(Noise1(q1str[1], q1str[2]), Noise2(q2str[1], q2str[2]))
    NoiseModel(q1str::String, val1::Float64, q2str::String, val2::Float64) = NoiseModel(Noise1(q1str, val1), Noise2(q2str, val2))
    NoiseModel(q1str::Vector, ::Bool) = NoiseModel(Noise1(q1str[1], q1str[2]), false)
    NoiseModel(::Bool, q2str::Vector) = NoiseModel(false, Noise2(q2str[1], q2str[2]))
    NoiseModel(model::String, p::Float64) = NoiseModel(Noise1(model, p), Noise2(model, p))
end
