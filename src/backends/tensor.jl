# Matrix Product State (ITensorMPS) trajectory backend.

"""
    N_MPS(N::Int)

Construct `N` ITensor `"Qubit"` site indices for MPS simulations.
"""
N_MPS(N::Int) = it.siteinds("Qubit", N)

# =============================================================================
# MPS state preparation
# =============================================================================

"""
    zero_state(sites::Vector)

Return the MPS product state |0…0⟩ on the supplied qubit sites.
"""
zero_state(M::Vector) = it.MPS(M, "0")

"""
    one_state(sites::Vector)

Return the MPS product state |1…1⟩ on the supplied qubit sites.
"""
one_state(M::Vector) = it.MPS(M, "1")

"""
    product_state(sites::Vector, bits::Vector)

Return the MPS computational-basis state specified by one 0/1 bit per site,
in the order of `sites`.
"""
product_state(M::Vector, list_of_qubits::Vector) = it.MPS(M, map(string, Int.(list_of_qubits)))

"""
    neel_state01(sites::Vector)

Return the MPS product state |0101…⟩ on the supplied qubit sites.
"""
neel_state01(M::Vector) = product_state(M, [isodd(i) ? 0 : 1 for i in eachindex(M)])

"""
    neel_state10(sites::Vector)

Return the MPS product state |1010…⟩ on the supplied qubit sites.
"""
neel_state10(M::Vector) = product_state(M, [isodd(i) ? 1 : 0 for i in eachindex(M)])

"""
    random_state(sites::Vector, chi::Int=1)

Return a random normalized MPS with bond dimension `chi` on `sites`.
"""
random_state(sites::Vector, chi::Int=1) = it.random_mps(sites; linkdims=chi)

"""
    plus_state(sites::Vector)

Return the MPS product state |+…+⟩ on the supplied qubit sites.
"""
plus_state(sites::Vector) = convert_X_basis(zero_state(sites))

"""
    minus_state(sites::Vector)

Return the MPS product state |-…-⟩ on the supplied qubit sites.
"""
minus_state(sites::Vector) = convert_X_basis(one_state(sites))

function convert_X_basis(state::Union{AbstractVector,it.MPS})
    N = get_N(state)
    for i in 1:N
        state = Op("H", i) * state
    end
    return state
end

# =============================================================================
# Conversion, overlaps, fidelity, entanglement entropy, and observables
# =============================================================================

maxlinkdim(psi::it.MPS) = it.maxlinkdim(psi)
maxlinkdim(mpo::it.MPO) = it.maxlinkdim(mpo)

"""
    to_state(psi::it.MPS)
    to_state(psi::it.MPS, sites::Vector)

Contract an MPS into a sparse statevector, with qubit 1 the most significant
tensor factor. The optional site list specifies the tensor-factor order.
The contraction materializes `2^N` amplitudes before constructing the sparse
vector, so memory use grows exponentially with the number of qubits.
"""
to_state(psi::it.MPS, M::Vector) = sa.sparse(reshape(its.array(its.contract(psi), reverse(M)), 1 << length(M)))
to_state(psi::it.MPS) = to_state(psi, it.siteinds(psi))

"""
    to_MPS(vec::AbstractVector, sites::AbstractVector; kwargs...)

Convert a statevector to an MPS on the supplied qubit sites, preserving the
convention that qubit 1 is the most significant bit. The vector must have
length `2^length(sites)`. Pass `cutoff` or `maxdim` through `kwargs` to control
the singular-value truncation during conversion.
"""
function to_MPS(vec::AbstractVector, sites::AbstractVector; kwargs...)
    length(vec) == (1 << length(sites)) || throw(DimensionMismatch("state size must match the qubit sites"))
    # Julia's first tensor index runs fastest; qubit 1 is our most significant bit.
    tensor = its.ITensor(reshape(Vector(vec), ntuple(_ -> 2, length(sites))), reverse(sites)...)
    return it.MPS(tensor, sites; kwargs...)
end

"""
    amplitude(psi::it.MPS, config::Vector)

Return the amplitude of a computational-basis configuration. Supply one bit
per qubit, ordered from qubit 1 to qubit N.
"""
function amplitude(psi::it.MPS, config::Vector)
    M = it.siteinds(psi)
    N = length(M)
    length(config) == N || throw(DimensionMismatch("config length ($(length(config))) must match system size ($N)"))
    V = it.ITensor(1.0)
    for j in 1:N
        V *= psi[j] * it.state(M[j], config[j] + 1)
    end
    return it.scalar(V)
end

"""
    inner(a, b)

Inner product `⟨a|b⟩` for statevectors and MPS.
"""
inner(ψ::AbstractVector, psi::it.MPS) = ψ' * to_state(psi)
inner(psi::it.MPS, ψ::AbstractVector) = conj(inner(ψ, psi))
inner(ψ::AbstractVector, ψ2::AbstractVector) = ψ' * ψ2
inner(psi::it.MPS, psi2::it.MPS) = it.inner(psi, psi2)

"""
    fidelity(a, b)

State fidelity `|⟨a|b⟩|²` for pure states (statevector, MPS, `CAMPSState`) or
Uhlmann fidelity `(Tr √(√ρ σ √ρ))²` for density matrices.
"""
fidelity(ψ::AbstractVector, ψ2::AbstractVector) = abs2(ψ' * ψ2)
fidelity(psi::it.MPS, psi2::it.MPS) = abs2(inner(psi, psi2))
fidelity(psi::it.MPS, vec::AbstractVector) = abs2(inner(psi, vec))
fidelity(vec::AbstractVector, psi::it.MPS) = abs2(inner(vec, psi))

function fidelity(rho::AbstractMatrix, sigma::AbstractMatrix)
    size(rho) == size(sigma) || throw(DimensionMismatch("density matrices must have matching dimensions"))
    F = la.eigen(la.Hermitian(Matrix{ComplexF64}(rho)))
    sqrt_rho = F.vectors * la.Diagonal(sqrt.(max.(0.0, F.values))) * F.vectors'
    vals = la.eigvals(la.Hermitian(sqrt_rho * Matrix{ComplexF64}(sigma) * sqrt_rho))
    return sum(v -> sqrt(max(0.0, v)), vals)^2
end

function entanglement_entropy(psi::it.MPS, b::Int; spectrum_bool::Bool=false)
    ψ = copy(psi)
    N = length(ψ)
    (1 <= b < N) || throw(ArgumentError("b must satisfy 1 <= b < $N (cut between b and b+1)"))

    s = it.siteinds(ψ)
    it.orthogonalize!(ψ, b)
    left_inds = b == 1 ? (s[b],) : (it.linkind(ψ, b - 1), s[b])
    _, S, _ = it.svd(ψ[b], left_inds)

    d = it.dim(it.commonind(S))
    p = Vector{Float64}(undef, d)
    @inbounds for n in 1:d
        p[n] = abs2(S[n, n])
    end

    Z = sum(p)
    if Z == 0.0
        return spectrum_bool ? (0.0, Float64[]) : 0.0
    end
    p ./= Z
    p = filter(>(0.0), p)
    SvN = -sum(pk -> pk * log(pk), p)
    return spectrum_bool ? (SvN, sort!(-log.(p))) : SvN
end

function entanglement_entropy(psi::it.MPS; spectrum_bool::Bool=false)
    length(psi) == 1 && return spectrum_bool ? (0.0, [0.0]) : 0.0
    return entanglement_entropy(psi, length(psi) ÷ 2; spectrum_bool=spectrum_bool)
end

expect(psi::it.MPS, op_str::String) = it.expect(psi, op_str)
expect(psi::it.MPS, mpo::it.MPO) = it.inner(psi', mpo, psi)

function expect(psi::it.MPS, op::Op)
    applied = it.apply(op.expand(get_M(psi)), psi; cutoff=0.0)
    return real(it.inner(psi, applied))
end
expect(psi::it.MPS, name::String, qubit::Int) = expect(psi, Op(name, qubit))

function correlation(psi::it.MPS, names::String, qubits::Vector)
    operators = strip.(split(names, ','))
    length(operators) == length(qubits) || throw(DimensionMismatch("one operator is required per qubit"))
    result = copy(psi)
    sites = get_M(psi)
    for (name, qubit) in reverse(collect(zip(operators, qubits)))
        result = it.apply(it.op(gates(String(name)), sites[qubit]), result; cutoff=0.0)
    end
    return real(it.inner(psi, result))
end
correlation(psi::it.MPS, qubits::Vector) = correlation(psi, join(fill("Z", length(qubits)), ','), qubits)

# =============================================================================
# Local gate tensors, channels, measurements, and `apply`
# =============================================================================

# ITensor's first site index is the least significant matrix index, whereas
# BlueTangle's gate matrices list control, then the operated qubits.
_mat_to_tensor(sites::Vector, mat::AbstractMatrix, qubit::Int) = it.op(mat, sites[qubit])
_mat_to_tensor(sites::Vector, mat::AbstractMatrix, qubit::Int, target_qubit::Int) =
    it.op(mat, sites[target_qubit], sites[qubit])

function _operation_tensor(sites::Vector, mat::AbstractMatrix, qubit::Int, target_qubit::Int, control::Int)
    if control == -2
        return target_qubit == -1 ? _mat_to_tensor(sites, mat, qubit) :
                                    _mat_to_tensor(sites, mat, qubit, target_qubit)
    end
    controlled = kron(gate.P0, Matrix{eltype(mat)}(la.I, size(mat)...)) + kron(gate.P1, mat)
    if target_qubit == -1
        return it.op(controlled, sites[qubit], sites[control])
    end
    return it.op(controlled, sites[target_qubit], sites[qubit], sites[control])
end

function _apply_quantum_channel_mps(psi::it.MPS, channel::QuantumChannel, qubits::Int...; kwargs...)
    return _apply_quantum_channel_mps(psi, channel.kraus, qubits...; kwargs...)
end

# Zero-allocation test for whether K†K ≈ p I (returns (ok, p, rtol)).
function _kraus_uniform_weight(K::AbstractMatrix)
    d = size(K, 1)
    T = real(float(one(eltype(K))))
    tol = 8 * eps(T)
    diag_sum = 0.0
    @inbounds for j in 1:d
        col_norm_sq = 0.0
        for i in 1:d
            col_norm_sq += abs2(K[i, j])
        end
        diag_sum += col_norm_sq
    end
    p = diag_sum / d
    g_norm_sq = 0.0
    diff_norm_sq = 0.0
    @inbounds for j in 1:d
        for k in 1:d
            v = zero(promote_type(eltype(K), Float64))
            for i in 1:d
                v += conj(K[i, j]) * K[i, k]
            end
            av2 = abs2(v)
            g_norm_sq += av2
            diff_norm_sq += j == k ? abs2(v - p) : av2
        end
    end
    pi_norm_sq = d * p * p
    bound = tol * sqrt(max(g_norm_sq, pi_norm_sq))
    return sqrt(diff_norm_sq) <= bound, p, tol
end

function _is_scalar_identity(K::AbstractMatrix, rtol::Real)
    d = size(K, 1)
    s = K[1, 1]
    k_norm_sq = 0.0
    diff_norm_sq = 0.0
    @inbounds for j in 1:d, i in 1:d
        v = K[i, j]
        k_norm_sq += abs2(v)
        diff_norm_sq += i == j ? abs2(v - s) : abs2(v)
    end
    si_norm_sq = d * abs2(s)
    return sqrt(diff_norm_sq) <= rtol * sqrt(max(k_norm_sq, si_norm_sq))
end

function _apply_quantum_channel_mps(psi::it.MPS, kraus_ops::Vector{<:AbstractMatrix},
                                    qubits::Int...; kwargs...)
    sites = get_M(psi)
    local_sites = sites[reverse(collect(qubits))]

    # Fast path for state-independent unitary-proportional Kraus channels (K†K = p I).
    n_k = length(kraus_ops)
    weights = Vector{Float64}(undef, n_k)
    state_independent = true
    chosen_tol = 0.0
    @inbounds for i in 1:n_k
        ok, w, tol = _kraus_uniform_weight(kraus_ops[i])
        if !ok
            state_independent = false
            break
        end
        weights[i] = w
        chosen_tol = max(chosen_tol, tol)
    end
    if state_independent
        index = _weighted_sample(weights)
        selected = kraus_ops[index]
        if isempty(kwargs) && _is_scalar_identity(selected, chosen_tol)
            return la.normalize(selected[1, 1] * psi)
        end
        return la.normalize(it.apply(it.op(selected, local_sites...), psi; kwargs...))
    end

    # General state-dependent Kraus channel: evaluate exact Born probabilities in MPS form.
    tensors = [it.op(K, local_sites...) for K in kraus_ops]
    branches = [it.apply(K, psi; cutoff=0.0) for K in tensors]
    probabilities = [la.norm(b)^2 for b in branches]
    index = _weighted_sample(probabilities)
    # Reuse the already-computed exact branch when no truncation kwargs were passed.
    isempty(kwargs) && return la.normalize(branches[index])
    return la.normalize(it.apply(tensors[index], psi; kwargs...))
end

function apply_noise(psi::it.MPS, op::QuantumOps, noise::NoiseModel; kwargs...)
    (hasproperty(op, :noisy) && op.noisy) || return psi
    if op.q == 1
        if op.control == -2
            noise.q1 isa QuantumChannel && return _apply_quantum_channel_mps(psi, noise.q1, op.qubit; kwargs...)
        elseif noise.q2 isa QuantumChannel
            return _apply_quantum_channel_mps(psi, noise.q2, op.control, op.qubit; kwargs...)
        end
    elseif op.q == 2 && noise.q2 isa QuantumChannel
        return _apply_quantum_channel_mps(psi, noise.q2, op.qubit, op.target_qubit; kwargs...)
    end
    return psi
end

function _extract_mps_trunc_kwargs(kwargs)
    has_c = haskey(kwargs, :cutoff)
    has_m = haskey(kwargs, :maxdim)
    if has_c && has_m
        return (cutoff=kwargs[:cutoff], maxdim=kwargs[:maxdim])
    elseif has_c
        return (cutoff=kwargs[:cutoff],)
    elseif has_m
        return (maxdim=kwargs[:maxdim],)
    end
    return (;)
end

function apply(
    psi::it.MPS,
    op::QuantumOps;
    noise::Union{NoiseModel,Bool}=false,
    track_measurements::Bool=false,
    kwargs...
)
    _unsupported_keyword_check(kwargs, (:cutoff, :maxdim, :pars))
    M = get_M(psi)
    mid_measurements = Int[]
    dim_kw = _extract_mps_trunc_kwargs(kwargs)

    if op isa OpF
        if op.data isa Vector{<:QuantumOps}
            if track_measurements
                psi, mid_measurements = apply(psi, op.data; noise=noise, track_measurements=true, dim_kw...)
            else
                psi = apply(psi, op.data; noise=noise, dim_kw...)
            end
        else
            psi = op.apply(psi; dim_kw...)
        end
    elseif op isa OpQC
        if op.q == 1
            psi = _apply_quantum_channel_mps(psi, op.kraus, op.qubit; dim_kw...)
        elseif op.q == 2
            psi = _apply_quantum_channel_mps(psi, op.kraus, op.qubit, op.target_qubit; dim_kw...)
        elseif op.q == 3
            psi = _apply_quantum_channel_mps(psi, op.kraus, op.qubit, op.qubit + 1, op.qubit + 2; dim_kw...)
        end
    elseif op.type == "🔬"
        if op isa ifOp
            psi, record = op.born_apply(psi, noise; track_measurements=track_measurements, kwargs...)
            track_measurements && append!(mid_measurements, record)
        else
            psi, ind = _born_measure(psi, op)
            track_measurements && push!(mid_measurements, ind)
        end
    elseif op.type == "f"
        psi = la.normalize(it.apply(op.expand(M, kwargs[:pars]...), psi; dim_kw...))
    else
        psi = la.normalize(it.apply(op.expand(M), psi; dim_kw...))
    end

    if noise isa NoiseModel
        psi = apply_noise(psi, op, noise; dim_kw...)
    end
    return track_measurements ? (psi, mid_measurements) : psi
end

"""
    born_measure_Z(psi::it.MPS, qubit::Int)

Sample a Z measurement of one qubit in a normalized MPS. Return the normalized
`(collapsed_mps, bit)`, with bit 0 for `|0⟩` and 1 for `|1⟩`.
All sites remain in the MPS. Use `apply(psi, Op("MZ", qubit); track_measurements=true)`
for the common measurement-record interface.
"""
function born_measure_Z(psi::it.MPS, qubit::Int)
    out = copy(psi)
    si = get_M(out)[qubit]
    it.orthogonalize!(out, qubit)
    psij = out[qubit]
    rho_j = it.prime(it.dag(psij), si) * psij
    p0 = max(0.0, real(rho_j[si' => 1, si => 1]))
    p1 = max(0.0, real(rho_j[si' => 2, si => 2]))
    total = p0 + p1
    ind = rand() < (total > 0 ? p0 / total : 0.5) ? 0 : 1
    proj = ind == 0 ? gate.P0 : gate.P1
    chosen = ind == 0 ? p0 : p1
    # Project directly on the orthogonality center (exact, O(χ²) instead of full MPS apply).
    proj_site = it.noprime(it.op(proj, si) * psij)
    out[qubit] = chosen > 0 ? proj_site / sqrt(chosen) : proj_site
    return out, ind
end

function _born_measure(psi::it.MPS, o::QuantumOps)
    sites = get_M(psi)
    rotation = _measurement_mat(_resolve_measurement_name(o.name))
    if rotation === gate.I
        return born_measure_Z(psi, o.qubit)
    end
    psi = la.normalize(it.apply(it.op(rotation, sites[o.qubit]), psi))
    psi, bit = born_measure_Z(psi, o.qubit)
    psi = la.normalize(it.apply(it.op(rotation', sites[o.qubit]), psi))
    return psi, bit
end

function __ifOp_apply(psi::it.MPS, name::String, qubit::Int,
                      if0::Vector{Op}, if1::Vector{Op}, noise=false;
                      track_measurements::Bool=false, kwargs...)
    sites = get_M(psi)
    rotation = _measurement_mat(_resolve_measurement_name(name))
    if rotation === gate.I
        psi, ind = born_measure_Z(psi, qubit)
    else
        psi = la.normalize(it.apply(it.op(rotation, sites[qubit]), psi))
        psi, ind = born_measure_Z(psi, qubit)
        psi = la.normalize(it.apply(it.op(rotation', sites[qubit]), psi))
    end
    return _apply_conditional_branch(psi, ind, if0, if1, noise; track_measurements, kwargs...)
end

# =============================================================================
# Sampling from statevectors & MPS
# =============================================================================

"""
    prob(state::Union{AbstractVector,it.MPS}, shots::Int, select_qubit::Int) -> (P0, P1)

Estimate probabilities of measuring 0 and 1 on `select_qubit` from `shots` samples.
"""
function prob(state::Union{AbstractVector,it.MPS}, shots::Int, select_qubit::Int)
    shots > 0 || throw(ArgumentError("shots must be positive"))
    1 <= select_qubit <= get_N(state) || throw(ArgumentError("invalid selected qubit"))
    samples = sample_bit(state, shots)
    ones_count = sum(b[select_qubit] for b in samples)
    P1 = ones_count / shots
    return 1.0 - P1, P1
end

"""
    sample_bit(state, shots::Int=1; basis="Z") -> Vector{Vector{Int}}

Sample `shots` computational-basis bitstrings (in `"Z"` or `"X"` basis) from
a statevector or MPS.
"""
function sample_bit(state::AbstractVector, shots::Int=1; basis::AbstractString="Z")
    shots >= 0 || throw(ArgumentError("shots must be nonnegative"))
    b = uppercase(String(basis))
    if b == "X"
        state = convert_X_basis(state)
    elseif b != "Z"
        throw(ArgumentError("basis must be Z or X"))
    end
    return int2bin.(sample(state, shots), get_N(state))
end

function sample_bit(psi::it.MPS, shots::Int=1; basis::AbstractString="Z")
    shots >= 0 || throw(ArgumentError("shots must be nonnegative"))
    b = uppercase(String(basis))
    MPS = copy(psi)
    if b == "X"
        MPS = convert_X_basis(MPS)
    elseif b != "Z"
        throw(ArgumentError("basis must be Z or X"))
    end

    N = get_N(MPS)
    if N <= 10 && shots >= max(256, 1 << N)
        return int2bin.(sample(to_state(MPS), shots), N)
    end
    it.orthogonalize!(MPS, 1)
    return [it.sample(MPS) .- 1 for _ in 1:shots]
end

function sample(psi::it.MPS, shots)
    N = get_N(psi)
    if N <= 10 && shots >= max(256, 1 << N)
        return sample(to_state(psi), shots)
    end
    return bin2int.(sample_bit(psi, shots))
end

"""
    sample_exact(psi::it.MPS; max_qubits=16)

Return `(outcomes, probabilities)` for all `2^N` basis states of `psi`.
"""
function sample_exact(psi::it.MPS; max_qubits::Int=16)
    N = get_N(psi)
    N <= max_qubits ||
        throw(ArgumentError("exact MPS probabilities require 2^N outcomes; use measure(psi, shots), or explicitly raise max_qubits"))
    return collect(0:(1 << N) - 1), Vector(abs2.(to_state(psi)))
end
