# Statevector simulation backend with matrix-free local gate, measurement,
# noise-channel, and observable kernels.

# =============================================================================
# Matrix-free local gate kernels (shared by `apply` and `variational_apply`)
# =============================================================================

function _validate_local_gate_args(dim::Int, matrix::AbstractMatrix,
                                   qubit::Int, target::Int, control::Int)
    ispow2(dim) || throw(DimensionMismatch("state length must be a positive power of two"))
    N = trailing_zeros(dim)
    1 <= qubit <= N || throw(ArgumentError("qubit must be within the state register"))
    target == -1 || (1 <= target <= N && target != qubit) ||
        throw(ArgumentError("target must be a distinct qubit within the state register"))
    control == -2 || (1 <= control <= N && control != qubit && control != target) ||
        throw(ArgumentError("control must be a distinct qubit within the state register"))
    local_dim = target == -1 ? 2 : 4
    size(matrix) == (local_dim, local_dim) ||
        throw(DimensionMismatch("gate matrix dimensions do not match its operands"))
    return N
end

function _apply_local_gate!(state::Vector, matrix::AbstractMatrix,
                            qubit::Int, target::Int, control::Int)
    dim = length(state)
    N = _validate_local_gate_args(dim, matrix, qubit, target, control)

    first_bit = 1 << (N - qubit)
    control_bit = control == -2 ? 0 : (1 << (N - control))

    if target == -1
        m11 = matrix[1, 1]; m12 = matrix[1, 2]
        m21 = matrix[2, 1]; m22 = matrix[2, 2]
        step = first_bit << 1
        if control_bit == 0
            @inbounds for block in 0:step:(dim - 1), offset in 0:(first_bit - 1)
                i = block + offset + 1
                j = i + first_bit
                a, b = state[i], state[j]
                state[i] = m11 * a + m12 * b
                state[j] = m21 * a + m22 * b
            end
        else
            @inbounds for block in 0:step:(dim - 1), offset in 0:(first_bit - 1)
                base = block + offset
                (base & control_bit) == control_bit || continue
                i = base + 1
                j = i + first_bit
                a, b = state[i], state[j]
                state[i] = m11 * a + m12 * b
                state[j] = m21 * a + m22 * b
            end
        end
    else
        second_bit = 1 << (N - target)
        operated_bits = first_bit | second_bit
        low_bit, high_bit = minmax(first_bit, second_bit)
        low_step = low_bit << 1
        high_step = high_bit << 1

        m11 = matrix[1, 1]; m12 = matrix[1, 2]; m13 = matrix[1, 3]; m14 = matrix[1, 4]
        m21 = matrix[2, 1]; m22 = matrix[2, 2]; m23 = matrix[2, 3]; m24 = matrix[2, 4]
        m31 = matrix[3, 1]; m32 = matrix[3, 2]; m33 = matrix[3, 3]; m34 = matrix[3, 4]
        m41 = matrix[4, 1]; m42 = matrix[4, 2]; m43 = matrix[4, 3]; m44 = matrix[4, 4]

        if control_bit == 0
            # Three nested strided loops visit every valid 4-tuple once with zero skipped indices.
            @inbounds for b2 in 0:high_step:(dim - 1),
                          b1 in 0:low_step:(high_bit - 1),
                          b0 in 0:(low_bit - 1)
                base = b2 + b1 + b0
                i = base + 1
                j = base + second_bit + 1
                k = base + first_bit + 1
                l = base + operated_bits + 1
                a, b, c, d = state[i], state[j], state[k], state[l]
                state[i] = m11 * a + m12 * b + m13 * c + m14 * d
                state[j] = m21 * a + m22 * b + m23 * c + m24 * d
                state[k] = m31 * a + m32 * b + m33 * c + m34 * d
                state[l] = m41 * a + m42 * b + m43 * c + m44 * d
            end
        else
            @inbounds for b2 in 0:high_step:(dim - 1),
                          b1 in 0:low_step:(high_bit - 1),
                          b0 in 0:(low_bit - 1)
                base = b2 + b1 + b0
                (base & control_bit) == control_bit || continue
                i = base + 1
                j = base + second_bit + 1
                k = base + first_bit + 1
                l = base + operated_bits + 1
                a, b, c, d = state[i], state[j], state[k], state[l]
                state[i] = m11 * a + m12 * b + m13 * c + m14 * d
                state[j] = m21 * a + m22 * b + m23 * c + m24 * d
                state[k] = m31 * a + m32 * b + m33 * c + m34 * d
                state[l] = m41 * a + m42 * b + m43 * c + m44 * d
            end
        end
    end
    return state
end

# O(nnz) sparse local gate kernel for large sparse statevectors (avoids 2^N allocation).
function _apply_local_gate_sparse(state::sa.SparseVector, matrix::AbstractMatrix,
                                  qubit::Int, target::Int, control::Int)
    dim = length(state)
    N = _validate_local_gate_args(dim, matrix, qubit, target, control)
    T = promote_type(eltype(state), eltype(matrix))
    nzind, nzval = sa.findnz(state)
    isempty(nzind) && return sa.spzeros(T, dim)

    s_q = N - qubit
    bit_q = 1 << s_q
    bit_c = control == -2 ? 0 : (1 << (N - control))
    acc = Dict{Int,T}()

    if target == -1
        sizehint!(acc, 2 * length(nzind))
        m11 = T(matrix[1, 1]); m12 = T(matrix[1, 2])
        m21 = T(matrix[2, 1]); m22 = T(matrix[2, 2])
        @inbounds for idx in eachindex(nzind, nzval)
            col0 = nzind[idx] - 1
            amp = T(nzval[idx])
            if bit_c != 0 && iszero(col0 & bit_c)
                acc[col0 + 1] = get(acc, col0 + 1, zero(T)) + amp
            else
                base = col0 & ~bit_q
                if iszero(col0 & bit_q)
                    iszero(m11) || (acc[base + 1] = get(acc, base + 1, zero(T)) + m11 * amp)
                    iszero(m21) || (acc[base + bit_q + 1] = get(acc, base + bit_q + 1, zero(T)) + m21 * amp)
                else
                    iszero(m12) || (acc[base + 1] = get(acc, base + 1, zero(T)) + m12 * amp)
                    iszero(m22) || (acc[base + bit_q + 1] = get(acc, base + bit_q + 1, zero(T)) + m22 * amp)
                end
            end
        end
    else
        sizehint!(acc, 4 * length(nzind))
        s_t = N - target
        bit_t = 1 << s_t
        op_mask = bit_q | bit_t
        row_offsets = (0, bit_t, bit_q, op_mask)
        @inbounds for idx in eachindex(nzind, nzval)
            col0 = nzind[idx] - 1
            amp = T(nzval[idx])
            if bit_c != 0 && iszero(col0 & bit_c)
                acc[col0 + 1] = get(acc, col0 + 1, zero(T)) + amp
            else
                c_idx = (((col0 >> s_q) & 1) << 1) | ((col0 >> s_t) & 1) + 1
                base = (col0 & ~op_mask) + 1
                for r in 1:4
                    val = matrix[r, c_idx]
                    if !iszero(val)
                        row = base + row_offsets[r]
                        acc[row] = get(acc, row, zero(T)) + T(val) * amp
                    end
                end
            end
        end
    end

    rows = Int[]
    vals = T[]
    sizehint!(rows, length(acc))
    sizehint!(vals, length(acc))
    for (r, v) in acc
        if !iszero(v)
            push!(rows, r)
            push!(vals, v)
        end
    end
    return sa.sparsevec(rows, vals, dim)
end

function _apply_local_matrix(state::AbstractVector, matrix::AbstractMatrix,
                             qubit::Int, target::Int, control::Int)
    if state isa sa.SparseVector
        N = get_N(state)
        if N > 12 || sa.nnz(state) * 4 < length(state)
            return _apply_local_gate_sparse(state, matrix, qubit, target, control)
        end
        T = promote_type(eltype(state), eltype(matrix))
        vec = Vector{T}(state)
        _apply_local_gate!(vec, matrix, qubit, target, control)
        return sa.sparse(vec)
    end
    T = promote_type(eltype(state), eltype(matrix))
    vec = Vector{T}(state)
    return _apply_local_gate!(vec, matrix, qubit, target, control)
end

function _apply_local_matrix_owned!(vec::Vector, matrix::AbstractMatrix,
                                    qubit::Int, target::Int, control::Int)
    T = promote_type(eltype(vec), eltype(matrix))
    buf = T === eltype(vec) ? vec : Vector{T}(vec)
    return _apply_local_gate!(buf, matrix, qubit, target, control)
end

# Variational statevector entry points (preserve exact internal API tested in variational_state.jl).
function _variational_gate_matrix(op::Op, pars)
    op.type == "🔬" && throw(ArgumentError("the local variational kernel does not sample measurements"))
    return op.mat isa Function ? op.mat(pars...) : op.mat
end

function _variational_gate(state::AbstractVector, op::Op, pars=())
    matrix = _variational_gate_matrix(op, pars)
    result = Vector{promote_type(eltype(state), eltype(matrix))}(state)
    return _apply_local_gate!(result, matrix, op.qubit, op.target_qubit, op.control)
end

function _variational_gate!(state::Vector, op::Op, pars=())
    matrix = _variational_gate_matrix(op, pars)
    return _apply_local_matrix_owned!(state, matrix, op.qubit, op.target_qubit, op.control)
end

_variational_gate!(state::Vector, matrix::AbstractMatrix, qubit::Int, target::Int, control::Int) =
    _apply_local_gate!(state, matrix, qubit, target, control)

# =============================================================================
# Matrix-free Kraus channel probabilities and trajectory application
# =============================================================================

function __calc_prob(state::AbstractVector, kraus_vec::Vector, qubit::Int)
    pA = partial_trace(state, qubit)
    return [real(la.tr(kraus * pA * kraus')) for kraus in kraus_vec]
end

function __calc_prob(state::AbstractVector, kraus_vec::Vector, qubit::Int, target_qubit::Int)
    pA = partial_trace(state, [qubit, target_qubit])
    qubit > target_qubit && (pA = pA[[1, 3, 2, 4], [1, 3, 2, 4]])
    return [real(la.tr(kraus * pA * kraus')) for kraus in kraus_vec]
end

function __calc_prob3(state::AbstractVector, kraus_vec::Vector, first_qubit::Int)
    pA = partial_trace(state, [first_qubit, first_qubit + 1, first_qubit + 2])
    return [real(la.tr(kraus * pA * kraus')) for kraus in kraus_vec]
end

function __QuantumChannel_new_apply(state::AbstractVector, kraus_ops::Vector, qubit::Int)
    ind = _weighted_sample(__calc_prob(state, kraus_ops, qubit))
    return la.normalize(_apply_local_matrix(state, kraus_ops[ind], qubit, -1, -2))
end

function __QuantumChannel_new_apply(state::AbstractVector, kraus_ops::Vector, qubit::Int, target_qubit::Int)
    ind = _weighted_sample(__calc_prob(state, kraus_ops, qubit, target_qubit))
    return la.normalize(_apply_local_matrix(state, kraus_ops[ind], qubit, target_qubit, -2))
end

function __QuantumChannel_new_apply3(state::AbstractVector, kraus_ops::Vector, first_qubit::Int)
    N = get_N(state)
    ind = _weighted_sample(__calc_prob3(state, kraus_ops, first_qubit))
    return la.normalize(hilbert3(N, kraus_ops[ind], first_qubit) * state)
end

function _apply_kraus_owned!(vec::Vector, kraus_ops::Vector, qubit::Int)
    ind = _weighted_sample(__calc_prob(vec, kraus_ops, qubit))
    vec = _apply_local_matrix_owned!(vec, kraus_ops[ind], qubit, -1, -2)
    la.normalize!(vec)
    return vec
end

function _apply_kraus_owned!(vec::Vector, kraus_ops::Vector, qubit::Int, target_qubit::Int)
    ind = _weighted_sample(__calc_prob(vec, kraus_ops, qubit, target_qubit))
    vec = _apply_local_matrix_owned!(vec, kraus_ops[ind], qubit, target_qubit, -2)
    la.normalize!(vec)
    return vec
end

# =============================================================================
# Matrix-free Born measurements and conditional branches
# =============================================================================

function _born_measure_Z_owned!(vec::Vector, N::Int, qubit::Int)
    N == get_N(vec) || throw(DimensionMismatch("N must match the statevector size"))
    1 <= qubit <= N || throw(ArgumentError("qubit index $qubit out of range 1:$N"))
    bit = 1 << (N - qubit)
    step = bit << 1
    dim = length(vec)

    p0 = 0.0
    p1 = 0.0
    @inbounds for block in 0:step:(dim - 1), offset in 1:bit
        p0 += abs2(vec[block + offset])
        p1 += abs2(vec[block + offset + bit])
    end

    total = p0 + p1
    ind = rand() < (total > 0 ? p0 / total : 0.5) ? 0 : 1
    zero_offset = ind == 0 ? bit : 0
    keep_offset = ind == 0 ? 0 : bit
    norm_sq = ind == 0 ? p0 : p1
    inv_norm = norm_sq > 0 ? inv(sqrt(norm_sq)) : one(real(eltype(vec)))
    @inbounds for block in 0:step:(dim - 1), offset in 1:bit
        vec[block + offset + zero_offset] = zero(eltype(vec))
        vec[block + offset + keep_offset] *= inv_norm
    end
    return vec, ind
end

"""
    born_measure_Z(N::Int, state::AbstractVector, qubit::Int)

Sample a Z measurement of one qubit in a normalized `N`-qubit statevector.
Return `(collapsed_state, bit)`, with bit 0 for `|0⟩` and 1 for `|1⟩`.
The returned state is normalized and retains all qubits. Qubit 1 is the most
significant tensor factor. For other bases or automatic record collection, use
`apply(state, Op("MZ", qubit); track_measurements=true)` and its MX/MY variants.
"""
function born_measure_Z(N::Int, state::AbstractVector, qubit::Int)
    N == get_N(state) || throw(DimensionMismatch("N must match the statevector size"))
    1 <= qubit <= N || throw(ArgumentError("qubit index $qubit out of range 1:$N"))
    bit = 1 << (N - qubit)

    if state isa sa.SparseVector
        nzind, nzval = sa.findnz(state)
        p0 = 0.0
        p1 = 0.0
        @inbounds for k in eachindex(nzind, nzval)
            w = abs2(nzval[k])
            if iszero((nzind[k] - 1) & bit)
                p0 += w
            else
                p1 += w
            end
        end
        total = p0 + p1
        ind = rand() < (total > 0 ? p0 / total : 0.5) ? 0 : 1
        want_nonzero = ind == 1
        out_ind = Int[]
        out_val = eltype(state)[]
        norm_sq = 0.0
        @inbounds for k in eachindex(nzind, nzval)
            if (!iszero((nzind[k] - 1) & bit)) == want_nonzero
                v = nzval[k]
                push!(out_ind, nzind[k])
                push!(out_val, v)
                norm_sq += abs2(v)
            end
        end
        norm_sq > 0 && (out_val ./= sqrt(norm_sq))
        return sa.SparseVector(length(state), out_ind, out_val), ind
    end

    vec = Vector{promote_type(Float64, eltype(state))}(state)
    return _born_measure_Z_owned!(vec, N, qubit)
end

"""
    born_measure_Z(N::Int, state::AbstractVector, qubit1::Int, qubit2::Int)

Sample a joint Z measurement on two qubits of a normalized statevector and
return `(collapsed_state, outcome_index)`. This overload's second return value
is a **1-based index**, ordered as 00, 10, 01, 11 for `(qubit1, qubit2)`.
It is not the 0/1 bit returned by the single-qubit overload.
"""
function born_measure_Z(N::Int, state::AbstractVector, qubit1::Int, qubit2::Int)
    N == get_N(state) || throw(DimensionMismatch("N must match the statevector size"))
    (1 <= qubit1 <= N && 1 <= qubit2 <= N) || throw(ArgumentError("qubit indices out of range 1:$N"))
    qubit1 != qubit2 || throw(ArgumentError("qubit1 and qubit2 must differ"))
    s1 = N - qubit1
    s2 = N - qubit2
    probs = zeros(Float64, 4)

    if state isa sa.SparseVector
        nzind, nzval = sa.findnz(state)
        @inbounds for k in eachindex(nzind, nzval)
            b = nzind[k] - 1
            code = ((b >> s1) & 1) + 2 * ((b >> s2) & 1) + 1
            probs[code] += abs2(nzval[k])
        end
        ind = _weighted_sample(probs)
        out_ind = Int[]
        out_val = eltype(state)[]
        norm_sq = 0.0
        @inbounds for k in eachindex(nzind, nzval)
            b = nzind[k] - 1
            code = ((b >> s1) & 1) + 2 * ((b >> s2) & 1) + 1
            if code == ind
                v = nzval[k]
                push!(out_ind, nzind[k])
                push!(out_val, v)
                norm_sq += abs2(v)
            end
        end
        norm_sq > 0 && (out_val ./= sqrt(norm_sq))
        return sa.SparseVector(length(state), out_ind, out_val), ind
    end

    @inbounds for i in eachindex(state)
        b = i - 1
        code = ((b >> s1) & 1) + 2 * ((b >> s2) & 1) + 1
        probs[code] += abs2(state[i])
    end
    ind = _weighted_sample(probs)
    out = zeros(promote_type(Float64, eltype(state)), length(state))
    norm_sq = 0.0
    @inbounds for i in eachindex(state)
        b = i - 1
        code = ((b >> s1) & 1) + 2 * ((b >> s2) & 1) + 1
        if code == ind
            v = state[i]
            out[i] = v
            norm_sq += abs2(v)
        end
    end
    norm_sq > 0 && (out ./= sqrt(norm_sq))
    return out, ind
end

function _born_measure(state::AbstractVector, o::QuantumOps)
    N = get_N(state)
    rname = _resolve_measurement_name(o.name)
    rot = _measurement_mat(rname)
    if rot === gate.I
        return born_measure_Z(N, state, o.qubit)
    end
    rotated = _apply_local_matrix(state, rot, o.qubit, -1, -2)
    collapsed, ind = born_measure_Z(N, rotated, o.qubit)
    return _apply_local_matrix(collapsed, rot', o.qubit, -1, -2), ind
end

function _born_measure_owned!(vec::Vector, N::Int, name::String, qubit::Int)
    rname = _resolve_measurement_name(name)
    rot = _measurement_mat(rname)
    if rot === gate.I
        return _born_measure_Z_owned!(vec, N, qubit)
    end
    vec = _apply_local_matrix_owned!(vec, rot, qubit, -1, -2)
    vec, ind = _born_measure_Z_owned!(vec, N, qubit)
    vec = _apply_local_matrix_owned!(vec, rot', qubit, -1, -2)
    return vec, ind
end

function _apply_conditional_branch(state, bit, if0, if1, noise; track_measurements=false, kwargs...)
    ops = bit == 0 ? if0 : if1
    if track_measurements
        state, bits = apply(state, ops; noise=noise, track_measurements=true, kwargs...)
        return state, vcat(bit, bits)
    end
    return apply(state, ops; noise=noise, kwargs...), bit
end

function __ifOp_apply(state::AbstractVector, name::String, qubit::Int,
                      if0::Vector{Op}, if1::Vector{Op}, noise=false;
                      track_measurements=false, kwargs...)
    N = get_N(state)
    rname = _resolve_measurement_name(name)
    rot = _measurement_mat(rname)
    if rot === gate.I
        collapsed, ind = born_measure_Z(N, state, qubit)
    else
        rotated = _apply_local_matrix(state, rot, qubit, -1, -2)
        collapsed, ind = born_measure_Z(N, rotated, qubit)
        collapsed = _apply_local_matrix(collapsed, rot', qubit, -1, -2)
    end
    return _apply_conditional_branch(collapsed, ind, if0, if1, noise; track_measurements, kwargs...)
end

# =============================================================================
# Noise & single/multi-operation `apply` for statevectors
# =============================================================================

"""
    apply_noise(state, op::QuantumOps, noise::NoiseModel)

Apply the model's one- or two-qubit channel to the operands of `op`, provided
the operation has `noisy=true`. This function applies only the noise channel;
`apply(state, op; noise)` applies the gate followed by its noise.
Statevectors and MPS sample a Kraus branch; density matrices sum all branches.
"""
function apply_noise(state::Union{AbstractVector,AbstractMatrix}, op::QuantumOps, noise::NoiseModel)
    (hasproperty(op, :noisy) && op.noisy) || return state
    if op.q == 1 && op.control == -2
        return noise.q1 isa QuantumChannel ? __QuantumChannel_new_apply(state, noise.q1.kraus, op.qubit) : state
    elseif op.q == 1
        return noise.q2 isa QuantumChannel ? __QuantumChannel_new_apply(state, noise.q2.kraus, op.control, op.qubit) : state
    elseif op.q == 2
        return noise.q2 isa QuantumChannel ? __QuantumChannel_new_apply(state, noise.q2.kraus, op.qubit, op.target_qubit) : state
    end
    return state
end

function _apply_noise_owned!(vec::Vector, op::QuantumOps, noise::NoiseModel)
    (hasproperty(op, :noisy) && op.noisy) || return vec
    if op.q == 1 && op.control == -2
        return noise.q1 isa QuantumChannel ? _apply_kraus_owned!(vec, noise.q1.kraus, op.qubit) : vec
    elseif op.q == 1
        return noise.q2 isa QuantumChannel ? _apply_kraus_owned!(vec, noise.q2.kraus, op.control, op.qubit) : vec
    elseif op.q == 2
        return noise.q2 isa QuantumChannel ? _apply_kraus_owned!(vec, noise.q2.kraus, op.qubit, op.target_qubit) : vec
    end
    return vec
end

# Execute a single operation in-place on an owned dense statevector buffer.
function _apply_sv_owned!(vec::Vector, N::Int, op::QuantumOps,
                          noise::Union{NoiseModel,Bool},
                          track_measurements::Bool,
                          mid_measurements::Vector{Int},
                          preserve_sparse_for_callback::Bool,
                          kwargs)
    if op isa OpF
        if op.data isa Vector{<:QuantumOps}
            for nested in op.data
                vec = _apply_sv_owned!(vec, N, nested, noise, track_measurements,
                                       mid_measurements, preserve_sparse_for_callback, kwargs)
            end
        elseif op.data isa AbstractMatrix
            vec = op.data * vec
        else # opaque Function callback
            input = preserve_sparse_for_callback ? sa.sparse(vec) : vec
            # A callback may return a cached state. Later gates must own their buffer.
            vec = Vector(op.data(input))
        end
    elseif op isa OpQC
        if op.q == 1
            vec = _apply_kraus_owned!(vec, op.kraus, op.qubit)
        elseif op.q == 2
            vec = _apply_kraus_owned!(vec, op.kraus, op.qubit, op.target_qubit)
        else
            ind = _weighted_sample(__calc_prob3(vec, op.kraus, op.qubit))
            vec = Vector(la.normalize(hilbert3(N, op.kraus[ind], op.qubit) * vec))
        end
    elseif op.type == "🔬"
        if op isa ifOp
            vec, bit = _born_measure_owned!(vec, N, op.name, op.qubit)
            track_measurements && push!(mid_measurements, bit)
            branch = bit == 0 ? op.if01[1] : op.if01[2]
            for branch_op in branch
                vec = _apply_sv_owned!(vec, N, branch_op, noise, track_measurements,
                                       mid_measurements, preserve_sparse_for_callback, kwargs)
            end
        else
            vec, ind = _born_measure_owned!(vec, N, op.name, op.qubit)
            track_measurements && push!(mid_measurements, ind)
        end
    elseif op.type == "f"
        mat = op.mat(kwargs[:pars]...)
        vec = _apply_local_matrix_owned!(vec, mat, op.qubit, op.target_qubit, op.control)
    else
        vec = _apply_local_matrix_owned!(vec, op.mat, op.qubit, op.target_qubit, op.control)
    end

    if noise isa NoiseModel
        vec = _apply_noise_owned!(vec, op, noise)
    end
    return vec
end

"""
    apply(state::AbstractVector, op::QuantumOps; noise=false, track_measurements=false, kwargs...)

Return the state after applying an operation. Measurements and noise sample one
trajectory. Pass `track_measurements=true` to return `(state, bits)`.
"""
function apply(
    state::AbstractVector{<:Number},
    op::QuantumOps;
    noise::Union{NoiseModel,Bool}=false,
    track_measurements::Bool=false,
    kwargs...
)
    _unsupported_keyword_check(kwargs, (:pars,))
    mid_measurements = Int[]

    if op isa OpF
        if op.data isa Vector{<:QuantumOps}
            if track_measurements
                state, mid_measurements = apply(state, op.data; noise=noise, track_measurements=true, kwargs...)
            else
                state = apply(state, op.data; noise=noise, kwargs...)
            end
        else
            state = op.apply(state)
        end
    elseif op isa OpQC
        state = op.apply(state)
    elseif op.type == "🔬"
        if op isa ifOp
            state, record = op.born_apply(state, noise; track_measurements=track_measurements, kwargs...)
            track_measurements && append!(mid_measurements, record)
        else
            state, ind = _born_measure(state, op)
            track_measurements && push!(mid_measurements, ind)
        end
    elseif op.type == "f"
        mat = op.mat(kwargs[:pars]...)
        state = _apply_local_matrix(state, mat, op.qubit, op.target_qubit, op.control)
    else
        state = _apply_local_matrix(state, op.mat, op.qubit, op.target_qubit, op.control)
    end

    if noise isa NoiseModel
        state = apply_noise(state, op, noise)
    end
    return track_measurements ? (state, mid_measurements) : state
end

# Fast batch execution for statevectors: runs all gates in-place on a single dense
# buffer for registers up to N=14, preserving SparseVector return type if input was sparse.
function apply(
    psi::AbstractVector{<:Number},
    vector_of_ops::Union{_OpList,AbstractVector{Any}};
    noise::Union{NoiseModel,Bool}=false,
    track_measurements::Bool=false,
    kwargs...
)
    _unsupported_keyword_check(kwargs, (:pars,))
    N = get_N(psi)
    mid_measurements = Int[]

    if isempty(vector_of_ops)
        out = copy(psi)
        return track_measurements ? (out, mid_measurements) : out
    end

    # Keep large sparse registers sparse via O(nnz) single-op dispatch.
    if psi isa sa.SparseVector && N > 14
        state = psi
        for item in vector_of_ops
            op = _as_op(item)
            if track_measurements
                state, new_vals = apply(state, op; noise=noise, track_measurements=true, kwargs...)
                append!(mid_measurements, new_vals)
            else
                state = apply(state, op; noise=noise, kwargs...)
            end
        end
        return track_measurements ? (state, mid_measurements) : state
    end

    was_sparse = psi isa sa.SparseVector
    T = promote_type(Float64, eltype(psi))
    vec = Vector{T}(psi)
    for item in vector_of_ops
        op = _as_op(item)
        vec = _apply_sv_owned!(vec, N, op, noise, track_measurements, mid_measurements, was_sparse, kwargs)
    end
    result = was_sparse ? sa.sparse(vec) : vec
    return track_measurements ? (result, mid_measurements) : result
end

# =============================================================================
# Matrix-free statevector expectations & correlations
# =============================================================================

function _expect_1q_sv(state::AbstractVector, N::Int, mat::AbstractMatrix, qubit::Int)
    _validate_local_gate_args(length(state), mat, qubit, -1, -2)
    bit = 1 << (N - qubit)
    m11 = mat[1, 1]; m12 = mat[1, 2]
    m21 = mat[2, 1]; m22 = mat[2, 2]

    if state isa sa.SparseVector && (N > 12 || sa.nnz(state) * 4 < length(state))
        rho_q = partial_trace(state, qubit)
        return real(m11 * rho_q[1, 1] + m12 * rho_q[2, 1] + m21 * rho_q[1, 2] + m22 * rho_q[2, 2])
    end

    dense = state isa sa.SparseVector ? Vector(state) : state
    step = bit << 1
    dim = length(dense)
    acc = zero(promote_type(ComplexF64, eltype(dense), eltype(mat)))
    @inbounds for block in 0:step:(dim - 1), offset in 1:bit
        a = dense[block + offset]
        b = dense[block + offset + bit]
        acc += conj(a) * (m11 * a + m12 * b) + conj(b) * (m21 * a + m22 * b)
    end
    return real(acc)
end

function _expect_2q_sv(state::AbstractVector, N::Int, mat::AbstractMatrix, qubit::Int, target::Int)
    _validate_local_gate_args(length(state), mat, qubit, target, -2)
    if state isa sa.SparseVector && (N > 12 || sa.nnz(state) * 4 < length(state))
        rho2 = partial_trace(state, [qubit, target])
        qubit > target && (rho2 = rho2[[1, 3, 2, 4], [1, 3, 2, 4]])
        return real(la.tr(mat * rho2))
    end

    dense = state isa sa.SparseVector ? Vector(state) : state
    dim = length(dense)
    first_bit = 1 << (N - qubit)
    second_bit = 1 << (N - target)
    op_bits = first_bit | second_bit
    low_bit, high_bit = minmax(first_bit, second_bit)
    low_step = low_bit << 1
    high_step = high_bit << 1

    acc = zero(promote_type(ComplexF64, eltype(dense), eltype(mat)))
    @inbounds for b2 in 0:high_step:(dim - 1),
                  b1 in 0:low_step:(high_bit - 1),
                  b0 in 0:(low_bit - 1)
        base = b2 + b1 + b0
        a = dense[base + 1]
        b = dense[base + second_bit + 1]
        c = dense[base + first_bit + 1]
        d = dense[base + op_bits + 1]
        acc += conj(a) * (mat[1, 1]*a + mat[1, 2]*b + mat[1, 3]*c + mat[1, 4]*d) +
               conj(b) * (mat[2, 1]*a + mat[2, 2]*b + mat[2, 3]*c + mat[2, 4]*d) +
               conj(c) * (mat[3, 1]*a + mat[3, 2]*b + mat[3, 3]*c + mat[3, 4]*d) +
               conj(d) * (mat[4, 1]*a + mat[4, 2]*b + mat[4, 3]*c + mat[4, 4]*d)
    end
    return real(acc)
end

"""
    expect(state, op::Op)
    expect(state, name::String[, qubit])
    expect(state, matrix::AbstractMatrix)

Return the real part of an observable's expectation in a statevector or
density matrix. An `Op` specifies its own wires and a matrix acts on the full
register. A single-qubit gate name gives one value per qubit, or just the
selected value with `expect(state, "Z", qubit)`.
"""
function expect(state::AbstractVector, op::QuantumOps)
    N = get_N(state)
    if op isa Op && op.mat isa AbstractMatrix && op.control == -2 && op.type != "🔬"
        if op.q == 1
            return _expect_1q_sv(state, N, op.mat, op.qubit)
        elseif op.q == 2
            return _expect_2q_sv(state, N, op.mat, op.qubit, op.target_qubit)
        end
    end
    return real(state' * op.expand(N) * state)
end

function expect(state::AbstractVector, op_str::String)
    N = get_N(state)
    u = uppercase(strip(op_str))
    if u == "Z"
        # Single pass computes all N qubit Z expectations simultaneously.
        out = zeros(promote_type(Float64, real(eltype(state))), N)
        if state isa sa.SparseVector
            nzind, nzval = sa.findnz(state)
            @inbounds for k in eachindex(nzind, nzval)
                b = nzind[k] - 1
                p = abs2(nzval[k])
                for q in 1:N
                    out[q] += iszero((b >> (N - q)) & 1) ? p : -p
                end
            end
        else
            @inbounds for idx in eachindex(state)
                b = idx - 1
                p = abs2(state[idx])
                for q in 1:N
                    out[q] += iszero((b >> (N - q)) & 1) ? p : -p
                end
            end
        end
        return out
    end
    mat = gates(op_str)
    return [_expect_1q_sv(state, N, mat, q) for q in 1:N]
end

expect(state::AbstractVector, name::String, qubit::Int) = expect(state, Op(name, qubit))
expect(state::AbstractVector, matrix::AbstractMatrix) = real(state' * matrix * state)

function correlation(state::AbstractVector, list_of_operators::String, qubits_applied::Vector)
    N = get_N(state)
    ops_str = strip.(split(list_of_operators, ','))
    length(qubits_applied) == length(ops_str) ||
        throw(DimensionMismatch("qubit count ($(length(qubits_applied))) does not match operator count ($(length(ops_str)))"))

    ups = uppercase.(String.(ops_str))
    if allunique(qubits_applied) && all(u -> u in ("I", "X", "Y", "Z"), ups)
        xmask = 0
        zmask = 0
        ny = 0
        for (u, q) in zip(ups, qubits_applied)
            1 <= q <= N || throw(ArgumentError("qubit index $q out of range 1:$N"))
            bit = 1 << (N - q)
            if u == "X"
                xmask |= bit
            elseif u == "Z"
                zmask |= bit
            elseif u == "Y"
                xmask |= bit
                zmask |= bit
                ny += 1
            end
        end
        # P |i⟩ = i^ny * (-1)^popcount(i & zmask) |i ⊻ xmask⟩
        phase_y = (1.0 + 0.0im, 0.0 + 1.0im, -1.0 + 0.0im, 0.0 - 1.0im)[mod(ny, 4) + 1]
        acc = 0.0 + 0.0im
        if state isa sa.SparseVector
            nzind, nzval = sa.findnz(state)
            @inbounds for k in eachindex(nzind, nzval)
                i0 = nzind[k] - 1
                j = (i0 ⊻ xmask) + 1
                sign = isodd(count_ones(i0 & zmask)) ? -1.0 : 1.0
                acc += sign * conj(state[j]) * nzval[k]
            end
        else
            @inbounds for i in eachindex(state)
                i0 = i - 1
                j = (i0 ⊻ xmask) + 1
                sign = isodd(count_ones(i0 & zmask)) ? -1.0 : 1.0
                acc += sign * conj(state[j]) * state[i]
            end
        end
        return real(phase_y * acc)
    end

    matrix = expand_multi_op(list_of_operators, Int.(qubits_applied), N)
    return real(state' * matrix * state)
end

function correlation(state::AbstractVector, qubits::Vector)
    N = get_N(state)
    mask = 0
    for q in qubits
        1 <= q <= N || throw(ArgumentError("qubit index $q out of range 1:$N"))
        mask ⊻= (1 << (N - q))
    end
    acc = 0.0
    if state isa sa.SparseVector
        nzind, nzval = sa.findnz(state)
        @inbounds for k in eachindex(nzind, nzval)
            p = abs2(nzval[k])
            acc += isodd(count_ones((nzind[k] - 1) & mask)) ? -p : p
        end
    else
        @inbounds for i in eachindex(state)
            p = abs2(state[i])
            acc += isodd(count_ones((i - 1) & mask)) ? -p : p
        end
    end
    return acc
end

# =============================================================================
# State preparation across backends
# =============================================================================

"""
    product_state(bits::Vector; backend=:statevector)

Return the computational-basis product state specified by 0/1 `bits` (qubit 1
is the first entry / most significant bit) in the requested `backend`
(`:statevector`, `:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
function product_state(list_of_qubits::Vector; backend::Union{Symbol,AbstractString}=:statevector)
    all(b -> b == 0 || b == 1, list_of_qubits) ||
        throw(ArgumentError("product-state bits must be zero or one"))
    bits = Int.(list_of_qubits)
    N = length(bits)
    return _state_from_backend(
        backend,
        () -> sa.SparseVector(_statevector_dim(N), [Int(bin2int(bits)) + 1], [1.0 + 0.0im]),
        () -> product_state(N_MPS(N), bits),
        () -> begin
            st = CAMPSState(N)
            for (q, b) in enumerate(bits)
                b == 1 && _tableau_left_gate!(st.tableau, "X", q)
            end
            st
        end,
    )
end

"""
    neel_state01(N::Int; backend=:statevector)

Return the `N`-qubit Néel state `|0101…⟩` in the requested `backend`
(`:statevector`, `:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
neel_state01(N::Int; backend::Union{Symbol,AbstractString}=:statevector) =
    product_state([isodd(i) ? 0 : 1 for i in 1:N]; backend=backend)

"""
    neel_state10(N::Int; backend=:statevector)

Return the `N`-qubit Néel state `|1010…⟩` in the requested `backend`
(`:statevector`, `:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
neel_state10(N::Int; backend::Union{Symbol,AbstractString}=:statevector) =
    product_state([isodd(i) ? 1 : 0 for i in 1:N]; backend=backend)

"""
    Z3(N::Int, j=1; backend=:statevector)
"""
Z3(N::Int, j=1; backend::Union{Symbol,AbstractString}=:statevector) =
    product_state([mod(i + 2 - j + 1, 3) == 0 ? 1 : 0 for i in 1:N]; backend=backend)

"""
    Z3_s(N::Int)
"""
Z3_s(N::Int) = la.normalize(Z3(N, 1) + Z3(N, 2) + Z3(N, 3))

"""
    neel_state_s(N::Int)
"""
neel_state_s(N::Int) = (neel_state01(N) + neel_state10(N)) / sqrt(2)

"""
    random_product_state(N::Int; backend=:statevector)

Return a random computational-basis product state on `N` qubits in the
requested `backend` (`:statevector`, `:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
random_product_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector) =
    product_state(rand((0, 1), N); backend=backend)

"""
    zero_state(N::Int; backend=:statevector)

Return the `N`-qubit `|0…0⟩` state for the chosen backend:
`:statevector` (default, sparse vector), `:density_matrix` (sparse density
matrix), `:tensor` / `:mps` (`ITensorMPS.MPS`), or `:camps` (`CAMPSState`).
"""
function zero_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector)
    return _state_from_backend(
        backend,
        () -> sa.SparseVector(_statevector_dim(N), [1], [1.0 + 0.0im]),
        () -> zero_state(N_MPS(N)),
        () -> CAMPSState(N),
    )
end

"""
    one_state(N::Int; backend=:statevector)

Return the `N`-qubit `|1…1⟩` state for the chosen backend (`:statevector`,
`:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
function one_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector)
    return _state_from_backend(
        backend,
        () -> begin
            dim = _statevector_dim(N)
            sa.SparseVector(dim, [dim], [1.0 + 0.0im])
        end,
        () -> one_state(N_MPS(N)),
        () -> begin
            st = CAMPSState(N)
            for q in 1:N
                _tableau_left_gate!(st.tableau, "X", q)
            end
            st
        end,
    )
end

"""
    plus_state(N::Int; backend=:statevector)

Return the `N`-qubit `|+…+⟩` state for the chosen backend (`:statevector`,
`:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
function plus_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector)
    return _state_from_backend(
        backend,
        () -> begin
            dim = _statevector_dim(N)
            sa.SparseVector(fill((1.0 + 0.0im) / sqrt(dim), dim))
        end,
        () -> plus_state(N_MPS(N)),
        () -> begin
            st = CAMPSState(N)
            for q in 1:N
                _tableau_left_gate!(st.tableau, "H", q)
            end
            st
        end,
    )
end

"""
    minus_state(N::Int; backend=:statevector)

Return the `N`-qubit `|-…-⟩` state for the chosen backend (`:statevector`,
`:density_matrix`, `:tensor`/`:mps`, or `:camps`).
"""
function minus_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector)
    return _state_from_backend(
        backend,
        () -> begin
            dim = _statevector_dim(N)
            scale = (1.0 + 0.0im) / sqrt(dim)
            vals = Vector{ComplexF64}(undef, dim)
            @inbounds for i in 0:(dim - 1)
                vals[i + 1] = isodd(count_ones(i)) ? -scale : scale
            end
            sa.SparseVector(vals)
        end,
        () -> minus_state(N_MPS(N)),
        () -> begin
            st = CAMPSState(N)
            for q in 1:N
                _tableau_left_gate!(st.tableau, "X", q)
                _tableau_left_gate!(st.tableau, "H", q)
            end
            st
        end,
    )
end

"""
    random_state(N::Int; backend=:statevector, chi::Int=1)

Return a random normalized `N`-qubit state for the chosen backend
(`:statevector`, `:density_matrix`, `:tensor`/`:mps`, or `:camps`). `chi` sets
the bond dimension for `:tensor` and `:camps`.
"""
function random_state(N::Int; backend::Union{Symbol,AbstractString}=:statevector, chi::Int=1)
    return _state_from_backend(
        backend,
        () -> sa.sparse(la.normalize(rand(ComplexF64, _statevector_dim(N)))),
        () -> random_state(N_MPS(N), chi),
        () -> CAMPSState(random_state(N_MPS(N), chi)),
    )
end

# =============================================================================
# Sampling from statevectors
# =============================================================================

"""
    sample(state, shots) -> Vector

Return raw computational-basis outcomes sampled from a statevector, density
matrix, or MPS. Outcomes are integers starting at 0; qubit 1 is the most
significant bit. The state is not collapsed. Use `measure(state, shots)` for
summary statistics or `measure(state)` for exact probabilities.
"""
function sample(state::AbstractVector{<:Number}, shots)
    N = get_N(state)
    probs = abs2.(state)
    return sb.sample(0:(1 << N) - 1, sb.Weights(probs), shots)
end

function sample(state::sa.SparseVector{<:Number}, shots)
    get_N(state)
    indices, amplitudes = sa.findnz(state)
    return sb.sample(indices .- 1, sb.Weights(abs2.(amplitudes)), shots)
end

function sample_exact(state::AbstractVector{<:Number})
    probs = abs2.(state)
    indices = findall(!iszero, probs)
    return indices .- 1, probs[indices]
end

function sample_exact(state::sa.SparseVector{<:Number})
    a, b = sa.findnz(abs2.(state))
    return a .- 1, b
end
