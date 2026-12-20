# Density-matrix ensemble evolution with matrix-free local gate & channel kernels.

# =============================================================================
# Matrix-free local density-matrix conjugation: ρ ↦ U ρ U†
# =============================================================================

function _apply_local_dm_dense!(rho::Matrix, matrix::AbstractMatrix,
                                qubit::Int, target::Int, control::Int)
    dim = size(rho, 1)
    N = _validate_local_gate_args(dim, matrix, qubit, target, control)
    first_bit = 1 << (N - qubit)
    control_bit = control == -2 ? 0 : (1 << (N - control))

    if target == -1
        m11 = matrix[1, 1]; m12 = matrix[1, 2]
        m21 = matrix[2, 1]; m22 = matrix[2, 2]
        c11 = conj(m11); c12 = conj(m12)
        c21 = conj(m21); c22 = conj(m22)
        step = first_bit << 1

        # Left multiply: rho ← U * rho (applied column-wise)
        @inbounds for col in 1:dim
            for block in 0:step:(dim - 1), offset in 0:(first_bit - 1)
                base = block + offset
                (control_bit == 0 || (base & control_bit) == control_bit) || continue
                i = base + 1
                j = i + first_bit
                a, b = rho[i, col], rho[j, col]
                rho[i, col] = m11 * a + m12 * b
                rho[j, col] = m21 * a + m22 * b
            end
        end
        # Right multiply: rho ← rho * U† (applied row-wise with conj(U))
        @inbounds for block in 0:step:(dim - 1), offset in 0:(first_bit - 1)
            base = block + offset
            (control_bit == 0 || (base & control_bit) == control_bit) || continue
            i = base + 1
            j = i + first_bit
            for row in 1:dim
                a, b = rho[row, i], rho[row, j]
                rho[row, i] = c11 * a + c12 * b
                rho[row, j] = c21 * a + c22 * b
            end
        end
    else
        second_bit = 1 << (N - target)
        op_bits = first_bit | second_bit
        low_bit, high_bit = minmax(first_bit, second_bit)
        low_step = low_bit << 1
        high_step = high_bit << 1

        m11 = matrix[1, 1]; m12 = matrix[1, 2]; m13 = matrix[1, 3]; m14 = matrix[1, 4]
        m21 = matrix[2, 1]; m22 = matrix[2, 2]; m23 = matrix[2, 3]; m24 = matrix[2, 4]
        m31 = matrix[3, 1]; m32 = matrix[3, 2]; m33 = matrix[3, 3]; m34 = matrix[3, 4]
        m41 = matrix[4, 1]; m42 = matrix[4, 2]; m43 = matrix[4, 3]; m44 = matrix[4, 4]

        c11 = conj(m11); c12 = conj(m12); c13 = conj(m13); c14 = conj(m14)
        c21 = conj(m21); c22 = conj(m22); c23 = conj(m23); c24 = conj(m24)
        c31 = conj(m31); c32 = conj(m32); c33 = conj(m33); c34 = conj(m34)
        c41 = conj(m41); c42 = conj(m42); c43 = conj(m43); c44 = conj(m44)

        # Left multiply column-wise
        @inbounds for col in 1:dim
            for b2 in 0:high_step:(dim - 1),
                b1 in 0:low_step:(high_bit - 1),
                b0 in 0:(low_bit - 1)
                base = b2 + b1 + b0
                (control_bit == 0 || (base & control_bit) == control_bit) || continue
                i = base + 1
                j = base + second_bit + 1
                k = base + first_bit + 1
                l = base + op_bits + 1
                a, b, c, d = rho[i, col], rho[j, col], rho[k, col], rho[l, col]
                rho[i, col] = m11*a + m12*b + m13*c + m14*d
                rho[j, col] = m21*a + m22*b + m23*c + m24*d
                rho[k, col] = m31*a + m32*b + m33*c + m34*d
                rho[l, col] = m41*a + m42*b + m43*c + m44*d
            end
        end
        # Right multiply row-wise
        @inbounds for b2 in 0:high_step:(dim - 1),
                      b1 in 0:low_step:(high_bit - 1),
                      b0 in 0:(low_bit - 1)
            base = b2 + b1 + b0
            (control_bit == 0 || (base & control_bit) == control_bit) || continue
            i = base + 1
            j = base + second_bit + 1
            k = base + first_bit + 1
            l = base + op_bits + 1
            for row in 1:dim
                a, b, c, d = rho[row, i], rho[row, j], rho[row, k], rho[row, l]
                rho[row, i] = c11*a + c12*b + c13*c + c14*d
                rho[row, j] = c21*a + c22*b + c23*c + c24*d
                rho[row, k] = c31*a + c32*b + c33*c + c34*d
                rho[row, l] = c41*a + c42*b + c43*c + c44*d
            end
        end
    end
    return rho
end

function _apply_local_dm_owned!(rho::Matrix, matrix::AbstractMatrix,
                                qubit::Int, target::Int, control::Int)
    T = promote_type(eltype(rho), eltype(matrix))
    buf = T === eltype(rho) ? rho : Matrix{T}(rho)
    return _apply_local_dm_dense!(buf, matrix, qubit, target, control)
end

function _apply_kraus_dm_owned!(rho::Matrix, kraus_ops::Vector, qubit::Int, target::Int=-1)
    T = promote_type(eltype(rho), mapreduce(eltype, promote_type, kraus_ops))
    acc = zeros(T, size(rho))
    buf = Matrix{T}(undef, size(rho))
    for K in kraus_ops
        copyto!(buf, rho)
        _apply_local_dm_dense!(buf, K, qubit, target, -2)
        acc .+= buf
    end
    return acc
end

function _apply_noise_dm_owned!(rho::Matrix, op::QuantumOps, noise::NoiseModel)
    (hasproperty(op, :noisy) && op.noisy) || return rho
    if op.q == 1 && op.control == -2
        return noise.q1 isa QuantumChannel ? _apply_kraus_dm_owned!(rho, noise.q1.kraus, op.qubit) : rho
    elseif op.q == 1
        return noise.q2 isa QuantumChannel ? _apply_kraus_dm_owned!(rho, noise.q2.kraus, op.control, op.qubit) : rho
    elseif op.q == 2
        return noise.q2 isa QuantumChannel ? _apply_kraus_dm_owned!(rho, noise.q2.kraus, op.qubit, op.target_qubit) : rho
    end
    return rho
end

function _apply_local_dm(rho::AbstractMatrix, matrix::AbstractMatrix,
                         qubit::Int, target::Int, control::Int)
    N = get_N(rho)
    if rho isa sa.SparseMatrixCSC && (N > 6 || sa.nnz(rho) * 4 < length(rho))
        U = target == -1 ? hilbert(N, matrix, qubit; control=control) :
                           hilbert(N, matrix, qubit, target; control=control)
        return U * rho * U'
    end
    T = promote_type(eltype(rho), eltype(matrix))
    dense = Matrix{T}(rho)
    _apply_local_dm_dense!(dense, matrix, qubit, target, control)
    return rho isa sa.SparseMatrixCSC ? sa.sparse(dense) : dense
end

# =============================================================================
# Kraus channels on density matrices
# =============================================================================

function __calc_prob(rho::AbstractMatrix, kraus_vec::Vector, qubits::Int...)
    N = get_N(rho)
    reduced = partial_trace(rho, fill(2, N), setdiff(1:N, qubits))
    if length(qubits) == 2 && qubits[1] > qubits[2]
        reduced = reduced[[1, 3, 2, 4], [1, 3, 2, 4]]
    end
    return [real(la.tr(kraus * reduced * kraus')) for kraus in kraus_vec]
end

function __QuantumChannel_new_apply(rho::AbstractMatrix, kraus_ops::Vector, qubit::Int)
    N = get_N(rho)
    if rho isa sa.SparseMatrixCSC && (N > 6 || sa.nnz(rho) * 4 < length(rho))
        acc = zero(rho)
        for K in kraus_ops
            ek = hilbert(N, K, qubit)
            acc += ek * rho * ek'
        end
        return acc
    end
    T = promote_type(eltype(rho), mapreduce(eltype, promote_type, kraus_ops))
    acc = zeros(T, size(rho))
    buf = Matrix{T}(undef, size(rho))
    for K in kraus_ops
        copyto!(buf, rho)
        _apply_local_dm_dense!(buf, K, qubit, -1, -2)
        acc .+= buf
    end
    return rho isa sa.SparseMatrixCSC ? sa.sparse(acc) : acc
end

function __QuantumChannel_new_apply(rho::AbstractMatrix, kraus_ops::Vector, qubit::Int, target_qubit::Int)
    N = get_N(rho)
    if rho isa sa.SparseMatrixCSC && (N > 6 || sa.nnz(rho) * 4 < length(rho))
        acc = zero(rho)
        for K in kraus_ops
            ek = hilbert(N, K, qubit, target_qubit)
            acc += ek * rho * ek'
        end
        return acc
    end
    T = promote_type(eltype(rho), mapreduce(eltype, promote_type, kraus_ops))
    acc = zeros(T, size(rho))
    buf = Matrix{T}(undef, size(rho))
    for K in kraus_ops
        copyto!(buf, rho)
        _apply_local_dm_dense!(buf, K, qubit, target_qubit, -2)
        acc .+= buf
    end
    return rho isa sa.SparseMatrixCSC ? sa.sparse(acc) : acc
end

function __QuantumChannel_new_apply3(rho::AbstractMatrix, kraus_ops::Vector, first_qubit::Int)
    N = get_N(rho)
    return sum(let ek = hilbert3(N, K, first_qubit); ek * rho * ek' end for K in kraus_ops)
end

# =============================================================================
# Density-matrix `apply`, measurements, conditional branches, and observables
# =============================================================================

"""
    apply(rho::AbstractMatrix, op::QuantumOps; noise=false, track_measurements=false, kwargs...)

Evolve a density matrix. By default, measurements and conditional operations
sum their unnormalized branches, and `MR` averages over X, Y and Z bases.
Pass `track_measurements=true` to sample a measurement outcome and return
`(conditional_rho, bits)`. Noise channels always apply the complete Kraus sum.
The input matrix is not modified.
"""
function apply(rho::AbstractMatrix, op::QuantumOps;
               noise::Union{NoiseModel,Bool}=false, track_measurements::Bool=false, kwargs...)
    _unsupported_keyword_check(kwargs, (:pars,))
    bits = Int[]
    if op isa OpF
        if op.data isa Vector{<:QuantumOps}
            if track_measurements
                rho, bits = apply(rho, op.data; noise=noise, track_measurements=true, kwargs...)
            else
                rho = apply(rho, op.data; noise=noise, kwargs...)
            end
        else
            rho = op.apply(rho)
        end
    elseif op isa OpQC
        rho = op.apply(rho)
    elseif op.type == "🔬"
        if op isa ifOp
            rho, record = op.born_apply(rho, noise; track_measurements=track_measurements, kwargs...)
            track_measurements && append!(bits, record)
        else
            rho, bit = _measure_density(rho, op.name, op.qubit; selective=track_measurements)
            track_measurements && push!(bits, bit)
        end
    else
        mat = op.type == "f" ? op.mat(kwargs[:pars]...) : op.mat
        rho = _apply_local_dm(rho, mat, op.qubit, op.target_qubit, op.control)
    end
    noise isa NoiseModel && (rho = apply_noise(rho, op, noise))
    return track_measurements ? (rho, bits) : rho
end

function apply(rho::AbstractMatrix, vector_of_ops::Union{_OpList,AbstractVector{Any}};
               noise::Union{NoiseModel,Bool}=false, track_measurements::Bool=false, kwargs...)
    _unsupported_keyword_check(kwargs, (:pars,))
    mid_measurements = Int[]
    N = get_N(rho)
    was_sparse = rho isa sa.SparseMatrixCSC

    # For large sparse density matrices (N > 8), evolve step by step in sparse form.
    if was_sparse && N > 8
        out = copy(rho)
        for item in vector_of_ops
            op = _as_op(item)
            if track_measurements
                out, new_vals = apply(out, op; noise=noise, track_measurements=true, kwargs...)
                append!(mid_measurements, new_vals)
            else
                out = apply(out, op; noise=noise, kwargs...)
            end
        end
        return track_measurements ? (out, mid_measurements) : out
    end

    # Fast in-place dense buffer for N <= 8 (or already-dense matrices): avoids per-gate copies.
    T = promote_type(Float64, eltype(rho))
    buf = Matrix{T}(rho)
    for item in vector_of_ops
        op = _as_op(item)
        if op isa Op && op.type != "🔬"
            mat = op.type == "f" ? op.mat(kwargs[:pars]...) : op.mat
            buf = _apply_local_dm_owned!(buf, mat, op.qubit, op.target_qubit, op.control)
            noise isa NoiseModel && (buf = _apply_noise_dm_owned!(buf, op, noise))
        elseif op isa OpQC && (op.q == 1 || op.q == 2)
            buf = _apply_kraus_dm_owned!(buf, op.kraus, op.qubit, op.q == 2 ? op.target_qubit : -1)
            noise isa NoiseModel && (buf = _apply_noise_dm_owned!(buf, op, noise))
        else
            # Callbacks see the original storage type and may return shared data.
            callback = _has_state_callback(op)
            input = callback && was_sparse ? sa.sparse(buf) : buf
            if track_measurements
                next_rho, new_vals = apply(input, op; noise=noise, track_measurements=true, kwargs...)
                append!(mid_measurements, new_vals)
            else
                next_rho = apply(input, op; noise=noise, kwargs...)
            end
            get_N(next_rho) == N || throw(DimensionMismatch("operation changed the register size"))
            buf = !callback && next_rho isa Matrix ? next_rho : Matrix(next_rho)
        end
    end

    result = was_sparse ? sa.sparse(buf) : buf
    return track_measurements ? (result, mid_measurements) : result
end

# Project in the physical measurement basis. Leaving branches unnormalized
# keeps both Born probabilities available for deterministic ensemble evolution.
function _density_measurement_branches(rho::AbstractMatrix, name::String, qubit::Int)
    rotation = _measurement_mat(name)
    P0 = rotation === gate.I ? gate.P0 : rotation' * gate.P0 * rotation
    P1 = rotation === gate.I ? gate.P1 : rotation' * gate.P1 * rotation
    return (_apply_local_dm(rho, P0, qubit, -1, -2),
            _apply_local_dm(rho, P1, qubit, -1, -2))
end

function _measure_density(rho::AbstractMatrix, name::String, qubit::Int; selective::Bool=false)
    if selective
        branches = _density_measurement_branches(rho, _resolve_measurement_name(name), qubit)
        p0 = max(0.0, real(la.tr(branches[1])))
        p1 = max(0.0, real(la.tr(branches[2])))
        total = p0 + p1
        total > 0 || throw(ArgumentError("cannot sample a density matrix with zero trace"))
        bit = rand() < p0 / total ? 0 : 1
        chosen_p = bit == 0 ? p0 : p1
        return branches[bit + 1] / chosen_p, bit
    end

    bases = uppercase(name) in ("MR", "M(R)") ? ("MX", "MY", "MZ") : (name,)
    result = zero(rho)
    inv_len = inv(length(bases))
    for basis in bases
        b0, b1 = _density_measurement_branches(rho, basis, qubit)
        result += (b0 + b1) * inv_len
    end
    return result, nothing
end

function __ifOp_apply(rho::AbstractMatrix, name::String, qubit::Int,
                      if0::Vector{Op}, if1::Vector{Op}, noise=false;
                      selective::Bool=false, track_measurements::Bool=false, kwargs...)
    if selective || track_measurements
        measured, bit = _measure_density(rho, name, qubit; selective=true)
        return _apply_conditional_branch(measured, bit, if0, if1, noise; track_measurements, kwargs...)
    end

    bases = uppercase(name) in ("MR", "M(R)") ? ("MX", "MY", "MZ") : (name,)
    result = zero(rho)
    inv_len = inv(length(bases))
    for basis in bases
        for (branch, ops) in zip(_density_measurement_branches(rho, basis, qubit), (if0, if1))
            result += apply(branch, ops; noise=noise, kwargs...) * inv_len
        end
    end
    return result, nothing
end

_born_measure(rho::AbstractMatrix, op::QuantumOps) = first(_measure_density(rho, op.name, op.qubit))

"""
    born_measure_Z(N, rho::AbstractMatrix, qubit)

Return the unconditioned Z-measurement channel, retaining both outcomes in a
density matrix. This overload returns only the matrix, with no sampled bit.
To sample an outcome and return a conditional matrix with its record, use
`apply(rho, Op("MZ", qubit); track_measurements=true)`.
"""
function born_measure_Z(N::Int, rho::AbstractMatrix, qubit::Int)
    N == get_N(rho) || throw(DimensionMismatch("N must match the density matrix size"))
    return first(_measure_density(rho, "MZ", qubit))
end

"""
    to_rho(state::AbstractVector)

Form the pure-state density matrix `state * state'`. To simulate the complete
noisy ensemble, apply operations to this density matrix:
`apply(to_rho(initial), ops; noise=noise)`.
"""
to_rho(state::AbstractVector) = state * state'

# Density-matrix expectations & correlations
function expect(rho::AbstractMatrix, op::QuantumOps)
    N = get_N(rho)
    if op isa Op && op.mat isa AbstractMatrix && op.control == -2 && op.type != "🔬"
        _validate_local_gate_args(size(rho, 1), op.mat, op.qubit, op.target_qubit, op.control)
        if op.q == 1
            reduced = partial_trace(rho, fill(2, N), setdiff(1:N, (op.qubit,)))
            return real(la.tr(reduced * op.mat))
        elseif op.q == 2
            reduced = partial_trace(rho, fill(2, N), setdiff(1:N, (op.qubit, op.target_qubit)))
            op.qubit > op.target_qubit && (reduced = reduced[[1, 3, 2, 4], [1, 3, 2, 4]])
            return real(la.tr(reduced * op.mat))
        end
    end
    return real(la.tr(rho * op.expand(N)))
end

function expect(rho::AbstractMatrix, op_str::String)
    N = get_N(rho)
    if uppercase(strip(op_str)) == "Z"
        out = zeros(promote_type(Float64, real(eltype(rho))), N)
        dim = size(rho, 1)
        @inbounds for idx in 1:dim
            p = real(rho[idx, idx])
            iszero(p) && continue
            b = idx - 1
            for q in 1:N
                out[q] += iszero((b >> (N - q)) & 1) ? p : -p
            end
        end
        return out
    end
    mat = gates(op_str)
    size(mat) == (2, 2) || throw(DimensionMismatch("expected a single-qubit operator"))
    dims = fill(2, N)
    return [real(la.tr(partial_trace(rho, dims, setdiff(1:N, (q,))) * mat)) for q in 1:N]
end

expect(rho::AbstractMatrix, name::String, qubit::Int) = expect(rho, Op(name, qubit))
expect(rho::AbstractMatrix, matrix::AbstractMatrix) = real(la.tr(rho * matrix))

function correlation(rho::AbstractMatrix, list_of_operators::String, qubits_applied::Vector)
    matrix = expand_multi_op(list_of_operators, Int.(qubits_applied), get_N(rho))
    return real(la.tr(rho * matrix))
end

function sample_exact(rho::AbstractMatrix)
    probabilities = real.(la.diag(rho))
    if probabilities isa sa.SparseVector
        indices, vals = sa.findnz(probabilities)
        return indices .- 1, Vector{Float64}(vals)
    end
    indices = findall(!iszero, probabilities)
    return indices .- 1, Vector{Float64}(probabilities[indices])
end

function sample(rho::AbstractMatrix, shots)
    outcomes, probabilities = sample_exact(rho)
    return sb.sample(outcomes, sb.Weights(probabilities), shots)
end
