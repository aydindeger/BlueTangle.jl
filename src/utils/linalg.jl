# Linear algebra, partial trace, GF(2) row reduction, and statistical fitting utilities.

"""
    ⊗(x::AbstractMatrix, y::AbstractMatrix)

Kronecker product `kron(x, y)`.
"""
⊗(x::AbstractMatrix, y::AbstractMatrix) = kron(x, y)

"""
    isunitary(mat::AbstractMatrix; atol=1e-12) -> Bool

Return `true` if `mat` is square and satisfies `mat' * mat ≈ I`.
"""
function isunitary(mat::AbstractMatrix; atol::Real=1e-12)
    m, n = size(mat)
    m == n || return false
    return isapprox(mat' * mat, la.I; atol=atol)
end

"""
    same_up_to_global_phase(psi::AbstractVector, phi::AbstractVector) -> (Bool, Float64)

Check whether `psi ≈ exp(im * θ) * phi` and return `(is_same, θ)`.
"""
function same_up_to_global_phase(psi::AbstractVector, phi::AbstractVector)
    inner_product = la.dot(phi, psi)
    global_phase = la.angle(inner_product)
    is_same = isapprox(psi, cis(global_phase) * phi)
    return is_same, global_phase
end

# =============================================================================
# Partial trace
# =============================================================================

# Basis offsets for selected subsystems, with subsystem 1 the most significant.
function _partial_trace_offsets(dims::AbstractVector{<:Integer}, subsystems::AbstractVector{<:Integer})
    n_sub = length(subsystems)
    sub_dims = Int[dims[s] for s in subsystems]
    total_dims = length(dims)
    strides = Vector{Int}(undef, n_sub)
    for k in 1:n_sub
        s = 1
        for d in (subsystems[k] + 1):total_dims
            s *= dims[d]
        end
        strides[k] = s
    end
    offsets = zeros(Int, prod(sub_dims; init=1))
    @inbounds for i in eachindex(offsets)
        value = i - 1
        acc = 0
        for k in n_sub:-1:1
            value, digit = divrem(value, sub_dims[k])
            acc += digit * strides[k]
        end
        offsets[i] = acc
    end
    return offsets
end

# Fast 1-qubit reduced density matrix for a dense statevector.
function _partial_trace_1q_dense(state::AbstractVector, N::Int, q::Int)
    stride = 1 << (N - q)
    dim = length(state)
    T = promote_type(ComplexF64, eltype(state))
    r00 = r01 = r11 = zero(T)
    @inbounds for block in 0:2stride:(dim - 1), offset in 1:stride
        a = state[block + offset]
        b = state[block + offset + stride]
        r00 += a * conj(a)
        r01 += a * conj(b)
        r11 += b * conj(b)
    end
    return T[r00 r01; conj(r01) r11]
end

# O(nnz) partial trace for a sparse statevector (avoids 2^N scans on large sparse states).
function _partial_trace_sparse_vec(state::sa.SparseVector, N::Int, keep::Vector{Int})
    k = length(keep)
    reduced_dim = 1 << k
    T = promote_type(ComplexF64, eltype(state))
    ρ = zeros(T, reduced_dim, reduced_dim)
    nzind, nzval = sa.findnz(state)
    isempty(nzind) && return ρ

    keep_shifts = [N - q for q in keep]
    trace_out = setdiff(1:N, keep)
    trace_shifts = [N - q for q in trace_out]

    # Group stored entries by their traced-out bit configuration.
    groups = Dict{Int,Vector{Tuple{Int,T}}}()
    @inbounds for idx in eachindex(nzind, nzval)
        basis = nzind[idx] - 1
        val = T(nzval[idx])
        keep_idx = 0
        for s in keep_shifts
            keep_idx = (keep_idx << 1) | ((basis >> s) & 1)
        end
        trace_idx = 0
        for s in trace_shifts
            trace_idx = (trace_idx << 1) | ((basis >> s) & 1)
        end
        bucket = get!(Vector{Tuple{Int,T}}, groups, trace_idx)
        push!(bucket, (keep_idx + 1, val))
    end

    @inbounds for bucket in values(groups)
        for (i, vi) in bucket, (j, vj) in bucket
            ρ[i, j] += vi * conj(vj)
        end
    end
    return ρ
end

"""
    partial_trace(state::AbstractVector, keep_qubits::AbstractVector)

Return the reduced density matrix of the selected qubits, in ascending qubit
order, with qubit 1 the most significant tensor factor. The indices must be
distinct integers in `1:get_N(state)`; nonlocal qubits are supported. An empty
selection returns a 1×1 matrix containing the squared norm of the state.
Contract the amplitudes directly, without constructing the full density matrix.
"""
function partial_trace(state::AbstractVector, keep_qubits::AbstractVector)
    ispow2(length(state)) ||
        throw(DimensionMismatch("state length must be a positive power of two"))
    N = trailing_zeros(length(state))
    all(q -> q isa Integer && 1 <= q <= N, keep_qubits) && allunique(keep_qubits) ||
        throw(ArgumentError("keep_qubits must contain distinct valid qubit indices"))

    T = promote_type(ComplexF64, eltype(state))
    if isempty(keep_qubits)
        return fill(T(sum(abs2, state)), 1, 1)
    end

    keep = sort!(Int[q for q in keep_qubits])
    if state isa sa.SparseVector && (N > 12 || sa.nnz(state) * 4 < length(state))
        return _partial_trace_sparse_vec(state, N, keep)
    end

    dense = state isa sa.SparseVector ? Vector(state) : state
    if length(keep) == 1
        return _partial_trace_1q_dense(dense, N, keep[1])
    end

    dims = fill(2, N)
    trace_out = setdiff(1:N, keep)
    keep_offsets = _partial_trace_offsets(dims, keep)
    trace_offsets = _partial_trace_offsets(dims, trace_out)
    reduced_dim = length(keep_offsets)
    trace_dim = length(trace_offsets)

    if reduced_dim >= 4 && trace_dim >= 4
        # Form reduced_dim × trace_dim matrix and contract via BLAS.
        M = Matrix{T}(undef, reduced_dim, trace_dim)
        @inbounds for t in 1:trace_dim
            toff = trace_offsets[t] + 1
            for i in 1:reduced_dim
                M[i, t] = dense[keep_offsets[i] + toff]
            end
        end
        return M * M'
    end

    ρ_reduced = zeros(T, reduced_dim, reduced_dim)
    @inbounds for j in 1:reduced_dim, i in 1:j
        ki = keep_offsets[i] + 1
        kj = keep_offsets[j] + 1
        value = zero(T)
        for offset in trace_offsets
            value += dense[ki + offset] * conj(dense[kj + offset])
        end
        ρ_reduced[i, j] = value
        i != j && (ρ_reduced[j, i] = conj(value))
    end
    return ρ_reduced
end

"""
    partial_trace(state::AbstractVector, keep_index::Int)

Return the reduced density matrix of one qubit.
"""
partial_trace(state::AbstractVector, keep_index::Int) = partial_trace(state, [keep_index])

"""
    partial_trace(state::AbstractVector, keep_index1::Int, keep_index2::Int)

Return the reduced density matrix of two distinct adjacent qubits, in ascending
qubit order. Use `partial_trace(state, [q1, q2])` for nonadjacent qubits.
"""
function partial_trace(state::AbstractVector, keep_index1::Int, keep_index2::Int)
    abs(keep_index1 - keep_index2) == 1 ||
        throw(ArgumentError("the two qubit indices must be distinct and adjacent"))
    return partial_trace(state, [keep_index1, keep_index2])
end

"""
    partial_trace(ρ::AbstractMatrix, dims::Vector, trace_out::Vector)

Trace out the specified subsystems of a density matrix whose subsystem
sizes are `dims`, with subsystem 1 the most significant tensor factor. The
remaining subsystems retain their original order. Unlike the state-vector API,
the indices specify subsystems to discard, not keep.
"""
function partial_trace(ρ::AbstractMatrix, dims::Vector, trace_out::Vector)
    all(d -> d isa Integer && d > 0, dims) ||
        throw(ArgumentError("subsystem dimensions must be positive integers"))
    all(q -> q isa Integer && 1 <= q <= length(dims), trace_out) && allunique(trace_out) ||
        throw(ArgumentError("trace_out must contain distinct valid subsystem indices"))
    idims = Int[d for d in dims]
    total_dim = prod(idims)
    size(ρ) == (total_dim, total_dim) ||
        throw(DimensionMismatch("density matrix size must match the product of dims"))

    keep = setdiff(1:length(idims), trace_out)
    trace_sorted = sort!(Int[q for q in trace_out])
    keep_offsets = _partial_trace_offsets(idims, keep)
    trace_offsets = _partial_trace_offsets(idims, trace_sorted)
    reduced_dim = length(keep_offsets)
    T = promote_type(ComplexF64, eltype(ρ))
    ρ_reduced = zeros(T, reduced_dim, reduced_dim)

    if ρ isa sa.SparseMatrixCSC
        # Map every basis index to its (keep, trace) coordinates once, then scan
        # only stored nonzeros in O(nnz(ρ)) time.
        keep_of = Vector{Int}(undef, total_dim)
        trace_of = Vector{Int}(undef, total_dim)
        @inbounds for (ti, toff) in enumerate(trace_offsets), (ki, koff) in enumerate(keep_offsets)
            idx = koff + toff + 1
            keep_of[idx] = ki
            trace_of[idx] = ti
        end
        rows = sa.rowvals(ρ)
        vals = sa.nonzeros(ρ)
        @inbounds for col in 1:total_dim
            tc = trace_of[col]
            kc = keep_of[col]
            for ptr in sa.nzrange(ρ, col)
                row = rows[ptr]
                if trace_of[row] == tc
                    ρ_reduced[keep_of[row], kc] += vals[ptr]
                end
            end
        end
        return ρ_reduced
    end

    @inbounds for j in 1:reduced_dim, i in 1:reduced_dim
        ki = keep_offsets[i] + 1
        kj = keep_offsets[j] + 1
        value = zero(T)
        for offset in trace_offsets
            value += ρ[ki + offset, kj + offset]
        end
        ρ_reduced[i, j] = value
    end
    return ρ_reduced
end

"""
    bipartition_trace(rho::AbstractMatrix) -> Matrix

Trace out the first half of an even number of qubits, retaining the second half.
"""
function bipartition_trace(rho::AbstractMatrix)
    N = get_N(rho)
    iseven(N) || throw(ArgumentError("bipartition_trace requires an even number of qubits"))
    d = 1 << (N ÷ 2)
    return partial_trace(rho, [d, d], [1])
end

"""
    partial_trace_second_subsystem(ρ, dimA, dimB)

Trace out B from a density matrix on A ⊗ B, retaining A.
"""
partial_trace_second_subsystem(ρ, dimA, dimB) = partial_trace(ρ, [dimA, dimB], [2])

"""
    stinespring_dilation(kraus_ops::Vector{<:AbstractMatrix}) -> Matrix

Construct a unitary Stinespring dilation matrix from a valid Kraus representation.
"""
function stinespring_dilation(kraus_ops::Vector{<:AbstractMatrix})
    isempty(kraus_ops) && throw(ArgumentError("kraus_ops must be nonempty"))
    n = size(kraus_ops[1], 1)
    d = n * length(kraus_ops)
    Q = vcat(kraus_ops...)
    U = d > n ? hcat(Q, la.nullspace(Q')) : Q
    isunitary(U) || throw(ArgumentError("Kraus operators do not yield a unitary Stinespring dilation"))
    return U
end

# =============================================================================
# GF(2) reduced row echelon form
# =============================================================================

"""
    reduced_row_echelon(generator::AbstractMatrix{Int})

Compute the GF(2) reduced row echelon form with pivot columns permuted first.
Does not mutate `generator`. Return `(rref_matrix, rank, transform_rows, transform_cols)`.
"""
function reduced_row_echelon(generator::AbstractMatrix{Int})
    num_rows, num_cols = size(generator)
    G = Matrix{Int}(undef, num_rows, num_cols)
    @inbounds for idx in eachindex(G, generator)
        G[idx] = generator[idx] & 1
    end
    transform_rows = Matrix{Int}(la.I, num_rows, num_rows)
    pivot_cols = Int[]
    i = 1
    j = 1

    @inbounds while i <= num_rows && j <= num_cols
        pivot_row = 0
        for r in i:num_rows
            if G[r, j] != 0
                pivot_row = r
                break
            end
        end
        if pivot_row != 0
            if pivot_row != i
                for c in 1:num_cols
                    G[i, c], G[pivot_row, c] = G[pivot_row, c], G[i, c]
                end
                for c in 1:num_rows
                    transform_rows[i, c], transform_rows[pivot_row, c] =
                        transform_rows[pivot_row, c], transform_rows[i, c]
                end
            end
            push!(pivot_cols, j)
            for k in 1:num_rows
                if k != i && G[k, j] == 1
                    for c in j:num_cols
                        G[k, c] ⊻= G[i, c]
                    end
                    for c in 1:num_rows
                        transform_rows[k, c] ⊻= transform_rows[i, c]
                    end
                end
            end
            i += 1
        end
        j += 1
    end

    rank = length(pivot_cols)
    is_pivot = falses(num_cols)
    for col in pivot_cols
        is_pivot[col] = true
    end
    permuted_indices = Vector{Int}(undef, num_cols)
    pos = 1
    for col in pivot_cols
        permuted_indices[pos] = col
        pos += 1
    end
    for col in 1:num_cols
        if !is_pivot[col]
            permuted_indices[pos] = col
            pos += 1
        end
    end

    G_perm = G[:, permuted_indices]
    transform_cols = zeros(Int, num_cols, num_cols)
    @inbounds for (new_c, old_c) in enumerate(permuted_indices)
        transform_cols[old_c, new_c] = 1
    end
    return G_perm, rank, transform_rows, transform_cols
end

"""
    rank_of_rref(A::AbstractMatrix{Int}) -> Int

Count the rows of a symplectic binary matrix `A` (width `2n`) whose X block is nonzero.
"""
function rank_of_rref(A::AbstractMatrix{Int})
    len_cols = size(A, 2) ÷ 2
    non_zero_rows = 0
    @inbounds for i in 1:size(A, 1)
        for j in 1:len_cols
            if A[i, j] == 1
                non_zero_rows += 1
                break
            end
        end
    end
    return non_zero_rows
end

# =============================================================================
# Moments, cumulants, and regression / extrapolation fits
# =============================================================================

"""
    cumulants_from_moments(moments::AbstractVector) -> Vector
    cumulants_from_moments(moments::AbstractVector, n::Int)

Convert raw moments `μ₁, μ₂, …` to cumulants `κ₁, κ₂, …` via the recursion
`κₙ = μₙ - ∑_{m=1}^{n-1} binomial(n-1, m-1) κₘ μ_{n-m}` in `O(n²)` time.
"""
function cumulants_from_moments(moments::AbstractVector, n::Int)
    1 <= n <= length(moments) || throw(BoundsError(moments, n))
    T = typeof(float(moments[1]))
    κ = Vector{T}(undef, n)
    @inbounds for k in 1:n
        acc = T(moments[k])
        for m in 1:(k - 1)
            acc -= binomial(k - 1, m - 1) * κ[m] * moments[k - m]
        end
        κ[k] = acc
    end
    return κ[n]
end

function cumulants_from_moments(moments::AbstractVector)
    n = length(moments)
    n == 0 && return Float64[]
    T = typeof(float(moments[1]))
    κ = Vector{T}(undef, n)
    @inbounds for k in 1:n
        acc = T(moments[k])
        for m in 1:(k - 1)
            acc -= binomial(k - 1, m - 1) * κ[m] * moments[k - m]
        end
        κ[k] = acc
    end
    return κ
end

_linear_model(x, a, b) = a .+ b .* x

"""
    linear_fit(xdata::Vector, ydata::Vector)

Fit `y = a + b*x` by ordinary least squares and return `(a, b, se_a, se_b)`:
the intercept, slope, and their standard errors. The input vectors must have
equal lengths and contain at least two points with distinct x values.

Standard errors use the residual variance with `n-2` degrees of freedom,
assuming independent errors with equal variance. With exactly two points the
line is determined, but both standard errors are `NaN`.
"""
function linear_fit(xdata::Vector, ydata::Vector)
    n = length(xdata)
    n == length(ydata) || throw(DimensionMismatch("xdata and ydata must have the same length"))
    n >= 2 || throw(ArgumentError("a line requires at least two points"))

    # Center before summing products to avoid subtracting nearly equal large
    # numbers when the x coordinates have a large common offset.
    x_mean = sum(xdata) / n
    y_mean = sum(ydata) / n
    sst_x = sum((x - x_mean)^2 for x in xdata)
    sst_x > 0 || throw(ArgumentError("xdata must contain at least two distinct values"))
    b = sum((x - x_mean) * (y - y_mean) for (x, y) in zip(xdata, ydata)) / sst_x
    a = y_mean - b * x_mean
    rss = sum((y - (a + b * x))^2 for (x, y) in zip(xdata, ydata))
    residual_variance = n == 2 ? NaN : rss / (n - 2)
    se_b = sqrt(residual_variance / sst_x)
    se_a = sqrt(residual_variance * (1 / n + x_mean^2 / sst_x))
    return a, b, se_a, se_b
end

"""
    quadratic_fit(xdata::Vector{Float64}, ydata::Vector{Float64})

Fit `y = a*x^2 + b*x + c` by least squares. The input vectors must have equal
lengths. Return the coefficients in a 3×1 matrix, ordered as `a`, `b`, `c`.
"""
function quadratic_fit(xdata::Vector{Float64}, ydata::Vector{Float64})
    n = length(xdata)
    n == length(ydata) || throw(DimensionMismatch("xdata and ydata must have the same length"))
    X = ones(Float64, n, 3)
    @inbounds for i in 1:n
        X[i, 1] = xdata[i]^2
        X[i, 2] = xdata[i]
    end
    Y = reshape(ydata, n, 1)
    # QR least squares avoids squaring the condition number via X'X.
    return X \ Y
end

"""
    error_mitigate_data(xdata::Vector, ydata::Vector)

Fit a line and extrapolate to `x=0`. For noise extrapolation, `xdata` contains
noise strengths and `ydata` the corresponding observable estimates; the result
depends on the validity of the linear model over that range.

Return `(est, se, fit_plot)`, where `est` is the intercept rounded to five
significant digits and `se` is its standard error from `linear_fit`.
`fit_plot` contains x values from zero to `xdata[end]` and the fitted y values,
with spacing `(xdata[2]-xdata[1])/4`.
"""
function error_mitigate_data(xdata::Vector, ydata::Vector)
    a, b, se_a, _ = linear_fit(xdata, ydata)
    est = round(a, sigdigits=5)
    dx = (xdata[2] - xdata[1]) / 4
    xs = 0:dx:xdata[end]
    fit_plot = (xs, [_linear_model(x, a, b) for x in xs])
    return est, se_a, fit_plot
end
