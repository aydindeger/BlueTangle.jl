# Operator decompositions: Pauli basis, ZYZ Euler angles, and Kronecker factors.

"""
    pauli_decomposition_tensor(n::Int; qubit::Int=0, distance::Int=2)

Generate all `4^n` tensor products of single-qubit Pauli matrices `(I, X, Y, Z)`
in `Iterators.product(ntuple(_ -> 1:4, n)...)` order. When `qubit > 0`, embed
the factors with `qubit - 1` leading identities and `distance - 1` identities
between the first and remaining factors.
"""
function pauli_decomposition_tensor(n::Int; qubit::Int=0, distance::Int=2)
    distance > 1 || throw(ArgumentError("distance must be greater than 1"))
    paulis = (
        sa.sparse(ComplexF64.(gate.I)),
        sa.sparse(ComplexF64.(gate.X)),
        sa.sparse(ComplexF64.(gate.Y)),
        sa.sparse(ComplexF64.(gate.Z)),
    )
    I2 = paulis[1]
    indices = Iterators.product(ntuple(_ -> 1:4, n)...)
    tensor_products = Vector{sa.SparseMatrixCSC{ComplexF64,Int}}(undef, 4^n)

    if qubit == 0
        for (k, index) in enumerate(indices)
            acc = paulis[index[1]]
            for j in 2:n
                acc = kron(acc, paulis[index[j]])
            end
            tensor_products[k] = acc
        end
    else
        prefix = qubit > 1 ? sa.sparse(ComplexF64, la.I, 1 << (qubit - 1), 1 << (qubit - 1)) : nothing
        gap = sa.sparse(ComplexF64, la.I, 1 << (distance - 1), 1 << (distance - 1))
        for (k, index) in enumerate(indices)
            acc = paulis[index[1]]
            if prefix !== nothing
                acc = kron(prefix, acc)
            end
            acc = kron(acc, gap)
            for j in 2:n
                acc = kron(acc, paulis[index[j]])
            end
            tensor_products[k] = acc
        end
    end
    return tensor_products
end

"""
    pauli_decomposition_names(n::Int) -> Vector{String}

Generate comma-separated Pauli labels for all `4^n` `n`-qubit Pauli tensor
products, ordered to match `pauli_decomposition_tensor(n)`.
"""
function pauli_decomposition_names(n::Int)
    pauli_names = ("I", "X", "Y", "Z")
    indices = Iterators.product(ntuple(_ -> 1:4, n)...)
    names = Vector{String}(undef, 4^n)
    for (k, index) in enumerate(indices)
        names[k] = join((pauli_names[i] for i in index), ",")
    end
    return names
end

# Fast O(n * 4^n) Pauli transform without constructing any 2^n × 2^n Pauli matrices.
# Matches Iterators.product(ntuple(_ -> 1:4, n)...) order where qubit 1 varies fastest.
function _pauli_coefficients_fast(A::AbstractMatrix, n::Int)
    dim = 1 << n
    M = Matrix{ComplexF64}(A)
    # Reorder entries into a 4^n buffer where bit-pair for qubit q (q = 1..n, qubit 1 = MSB)
    # holds 2 * row_q + col_q ∈ {0, 1, 2, 3} -> (00, 01, 10, 11) = (a, b, c, d),
    # with qubit 1 in the least-significant base-4 digit so it matches Iterators.product!
    buf = Vector{ComplexF64}(undef, 1 << (2n))
    @inbounds for col in 0:(dim - 1), row in 0:(dim - 1)
        idx = 0
        # Build base-4 index with qubit 1 as least-significant digit:
        # digit for qubit q is at weight 4^(q-1).
        for q in n:-1:1
            shift = n - q
            rbit = (row >> shift) & 1
            cbit = (col >> shift) & 1
            idx = (idx << 2) | (rbit << 1) | cbit
        end
        buf[idx + 1] = M[row + 1, col + 1]
    end

    # Apply the 1-qubit Pauli transform along each base-4 axis in place:
    # For local 2x2 block [a b; c d] stored at offsets (0, 1, 2, 3):
    #   I = (a + d) / 2
    #   X = (b + c) / 2
    #   Y = im * (b - c) / 2
    #   Z = (a - d) / 2
    total = length(buf)
    @inbounds for q in 0:(n - 1)
        stride = 1 << (2q)
        step = stride << 2
        for base in 0:step:(total - 1), off in 1:stride
            i0 = base + off
            i1 = i0 + stride
            i2 = i1 + stride
            i3 = i2 + stride
            a, b, c, d = buf[i0], buf[i1], buf[i2], buf[i3]
            buf[i0] = 0.5 * (a + d)
            buf[i1] = 0.5 * (b + c)
            buf[i2] = 0.5im * (b - c)
            buf[i3] = 0.5 * (a - d)
        end
    end
    return buf
end

"""
    pauli_decomposition(A::AbstractMatrix) -> (sparse_coeffs, nonzero_coeffs, pauli_names)

Decompose a `2^n × 2^n` matrix `A` in the `n`-qubit Pauli basis `(I, X, Y, Z)^{⊗n}`.
Return the full sparse coefficient vector, its nonzero coefficients, and the
corresponding comma-separated Pauli labels.
"""
function pauli_decomposition(A::AbstractMatrix)
    m, k = size(A)
    (m == k && ispow2(m)) || throw(DimensionMismatch("matrix must be square with power-of-two dimension"))
    n = trailing_zeros(m)
    coefficients = _pauli_coefficients_fast(A, n)
    s_coef = sa.sparse(coefficients)
    nz_elements, nz_coefs = sa.findnz(s_coef)
    paulis = pauli_decomposition_names(n)[nz_elements]
    return s_coef, nz_coefs, paulis
end

"""
    pauli_reconstruction(coefficients, paulis::Vector)

Reconstruct an operator from matching coefficients and Pauli matrices or names.
Use the full coefficient vector with `pauli_decomposition_tensor(n)`, or the
nonzero coefficients and names returned by `pauli_decomposition`.
"""
function pauli_reconstruction(coefficients::AbstractVector, paulis::Vector)
    length(coefficients) == length(paulis) ||
        throw(DimensionMismatch("each coefficient needs a Pauli operator"))
    isempty(paulis) && throw(ArgumentError("provide a Pauli basis to determine the matrix dimension"))
    operators = map(P -> P isa AbstractMatrix ? P : get_operator(P), paulis)
    return sum(coefficients[i] * operators[i] for i in eachindex(coefficients))
end

# Nonlocal reconstruction used for separated two-qubit Pauli embeddings.
function pauli_reconstruction(coefficients::AbstractVector, qubit::Int; distance::Int=2)
    n = Int(log(4, length(coefficients)))
    pauli_nonlocal_tensors = pauli_decomposition_tensor(n; qubit=qubit, distance=distance)
    return sum(coefficients[i] * pauli_nonlocal_tensors[i] for i in eachindex(coefficients))
end

# =============================================================================
# ZYZ & Kronecker decompositions
# =============================================================================

"""
    zyz_decomposition(U::AbstractMatrix) -> (α, β, γ, δ)

Decompose a 2×2 unitary matrix as `U ≈ exp(im * α) * _RZ(β) * _RY(γ) * _RZ(δ)`.
"""
function zyz_decomposition(U::AbstractMatrix)
    size(U) == (2, 2) || throw(DimensionMismatch("zyz_decomposition requires a 2×2 matrix"))
    isunitary(U) || throw(ArgumentError("U is not unitary"))

    a, b = U[1, 1], U[1, 2]
    c, d = U[2, 1], U[2, 2]

    γ = a != 0 ? 2 * atan(abs(b) / abs(a)) : Float64(π)

    if γ == 0
        β = 0.0
        δ = angle(d) - angle(a)
    elseif γ == π
        β = 0.0
        δ = angle(c) - angle(-b)
    else
        β = angle(c) - angle(a)
        δ = angle(-b) - angle(a)
    end

    α = a != 0 ? angle(a) + (β + δ) / 2 : angle(c) + (-β + δ) / 2
    return (α, β, γ, δ)
end

"""
    kronecker_decomposition(C::AbstractMatrix) -> (A, B)

Find the nearest rank-1 Kronecker factorization `C ≈ kron(A, B)` of a 4×4 matrix
into two 2×2 matrices via SVD of the reshuffled matrix.
"""
function kronecker_decomposition(C::AbstractMatrix)
    size(C) == (4, 4) || throw(DimensionMismatch("kronecker_decomposition requires a 4×4 matrix"))
    reshuffled = reshape(permutedims(reshape(C, 2, 2, 2, 2), (1, 3, 2, 4)), 4, 4)
    U, S, V = la.svd(reshuffled)
    s = sqrt(S[1])
    A = s * reshape(V[:, 1]', 2, 2)
    B = s * reshape(U[:, 1], 2, 2)
    return A, B
end
