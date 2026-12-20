# Bit manipulation, basis conversions, and small package-wide utilities.

# Only explicit Hilbert-space arrays need 2^N to fit in an Int.
function _statevector_dim(N::Int)
    0 <= N < 8sizeof(Int) - 1 ||
        throw(ArgumentError("2^$N cannot be represented as a positive Int dimension"))
    return 1 << N
end

"""
    int2bin(number::Integer, N::Int) -> Vector{Int}

Convert a nonnegative integer to its `N`-bit big-endian binary representation
(qubit 1 is the most significant bit).
"""
function int2bin(number::Integer, N::Int)
    N >= 0 || throw(ArgumentError("N must be nonnegative"))
    bits = Vector{Int}(undef, N)
    @inbounds for i in 1:N
        bits[N - i + 1] = Int((number >> (i - 1)) & 1)
    end
    return bits
end

"""
    bin2int(v::AbstractVector{<:Integer}) -> Integer

Convert a big-endian bit vector (qubit 1 first) to an integer (`Int` when
`length(v) < 8sizeof(Int)`, otherwise `BigInt`).
"""
function bin2int(v::AbstractVector{<:Integer})
    result = length(v) < 8sizeof(Int) ? 0 : big(0)
    @inbounds for bit in v
        result = (result << 1) + bit
    end
    return result
end

"""
    fock_basis(number::Integer, N::Int) -> Vector{Int}

Return the `N`-bit computational-basis configuration for integer `number`
(qubit 1 is the most significant bit).
"""
fock_basis(number::Integer, N::Int) = int2bin(number, N)

"""
    fock_basis_create(N::Int) -> Vector{Vector{Int}}

Return all `N`-bit computational-basis configurations in integer order,
from all zeros to all ones. Qubit 1 is the most significant bit.
"""
fock_basis_create(N::Int) = int2bin.(0:(_statevector_dim(N) - 1), N)

"""
    hamming_distance(v1::AbstractVector{<:Integer}, v2::AbstractVector{<:Integer}) -> Int

Return the Hamming distance between two binary vectors of equal length.
"""
function hamming_distance(v1::AbstractVector{<:Integer}, v2::AbstractVector{<:Integer})
    length(v1) == length(v2) || throw(DimensionMismatch("vectors must have the same length"))
    dist = 0
    @inbounds for i in eachindex(v1, v2)
        dist += Int(v1[i] ⊻ v2[i])
    end
    return dist
end

"""
    sparsevector(vec::AbstractArray) -> SparseVector

Convert `vec` to a `SparseVector`.
"""
sparsevector(vec::AbstractArray) = sa.SparseVector(vec)

"""
    fields(x)

Return the public property names of `x`.
"""
fields(m) = propertynames(m)

"""
    ro3(x)

Round `x` to 3 significant digits.
"""
ro3(x) = round(x, sigdigits=3)

"""
    ro10(x)

Round `x` to 10 decimal digits.
"""
ro10(x) = round(x, digits=10)

"""
    @docVSC(fn)

Display the docstring of `fn` as Markdown (useful in VSCode notebooks).
"""
macro docVSC(fn)
    return :(display("text/markdown", Base.doc($fn)))
end

function _unsupported_keyword_check(kwargs, allowed_keys)
    isempty(kwargs) && return nothing
    invalid = Symbol[k for k in keys(kwargs) if k ∉ allowed_keys]
    if !isempty(invalid)
        throw(ArgumentError("Unsupported keyword argument(s) provided: $(invalid)"))
    end
    return nothing
end

# Sample an index 1:length(probs) according to nonnegative weights without allocating.
function _weighted_sample(probs::AbstractVector)
    total = 0.0
    last_positive = 0
    @inbounds for i in eachindex(probs)
        p = probs[i]
        isfinite(p) || throw(ArgumentError("probabilities must be finite"))
        p >= -1e-12 || throw(ArgumentError("probabilities must be nonnegative"))
        w = p > 0 ? float(p) : 0.0
        total += w
        w > 0 && (last_positive = i)
    end
    total > 0 || throw(ArgumentError("at least one probability must be positive"))
    threshold = rand() * total
    cumulative = 0.0
    @inbounds for i in eachindex(probs)
        p = probs[i]
        w = p > 0 ? float(p) : 0.0
        cumulative += w
        threshold < cumulative && return i
    end
    return last_positive # Protect against rounding at the upper endpoint.
end
