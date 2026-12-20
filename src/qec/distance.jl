# Bounded CSS and general stabilizer code-distance search with UInt64 bitmask acceleration.

function _qec_distance_supports(visit, n::Int, weight::Int)
    support = collect(1:weight)
    @inbounds while true
        visit(support) || return false
        position = weight
        while position > 0 && support[position] == n - weight + position
            position -= 1
        end
        position == 0 && return true
        support[position] += 1
        for j in (position + 1):weight
            support[j] = support[j - 1] + 1
        end
    end
end

# Fast UInt64 bitmask commutation check (for codes with n <= 64 qubits).
function _pack_symplectic_masks(mat::Matrix{Int}, n::Int)
    nrows = size(mat, 1)
    xm = Vector{UInt64}(undef, nrows)
    zm = Vector{UInt64}(undef, nrows)
    @inbounds for r in 1:nrows
        x = UInt64(0)
        z = UInt64(0)
        for q in 1:n
            mat[r, q] == 1 && (x |= UInt64(1) << (q - 1))
            mat[r, n + q] == 1 && (z |= UInt64(1) << (q - 1))
        end
        xm[r] = x
        zm[r] = z
    end
    return xm, zm
end

@inline function _qec_distance_candidate_u64(cx::Vector{UInt64}, cz::Vector{UInt64},
                                             lx::Vector{UInt64}, lz::Vector{UInt64},
                                             x::UInt64, z::UInt64)
    @inbounds for r in eachindex(cx, cz)
        isodd(count_ones((cx[r] & z) ⊻ (cz[r] & x))) && return false
    end
    @inbounds for r in eachindex(lx, lz)
        isodd(count_ones((lx[r] & z) ⊻ (lz[r] & x))) && return true
    end
    return false
end

function _qec_distance_candidate(checks::Matrix{Int}, logicals::Matrix{Int}, x::BitVector, z::BitVector)
    n = length(x)
    @inbounds for row in axes(checks, 1)
        parity = false
        for q in 1:n
            parity ⊻= (checks[row, q] == 1 && z[q]) ⊻ (checks[row, n + q] == 1 && x[q])
        end
        parity && return false
    end
    @inbounds for row in axes(logicals, 1)
        parity = false
        for q in 1:n
            parity ⊻= (logicals[row, q] == 1 && z[q]) ⊻ (logicals[row, n + q] == 1 && x[q])
        end
        parity && return true
    end
    return false
end

"""
    code_distance(code::StabilizerCode; max_weight=4, max_candidates=250_000)

Search increasing Pauli weights for a nontrivial logical operator commuting with
all stabilizers and anticommuting with at least one logical X/Z representative.
"""
function code_distance(code::StabilizerCode; max_weight::Int=4, max_candidates::Int=250_000)
    code.k > 0 || throw(ArgumentError("distance is undefined for a code encoding no logical qubits"))
    max_weight >= 1 || throw(ArgumentError("max_weight must be positive"))
    max_candidates >= 1 || throw(ArgumentError("max_candidates must be positive"))
    n = code.n
    checks = Matrix{Int}(code.generator)
    logicals = Matrix{Int}(vcat(code.info.logical_XZ_vecs...))
    css = all(row -> all(iszero, @view row[1:n]) || all(iszero, @view row[(n + 1):end]), eachrow(checks))

    use_u64 = n <= 64
    cx, cz = use_u64 ? _pack_symplectic_masks(checks, n) : (UInt64[], UInt64[])
    lx, lz = use_u64 ? _pack_symplectic_masks(logicals, n) : (UInt64[], UInt64[])
    x_bv, z_bv = falses(n), falses(n)

    dx = dz = nothing
    x_witness = z_witness = witness = nothing
    distance = nothing
    candidates = searched_through = 0
    truncated = false

    for weight in 1:min(max_weight, n)
        completed = _qec_distance_supports(n, weight) do support
            if css
                for pkind in 1:2 # 1 = X, 2 = Z
                    ((pkind == 1 && dx !== nothing) || (pkind == 2 && dz !== nothing)) && continue
                    if candidates == max_candidates
                        truncated = true
                        return false
                    end
                    candidates += 1
                    hit = if use_u64
                        mask = UInt64(0)
                        @inbounds for q in support
                            mask |= UInt64(1) << (q - 1)
                        end
                        pkind == 1 ?
                            _qec_distance_candidate_u64(cx, cz, lx, lz, mask, UInt64(0)) :
                            _qec_distance_candidate_u64(cx, cz, lx, lz, UInt64(0), mask)
                    else
                        fill!(x_bv, false); fill!(z_bv, false)
                        @inbounds for q in support
                            pkind == 1 ? (x_bv[q] = true) : (z_bv[q] = true)
                        end
                        _qec_distance_candidate(checks, logicals, x_bv, z_bv)
                    end
                    if hit
                        if distance === nothing
                            distance = weight
                            pname = pkind == 1 ? "X" : "Z"
                            witness = Op[Op(pname, q; noisy=false) for q in support]
                        end
                        if pkind == 1
                            dx, x_witness = weight, copy(support)
                        else
                            dz, z_witness = weight, copy(support)
                        end
                        dx !== nothing && dz !== nothing && return false
                    end
                end
            else
                # Enumerate 3^weight X/Y/Z assignments via base-3 counter (no tuple/string allocations).
                n_assign = 3^weight
                @inbounds for code3 in 0:(n_assign - 1)
                    if candidates == max_candidates
                        truncated = true
                        return false
                    end
                    candidates += 1
                    rem = code3
                    hit = if use_u64
                        xm = UInt64(0)
                        zm = UInt64(0)
                        for i in 1:weight
                            d = rem % 3
                            rem ÷= 3
                            bit = UInt64(1) << (support[i] - 1)
                            d != 2 && (xm |= bit) # 0=X, 1=Y, 2=Z
                            d != 0 && (zm |= bit)
                        end
                        _qec_distance_candidate_u64(cx, cz, lx, lz, xm, zm)
                    else
                        fill!(x_bv, false); fill!(z_bv, false)
                        for i in 1:weight
                            d = rem % 3
                            rem ÷= 3
                            q = support[i]
                            x_bv[q] = (d != 2)
                            z_bv[q] = (d != 0)
                        end
                        _qec_distance_candidate(checks, logicals, x_bv, z_bv)
                    end
                    if hit
                        distance = weight
                        rem2 = code3
                        witness = Op[]
                        for i in 1:weight
                            d = rem2 % 3
                            rem2 ÷= 3
                            push!(witness, Op(d == 0 ? "X" : d == 1 ? "Y" : "Z", support[i]; noisy=false))
                        end
                        return false
                    end
                end
            end
            return true
        end
        completed && (searched_through = weight)
        (truncated || (!css && distance !== nothing) || (dx !== nothing && dz !== nothing)) && break
    end

    frontier = searched_through + 1
    return (
        distance = distance,
        exact = distance !== nothing,
        lower_bound = distance === nothing ? frontier : distance,
        witness = witness,
        dx = dx,
        dz = dz,
        dx_lower_bound = css ? (dx === nothing ? frontier : dx) : nothing,
        dz_lower_bound = css ? (dz === nothing ? frontier : dz) : nothing,
        x_witness = x_witness,
        z_witness = z_witness,
        searched_through = searched_through,
        candidates = candidates,
        truncated = truncated,
        stop_reason = truncated ? :max_candidates :
            ((!css && distance !== nothing) || (dx !== nothing && dz !== nothing) ? :found : :max_weight),
        method = css ? :css_support : :pauli_support,
    )
end
