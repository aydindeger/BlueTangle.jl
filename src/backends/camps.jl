# Clifford-Augmented Matrix Product State (CAMPS) backend.
#
# Represents an N-qubit pure state as |Ψ⟩ = C |φ⟩, where C is an N-qubit
# Clifford unitary tracked in O(N²) space by `CliffordTableau`, and |φ⟩ is a
# disentangled non-Clifford MPS core.

"""
    CAMPSState(N::Int)
    CAMPSState(psi::it.MPS)
    CAMPSState(tableau::CliffordTableau, mps::it.MPS)

Clifford-Augmented Matrix Product State representing `|Ψ⟩ = C |φ⟩`, where
`tableau::CliffordTableau` tracks an `N`-qubit Clifford frame `C` in `O(N²)`
space and `mps::it.MPS` stores the disentangled non-Clifford MPS core `|φ⟩`.

Clifford gates update `tableau` in `O(N)` time without changing `mps` or its
bond dimension. Non-Clifford gates pull their Pauli generators through `C`,
apply free-zero Pauli reduction and optional two-qubit Clifford disentangling
sweeps (`disentangle=true`, `nsweeps=2`), and update `mps` with configurable
`cutoff` (default `1e-12`) and `maxdim` (default `nothing`).

Because `tableau` represents `C` up to a global phase, `to_state` and `to_MPS`
reproduce the physical state up to a single global phase, whereas `to_rho`,
`expect`, `correlation`, `fidelity`, `sample`, `measure`, `shadow`, and
`qec_round` are independent of global phase.
"""
mutable struct CAMPSState
    tableau::CliffordTableau
    mps::it.MPS

    function CAMPSState(tableau::CliffordTableau, mps::it.MPS)
        tableau.n == length(mps) ||
            throw(DimensionMismatch("tableau size ($(tableau.n)) must match MPS length ($(length(mps)))"))
        return new(tableau, mps)
    end
end

function CAMPSState(n::Int)
    n > 0 || throw(ArgumentError("number of qubits must be positive"))
    return CAMPSState(CliffordTableau(n), zero_state(N_MPS(n)))
end

function CAMPSState(psi::it.MPS)
    n = length(psi)
    n > 0 || throw(ArgumentError("MPS must have at least one site"))
    return CAMPSState(CliffordTableau(n), copy(psi))
end

Base.copy(st::CAMPSState) = CAMPSState(copy(st.tableau), copy(st.mps))
Base.show(io::IO, st::CAMPSState) = print(io, "CAMPSState(N=$(get_N(st)), maxlinkdim=$(maxlinkdim(st)))")

get_N(state::CAMPSState) = state.tableau.n
clifford_ops(st::CAMPSState) = clifford_ops(st.tableau)

*(o::QuantumOps, state::CAMPSState) = apply(state, o)
*(spec::Tuple, state::CAMPSState) = apply(state, Op(spec...))
*(specs::AbstractVector{<:Tuple}, state::CAMPSState) = apply(state, specs)

# =============================================================================
# Disentangling & Free-Zero Pauli Reduction
# =============================================================================

function _camps_vn_entropy(svals::Vector{Float64})
    Z = sum(abs2, svals)
    Z <= 0 && return 0.0
    S = 0.0
    invZ = 1.0 / Z
    @inbounds for sv in svals
        q = (sv * sv) * invZ
        q > 1e-15 && (S -= q * log(q))
    end
    return S
end

function _camps_trunc_kwargs(maxdim::Union{Nothing,Int}, cutoff::Real; scale::Int=1)
    return maxdim === nothing ? (; cutoff=cutoff) : (; maxdim=scale * maxdim, cutoff=cutoff)
end

function _camps_disentangle_sweep!(st::CAMPSState;
                                   maxdim::Union{Nothing,Int}=nothing,
                                   cutoff::Real=1e-12,
                                   nsweeps::Int=2,
                                   tol_improve::Real=1e-9)
    psi = st.mps
    n = length(psi)
    (n <= 1 || nsweeps <= 0) && return false
    sites = it.siteinds(psi)
    trunc_kw = _camps_trunc_kwargs(maxdim, cutoff)
    improved_any = false

    for sweep in 1:nsweeps
        bonds = isodd(sweep) ? (1:(n - 1)) : ((n - 1):-1:1)
        sweep_improved = false
        for b in bonds
            it.orthogonalize!(psi, b)
            wf = psi[b] * psi[b + 1]
            linds = b == 1 ? (sites[b],) : (it.linkind(psi, b - 1), sites[b])

            U0, S0, _ = it.svd(wf, linds; cutoff=cutoff)
            sv0 = Float64[S0[k, k] for k in 1:it.dim(it.commonind(U0, S0))]
            best_S = _camps_vn_entropy(sv0)
            best_idx = 1
            best_wf = wf

            if length(sv0) > 1 || best_S > 1e-12
                for idx in 2:length(_CAMPS_COSETS_2Q)
                    D = _CAMPS_COSETS_2Q[idx]
                    op_t = it.op(D.mat, sites[b + 1], sites[b])
                    wf_try = it.noprime(op_t * wf)
                    Ut, St, _ = it.svd(wf_try, linds; cutoff=cutoff)
                    svt = Float64[St[k, k] for k in 1:it.dim(it.commonind(Ut, St))]
                    St_ent = _camps_vn_entropy(svt)
                    if St_ent < best_S - tol_improve
                        best_S = St_ent
                        best_idx = idx
                        best_wf = wf_try
                        best_S <= 1e-12 && break
                    end
                end
            end

            if best_idx != 1
                D = _CAMPS_COSETS_2Q[best_idx]
                for (nm, lq, lt) in D.gates
                    gq = lq == 1 ? b : b + 1
                    gt = lt < 0 ? -1 : (lt == 1 ? b : b + 1)
                    _tableau_right_dag_gate!(st.tableau, nm, gq, gt)
                end
                sweep_improved = true
                improved_any = true
            end

            U, S, V = it.svd(best_wf, linds; trunc_kw...)
            if isodd(sweep)
                psi[b] = U
                psi[b + 1] = S * V
            else
                psi[b] = U * S
                psi[b + 1] = V
            end
        end
        sweep_improved || break
    end
    st.mps = la.normalize(psi)
    return improved_any
end

function _camps_free_zero_sites(psi::it.MPS; tol::Real=1e-11)
    z_exps = real.(it.expect(psi, "Z"))
    zeros_q = Int[]
    @inbounds for q in eachindex(z_exps)
        z_exps[q] > 1.0 - tol && push!(zeros_q, q)
    end
    return zeros_q
end

function _camps_reduce_pauli_via_free_zeros!(tab::CliffordTableau, psi::it.MPS, p_tilde::_PauliString)
    free_zeros = _camps_free_zero_sites(psi)
    isempty(free_zeros) && return 0

    pivot = 0
    for q in free_zeros
        if p_tilde.x[q]
            pivot = q
            break
        end
    end

    if pivot != 0
        if p_tilde.z[pivot]
            _tableau_right_dag_gate!(tab, "SD", pivot)
            _pauli_conj_gate!(p_tilde, "SD", pivot)
        end
        for a in 1:tab.n
            a == pivot && continue
            xa, za = p_tilde.x[a], p_tilde.z[a]
            if xa || za
                gname = (xa && za) ? "CY" : (xa ? "CX" : "CZ")
                _tableau_right_dag_gate!(tab, gname, pivot, a)
                _pauli_conj_gate!(p_tilde, gname, pivot, a)
            end
        end
        return pivot
    end

    for q in free_zeros
        (!p_tilde.x[q] && p_tilde.z[q]) && (p_tilde.z[q] = false)
    end
    return 0
end

# =============================================================================
# Pauli Rotations & Unitary Gate Decompositions (ZYZ, KAK, Controlled)
# =============================================================================

function _camps_apply_pauli_ops_mps(psi::it.MPS, pauli_ops::Vector{Op})
    isempty(pauli_ops) && return copy(psi)
    sites = it.siteinds(psi)
    out = copy(psi)
    for op in pauli_ops
        out = it.apply(it.op(op.mat, sites[op.qubit]), out; cutoff=0.0)
    end
    return out
end

function _camps_apply_pauli_string_rot!(st::CAMPSState, p::_PauliString, theta::Real;
                                        maxdim::Union{Nothing,Int}=nothing,
                                        cutoff::Real=1e-12,
                                        disentangle::Bool=true,
                                        nsweeps::Int=2)
    eff = Float64(p.phase) * Float64(theta)
    half_pi_units = round(eff / (π / 2))
    if abs(eff - half_pi_units * (π / 2)) < 1e-12
        k = mod(Int(half_pi_units), 4)
        if k == 0
            return st
        elseif k == 2
            _tableau_left_pauli!(st.tableau, p)
            return st
        elseif k == 1
            _tableau_left_pauli_phase!(st.tableau, _PauliString(Int8(1), p.x, p.z), +1)
            return st
        else
            _tableau_left_pauli_phase!(st.tableau, _PauliString(Int8(1), p.x, p.z), -1)
            return st
        end
    end

    p_tilde = _tableau_pullback(st.tableau, p)
    disentangle && _camps_reduce_pauli_via_free_zeros!(st.tableau, st.mps, p_tilde)
    pauli_ops = _pauli_to_ops(p_tilde)

    if isempty(pauli_ops)
        return st
    elseif length(pauli_ops) == 1
        op1 = only(pauli_ops)
        rot_angle = Int(p_tilde.phase) * Float64(theta)
        rot_mat = op1.name == "X" ? _RX(rot_angle) :
                  op1.name == "Y" ? _RY(rot_angle) : _RZ(rot_angle)
        sites = it.siteinds(st.mps)
        st.mps = la.normalize(it.apply(it.op(rot_mat, sites[op1.qubit]), st.mps; cutoff=cutoff))
        return st
    end

    c = cos(theta / 2)
    s = -im * sin(theta / 2) * Int(p_tilde.phase)
    p_phi = _camps_apply_pauli_ops_mps(st.mps, pauli_ops)
    combined = +(c * st.mps, s * p_phi; alg="directsum")

    if disentangle
        it.truncate!(combined; _camps_trunc_kwargs(maxdim, cutoff; scale=2)...)
        st.mps = la.normalize(combined)
        _camps_disentangle_sweep!(st; maxdim=maxdim, cutoff=cutoff, nsweeps=nsweeps)
    else
        it.truncate!(combined; _camps_trunc_kwargs(maxdim, cutoff)...)
        st.mps = la.normalize(combined)
    end
    return st
end

_camps_apply_axis_rot!(st::CAMPSState, axis::Symbol, q::Int, theta::Real; kwargs...) =
    _camps_apply_pauli_string_rot!(st, _pauli_single(st.tableau.n, q, axis), theta; kwargs...)

function _camps_apply_1q_unitary!(st::CAMPSState, U::AbstractMatrix, q::Int; kwargs...)
    M = Matrix{ComplexF64}(U)
    isunitary(M) || throw(ArgumentError("CAMPS single-qubit gate matrix must be unitary"))

    if abs(M[1, 2]) < 1e-12 && abs(M[2, 1]) < 1e-12
        return _camps_apply_axis_rot!(st, :Z, q, angle(M[2, 2] / M[1, 1]); kwargs...)
    end
    Mx = gate.H * M * gate.H
    if abs(Mx[1, 2]) < 1e-12 && abs(Mx[2, 1]) < 1e-12
        return _camps_apply_axis_rot!(st, :X, q, angle(Mx[2, 2] / Mx[1, 1]); kwargs...)
    end
    My = gate.HSP * M * gate.HSP'
    if abs(My[1, 2]) < 1e-12 && abs(My[2, 1]) < 1e-12
        return _camps_apply_axis_rot!(st, :Y, q, angle(My[2, 2] / My[1, 1]); kwargs...)
    end

    _, β, γ, δ = zyz_decomposition(M)
    abs(δ) > 1e-12 && _camps_apply_axis_rot!(st, :Z, q, δ; kwargs...)
    abs(γ) > 1e-12 && _camps_apply_axis_rot!(st, :Y, q, γ; kwargs...)
    abs(β) > 1e-12 && _camps_apply_axis_rot!(st, :Z, q, β; kwargs...)
    return st
end

const _KAK_MAGIC_Q = (1.0 / sqrt(2.0)) * ComplexF64[
    1  0   0  im;
    0  im  1  0;
    0  im -1  0;
    1  0   0 -im
]

function _kak_simultaneous_real_eigen(R::Matrix{Float64}, Imat::Matrix{Float64})
    F = la.eigen(la.Symmetric(R))
    vals = F.values
    V = copy(F.vectors)
    i = 1
    while i <= 4
        j = i
        while j < 4 && abs(vals[j + 1] - vals[i]) < 1e-8
            j += 1
        end
        if j > i
            subV = V[:, i:j]
            V[:, i:j] = subV * la.eigen(la.Symmetric(subV' * Imat * subV)).vectors
        end
        i = j + 1
    end
    la.det(V) < 0 && (V[:, 1] .= -V[:, 1])
    return V
end

function _kak_decompose_2q(U::AbstractMatrix)
    M0 = Matrix{ComplexF64}(U)
    isunitary(M0) || throw(ArgumentError("CAMPS two-qubit gate matrix must be unitary"))
    Usu = M0 * cis(-angle(la.det(M0)) / 4)

    M = _KAK_MAGIC_Q' * Usu * _KAK_MAGIC_Q
    W = transpose(M) * M
    O = _kak_simultaneous_real_eigen(real.(W), imag.(W))
    λ = angle.(la.diag(transpose(O) * W * O)) ./ 2
    K1 = real.(M * O * la.Diagonal(cis.(-λ)))
    if la.det(K1) < 0
        K1[:, 1] .= -K1[:, 1]
        λ[1] += π
    end

    A1, A2 = kronecker_decomposition(_KAK_MAGIC_Q * K1 * _KAK_MAGIC_Q')
    B1, B2 = kronecker_decomposition(_KAK_MAGIC_Q * transpose(O) * _KAK_MAGIC_Q')
    θx = (λ[3] + λ[4] - λ[1] - λ[2]) / 2
    θy = (λ[1] + λ[3] - λ[2] - λ[4]) / 2
    θz = (λ[2] + λ[3] - λ[1] - λ[4]) / 2
    return A1, A2, θx, θy, θz, B1, B2
end

function _camps_apply_cp!(st::CAMPSState, q::Int, t::Int, λ::Real; kwargs...)
    n = st.tableau.n
    _camps_apply_axis_rot!(st, :Z, q, λ / 2; kwargs...)
    _camps_apply_axis_rot!(st, :Z, t, λ / 2; kwargs...)
    return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Z, t, :Z), -λ / 2; kwargs...)
end

function _camps_apply_2q_unitary!(st::CAMPSState, mat::AbstractMatrix, q::Int, t::Int;
                                  name::AbstractString="", kwargs...)
    n = st.tableau.n
    up = uppercase(_clean_name(String(name)))

    if up in ("CI", "CX", "CNOT", "CZ", "CY", "SWAP", "ISWAP", "FSWAP", "ECR", "H2") &&
       isapprox(mat, gates(up); atol=1e-12, rtol=1e-12)
        return _tableau_left_gate!(st.tableau, up, q, t)
    elseif up == "CS" && isapprox(mat, gate.CS; atol=1e-12, rtol=1e-12)
        return _camps_apply_cp!(st, q, t, π / 2; kwargs...)
    elseif up == "CSD" && isapprox(mat, gate.CSD; atol=1e-12, rtol=1e-12)
        return _camps_apply_cp!(st, q, t, -π / 2; kwargs...)
    elseif up == "CT" && isapprox(mat, gate.CT; atol=1e-12, rtol=1e-12)
        return _camps_apply_cp!(st, q, t, π / 4; kwargs...)
    elseif up == "CTD" && isapprox(mat, gate.CTD; atol=1e-12, rtol=1e-12)
        return _camps_apply_cp!(st, q, t, -π / 4; kwargs...)
    elseif up == "CH" && isapprox(mat, gate.CH; atol=1e-12, rtol=1e-12)
        _camps_apply_axis_rot!(st, :Y, t, -π / 4; kwargs...)
        _tableau_left_gate!(st.tableau, "CZ", q, t)
        return _camps_apply_axis_rot!(st, :Y, t, π / 4; kwargs...)
    elseif up == "SYC" && isapprox(mat, gate.SYC; atol=1e-12, rtol=1e-12)
        _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), π / 2; kwargs...)
        _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), π / 2; kwargs...)
        return _camps_apply_cp!(st, q, t, -π / 6; kwargs...)
    elseif up in ("CP", "RXX", "RYY", "RZZ", "RXY", "GIVENS", "FSIM", "SWAPA") &&
           endswith(strip(name), ")") && isapprox(mat, gates(name); atol=1e-12, rtol=1e-12)
        args = _get_name_and_arguments(String(name))[3]
        if up == "CP"
            return _camps_apply_cp!(st, q, t, args[1]; kwargs...)
        elseif up == "RXX"
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), 2 * args[1]; kwargs...)
        elseif up == "RYY"
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), 2 * args[1]; kwargs...)
        elseif up == "RZZ"
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Z, t, :Z), args[1]; kwargs...)
        elseif up == "RXY"
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), args[1]; kwargs...)
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), args[1]; kwargs...)
        elseif up == "GIVENS"
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :X), args[1]; kwargs...)
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :Y), -args[1]; kwargs...)
        elseif up == "FSIM"
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), args[1]; kwargs...)
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), args[1]; kwargs...)
            return _camps_apply_cp!(st, q, t, args[2]; kwargs...)
        elseif up == "SWAPA"
            θ = π * args[1] / 2
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), θ; kwargs...)
            _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), θ; kwargs...)
            return _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Z, t, :Z), θ; kwargs...)
        end
    end

    A1, A2, θx, θy, θz, B1, B2 = _kak_decompose_2q(mat)
    _camps_apply_1q_unitary!(st, B1, q; kwargs...)
    _camps_apply_1q_unitary!(st, B2, t; kwargs...)
    abs(θx) > 1e-12 && _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :X, t, :X), θx; kwargs...)
    abs(θy) > 1e-12 && _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Y, t, :Y), θy; kwargs...)
    abs(θz) > 1e-12 && _camps_apply_pauli_string_rot!(st, _pauli_two(n, q, :Z, t, :Z), θz; kwargs...)
    _camps_apply_1q_unitary!(st, A1, q; kwargs...)
    _camps_apply_1q_unitary!(st, A2, t; kwargs...)
    return st
end

function _camps_apply_controlled_1q!(st::CAMPSState, mat::AbstractMatrix, c::Int, q::Int; kwargs...)
    M = Matrix{ComplexF64}(mat)
    isunitary(M) || throw(ArgumentError("controlled single-qubit gate matrix must be unitary"))

    if isapprox(M, gate.I; atol=1e-12, rtol=1e-12)
        return st
    elseif isapprox(M, gate.X; atol=1e-12, rtol=1e-12)
        return _tableau_left_gate!(st.tableau, "CX", c, q)
    elseif isapprox(M, gate.Y; atol=1e-12, rtol=1e-12)
        return _tableau_left_gate!(st.tableau, "CY", c, q)
    elseif isapprox(M, gate.Z; atol=1e-12, rtol=1e-12)
        return _tableau_left_gate!(st.tableau, "CZ", c, q)
    elseif abs(M[1, 2]) < 1e-12 && abs(M[2, 1]) < 1e-12
        φ0, φ1 = angle(M[1, 1]), angle(M[2, 2])
        abs(φ0) > 1e-12 && _camps_apply_axis_rot!(st, :Z, c, φ0; kwargs...)
        abs(φ1 - φ0) > 1e-12 && _camps_apply_cp!(st, c, q, φ1 - φ0; kwargs...)
        return st
    end

    α, β, γ, δ = zyz_decomposition(M)
    abs(α) > 1e-12 && _camps_apply_axis_rot!(st, :Z, c, α; kwargs...)
    abs(δ - β) > 1e-12 && _camps_apply_axis_rot!(st, :Z, q, (δ - β) / 2; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", c, q)
    abs(δ + β) > 1e-12 && _camps_apply_axis_rot!(st, :Z, q, -(δ + β) / 2; kwargs...)
    abs(γ) > 1e-12 && _camps_apply_axis_rot!(st, :Y, q, -γ / 2; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", c, q)
    abs(γ) > 1e-12 && _camps_apply_axis_rot!(st, :Y, q, γ / 2; kwargs...)
    abs(β) > 1e-12 && _camps_apply_axis_rot!(st, :Z, q, β; kwargs...)
    return st
end

function _camps_apply_ccz!(st::CAMPSState, a::Int, b::Int, c::Int; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", b, c)
    _camps_apply_axis_rot!(st, :Z, c, -π / 4; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", a, c)
    _camps_apply_axis_rot!(st, :Z, c, π / 4; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", b, c)
    _camps_apply_axis_rot!(st, :Z, c, -π / 4; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", a, c)
    _camps_apply_axis_rot!(st, :Z, b, π / 4; kwargs...)
    _camps_apply_axis_rot!(st, :Z, c, π / 4; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", a, b)
    _camps_apply_axis_rot!(st, :Z, a, π / 4; kwargs...)
    _camps_apply_axis_rot!(st, :Z, b, -π / 4; kwargs...)
    _tableau_left_gate!(st.tableau, "CX", a, b)
    return st
end

function _camps_apply_controlled_2q!(st::CAMPSState, mat::AbstractMatrix, c::Int, q::Int, t::Int; kwargs...)
    if isapprox(mat, gate.CZ; atol=1e-12, rtol=1e-12)
        return _camps_apply_ccz!(st, c, q, t; kwargs...)
    elseif isapprox(mat, gate.CX; atol=1e-12, rtol=1e-12)
        _tableau_left_gate!(st.tableau, "H", t)
        _camps_apply_ccz!(st, c, q, t; kwargs...)
        _tableau_left_gate!(st.tableau, "H", t)
        return st
    elseif isapprox(mat, gate.CY; atol=1e-12, rtol=1e-12)
        _tableau_left_gate!(st.tableau, "SD", t)
        _tableau_left_gate!(st.tableau, "H", t)
        _camps_apply_ccz!(st, c, q, t; kwargs...)
        _tableau_left_gate!(st.tableau, "H", t)
        _tableau_left_gate!(st.tableau, "S", t)
        return st
    elseif isapprox(mat, gate.SWAP; atol=1e-12, rtol=1e-12)
        _tableau_left_gate!(st.tableau, "CX", t, q)
        _tableau_left_gate!(st.tableau, "H", t)
        _camps_apply_ccz!(st, c, q, t; kwargs...)
        _tableau_left_gate!(st.tableau, "H", t)
        _tableau_left_gate!(st.tableau, "CX", t, q)
        return st
    end
    throw(ArgumentError("CAMPS supports controlled CX, CY, CZ, and SWAP as 3-qubit gates; decompose other 3-qubit operations into 1- and 2-qubit gates"))
end

# =============================================================================
# Pauli Measurements, Conditional Branches, Reset & Noise Channels
# =============================================================================

function _camps_absorb_1q_clifford!(st::CAMPSState, name::String, q::Int)
    sites = it.siteinds(st.mps)
    st.mps = la.normalize(it.apply(it.op(gates(name), sites[q]), st.mps; cutoff=0.0))
    _tableau_right_dag_gate!(st.tableau, name, q)
    return st
end

function _camps_born_measure_pauli!(st::CAMPSState, p::_PauliString;
                                    maxdim::Union{Nothing,Int}=nothing,
                                    cutoff::Real=1e-12,
                                    disentangle::Bool=true,
                                    nsweeps::Int=2)
    p_tilde = _tableau_pullback(st.tableau, p)
    pivot = disentangle ? _camps_reduce_pauli_via_free_zeros!(st.tableau, st.mps, p_tilde) : 0

    if pivot != 0
        bit = rand(Bool) ? 1 : 0
        eig = (1 - 2 * bit) * Int(p_tilde.phase)
        eig == -1 && _tableau_right_dag_gate!(st.tableau, "Z", pivot)
        _tableau_right_dag_gate!(st.tableau, "H", pivot)
        return bit
    end

    pauli_ops = _pauli_to_ops(p_tilde)
    if isempty(pauli_ops)
        return p_tilde.phase == 1 ? 0 : 1
    elseif length(pauli_ops) == 1
        op1 = only(pauli_ops)
        sites = it.siteinds(st.mps)
        q = op1.qubit
        rot = op1.name == "X" ? gate.H : op1.name == "Y" ? gate.HSP : gate.I
        if op1.name != "Z"
            st.mps = la.normalize(it.apply(it.op(rot, sites[q]), st.mps; cutoff=cutoff))
        end
        st.mps, local_bit = born_measure_Z(st.mps, q)
        if op1.name != "Z"
            st.mps = la.normalize(it.apply(it.op(rot', sites[q]), st.mps; cutoff=cutoff))
        end
        phys_bit = p_tilde.phase == 1 ? local_bit : (1 - local_bit)
        if disentangle
            if op1.name == "Z"
                local_bit == 1 && _camps_absorb_1q_clifford!(st, "X", q)
            elseif op1.name == "X"
                local_bit == 1 && _camps_absorb_1q_clifford!(st, "Z", q)
                _camps_absorb_1q_clifford!(st, "H", q)
            elseif op1.name == "Y"
                _camps_absorb_1q_clifford!(st, "SD", q)
                local_bit == 1 && _camps_absorb_1q_clifford!(st, "Z", q)
                _camps_absorb_1q_clifford!(st, "H", q)
            end
        end
        return phys_bit
    end

    p_phi = _camps_apply_pauli_ops_mps(st.mps, pauli_ops)
    expval = Int(p_tilde.phase) * real(it.inner(st.mps, p_phi))
    p0 = clamp((1.0 + expval) / 2.0, 0.0, 1.0)
    bit = rand() < p0 ? 0 : 1
    sign = (1 - 2 * bit) * Int(p_tilde.phase)
    projected = +(st.mps, sign * p_phi; alg="directsum")

    if disentangle
        it.truncate!(projected; _camps_trunc_kwargs(maxdim, cutoff; scale=2)...)
        st.mps = la.normalize(projected)
        _camps_disentangle_sweep!(st; maxdim=maxdim, cutoff=cutoff, nsweeps=nsweeps)
    else
        it.truncate!(projected; _camps_trunc_kwargs(maxdim, cutoff)...)
        st.mps = la.normalize(projected)
    end
    return bit
end

function _camps_born_measure!(st::CAMPSState, name::AbstractString, qubit::Int; kwargs...)
    rname = _resolve_measurement_name(String(name))
    axis = (rname == "MX" || rname == "M(X)") ? :X :
           (rname == "MY" || rname == "M(Y)") ? :Y : :Z
    return _camps_born_measure_pauli!(st, _pauli_single(st.tableau.n, qubit, axis); kwargs...)
end

function _born_measure(state::CAMPSState, o::QuantumOps; kwargs...)
    st = copy(state)
    bit = _camps_born_measure!(st, o.name, o.qubit; kwargs...)
    return st, bit
end

"""
    born_measure_Z(state::CAMPSState, qubit::Int;
                   cutoff=1e-12, maxdim=nothing, disentangle=true, nsweeps=2)

Sample a Z measurement of one qubit in a `CAMPSState`. Return the normalized
`(collapsed_state, bit)`, with bit 0 for `|0⟩` and 1 for `|1⟩`.
"""
function born_measure_Z(state::CAMPSState, qubit::Int;
                        cutoff::Real=1e-12,
                        maxdim::Union{Nothing,Int}=nothing,
                        disentangle::Bool=true,
                        nsweeps::Int=2)
    1 <= qubit <= get_N(state) || throw(ArgumentError("invalid qubit index $qubit"))
    st = copy(state)
    bit = _camps_born_measure_pauli!(st, _pauli_single(st.tableau.n, qubit, :Z);
                                     cutoff=cutoff, maxdim=maxdim,
                                     disentangle=disentangle, nsweeps=nsweeps)
    return st, bit
end

function __ifOp_apply(state::CAMPSState, name::String, qubit::Int,
                      if0::Vector{Op}, if1::Vector{Op}, noise=false;
                      track_measurements::Bool=false, kwargs...)
    camps_kw = _extract_camps_kwargs(kwargs)
    st = copy(state)
    bit = _camps_born_measure!(st, name, qubit; camps_kw...)
    return _apply_conditional_branch(st, bit, if0, if1, noise; track_measurements=track_measurements, camps_kw...)
end

function _matrix_pauli_expansion(M::AbstractMatrix, n::Int, qubits::Tuple{Vararg{Int}}; tol::Real=1e-13)
    all(q -> 1 <= q <= n, qubits) || throw(ArgumentError("qubit indices must lie in 1:$n"))
    k = length(qubits)
    dim = 1 << k
    size(M) == (dim, dim) || throw(DimensionMismatch("expected $(dim)×$(dim) matrix for $k qubits"))
    coeffs = _pauli_coefficients_fast(M, k)
    terms = Tuple{ComplexF64,_PauliString}[]
    # Map base-4 index in (I=0, X=1, Y=2, Z=3) order with qubit 1 as least-significant digit.
    @inbounds for idx in 0:(length(coeffs) - 1)
        c = coeffs[idx + 1]
        if abs(c) > tol
            x = falses(n)
            z = falses(n)
            rem = idx
            for j in 1:k
                digit = rem & 3
                rem >>= 2
                q = qubits[j]
                (digit == 1 || digit == 2) && (x[q] = true)
                (digit == 2 || digit == 3) && (z[q] = true)
            end
            push!(terms, (c, _PauliString(Int8(1), x, z)))
        end
    end
    return terms
end

function _camps_apply_general_kraus_op!(st::CAMPSState, K::AbstractMatrix, qubits::Tuple{Vararg{Int}};
                                        maxdim::Union{Nothing,Int}=nothing,
                                        cutoff::Real=1e-12,
                                        disentangle::Bool=true,
                                        nsweeps::Int=2)
    if length(qubits) == 2
        C = reshape(permutedims(reshape(Matrix{ComplexF64}(K), 2, 2, 2, 2), (1, 3, 2, 4)), 4, 4)
        F = la.svd(C)
        if F.S[1] > 1e-14 && (length(F.S) == 1 || F.S[2] <= 1e-12 * F.S[1])
            s = sqrt(F.S[1])
            A = s * reshape(F.Vt[1, :], 2, 2)
            B = s * reshape(F.U[:, 1], 2, 2)
            _camps_apply_general_kraus_op!(st, A, (qubits[1],); maxdim, cutoff, disentangle, nsweeps)
            _camps_apply_general_kraus_op!(st, B, (qubits[2],); maxdim, cutoff, disentangle, nsweeps)
            return st
        end
    end

    terms = _matrix_pauli_expansion(K, st.tableau.n, qubits)
    isempty(terms) && throw(ArgumentError("selected Kraus operator is identically zero"))

    acc = nothing
    for (coeff, p) in terms
        p_tilde = _tableau_pullback(st.tableau, p)
        term_mps = (coeff * Int(p_tilde.phase)) * _camps_apply_pauli_ops_mps(st.mps, _pauli_to_ops(p_tilde))
        acc = acc === nothing ? term_mps : +(acc, term_mps; alg="directsum")
    end

    if disentangle
        it.truncate!(acc; _camps_trunc_kwargs(maxdim, cutoff; scale=2)...)
        st.mps = la.normalize(acc)
        _camps_disentangle_sweep!(st; maxdim=maxdim, cutoff=cutoff, nsweeps=nsweeps)
    else
        it.truncate!(acc; _camps_trunc_kwargs(maxdim, cutoff)...)
        st.mps = la.normalize(acc)
    end
    return st
end

function _is_reset_kraus(kraus_ops::Vector{<:AbstractMatrix})
    length(kraus_ops) == 2 || return false
    size(kraus_ops[1]) == (2, 2) && size(kraus_ops[2]) == (2, 2) || return false
    return isapprox(kraus_ops[1], ComplexF64[1 0; 0 0]; atol=1e-12, rtol=0) &&
           isapprox(kraus_ops[2], ComplexF64[0 1; 0 0]; atol=1e-12, rtol=0)
end

function _camps_apply_quantum_channel!(st::CAMPSState, kraus_ops::Vector{<:AbstractMatrix},
                                       qubits::Int...; kwargs...)
    if length(qubits) == 1 && _is_reset_kraus(kraus_ops)
        bit = _camps_born_measure_pauli!(st, _pauli_single(st.tableau.n, qubits[1], :Z); kwargs...)
        bit == 1 && _tableau_left_gate!(st.tableau, "X", qubits[1])
        return st
    end

    grams = [K' * K for K in kraus_ops]
    weights = [real(la.tr(G)) / size(G, 1) for G in grams]
    tolerances = [8eps(real(float(one(eltype(G))))) for G in grams]
    if all(isapprox(G, p * la.I; rtol=tol, atol=0) for (G, p, tol) in zip(grams, weights, tolerances))
        idx = _weighted_sample(weights)
        U = kraus_ops[idx] / sqrt(weights[idx])
        if length(qubits) == 1
            return _camps_apply_1q_unitary!(st, U, qubits[1]; kwargs...)
        elseif length(qubits) == 2
            return _camps_apply_2q_unitary!(st, U, qubits[1], qubits[2]; kwargs...)
        else
            return _camps_apply_general_kraus_op!(st, U, qubits; kwargs...)
        end
    end

    probs = Vector{Float64}(undef, length(kraus_ops))
    for (m, G) in enumerate(grams)
        p_m = 0.0
        for (coeff, P) in _matrix_pauli_expansion(G, st.tableau.n, qubits)
            p_m += real(coeff) * _camps_expect_pauli(st, P)
        end
        probs[m] = max(0.0, p_m)
    end
    idx = _weighted_sample(probs)
    return _camps_apply_general_kraus_op!(st, kraus_ops[idx], qubits; kwargs...)
end

function apply_noise(state::CAMPSState, op::QuantumOps, noise::NoiseModel; kwargs...)
    (hasproperty(op, :noisy) && op.noisy) || return state
    st = copy(state)
    _camps_apply_noise!(st, op, noise; kwargs...)
    return st
end

function _camps_apply_noise!(st::CAMPSState, op::QuantumOps, noise::NoiseModel; kwargs...)
    (hasproperty(op, :noisy) && op.noisy) || return st
    if op.q == 1
        if op.control == -2
            noise.q1 isa QuantumChannel && _camps_apply_quantum_channel!(st, noise.q1.kraus, op.qubit; kwargs...)
        elseif noise.q2 isa QuantumChannel
            _camps_apply_quantum_channel!(st, noise.q2.kraus, op.control, op.qubit; kwargs...)
        end
    elseif op.q == 2 && noise.q2 isa QuantumChannel
        _camps_apply_quantum_channel!(st, noise.q2.kraus, op.qubit, op.target_qubit; kwargs...)
    end
    return st
end

# =============================================================================
# Core `apply` & `camps` Entry Points
# =============================================================================

function _extract_camps_kwargs(kwargs)
    cutoff = get(kwargs, :cutoff, 1e-12)
    maxdim = get(kwargs, :maxdim, nothing)
    disentangle = get(kwargs, :disentangle, true)
    nsweeps = get(kwargs, :nsweeps, 2)
    cutoff >= 0 || throw(ArgumentError("cutoff must be nonnegative"))
    (maxdim === nothing || (maxdim isa Integer && maxdim > 0)) ||
        throw(ArgumentError("maxdim must be nothing or a positive integer"))
    nsweeps >= 0 || throw(ArgumentError("nsweeps must be nonnegative"))
    return (cutoff=cutoff, maxdim=maxdim === nothing ? nothing : Int(maxdim),
            disentangle=Bool(disentangle), nsweeps=Int(nsweeps))
end

function _camps_apply_op!(st::CAMPSState, op::QuantumOps;
                          noise::Union{NoiseModel,Bool}=false,
                          track_measurements::Bool=false,
                          pars=nothing,
                          cutoff::Real=1e-12,
                          maxdim::Union{Nothing,Int}=nothing,
                          disentangle::Bool=true,
                          nsweeps::Int=2)
    mid_measurements = Int[]
    ckw = (cutoff=cutoff, maxdim=maxdim, disentangle=disentangle, nsweeps=nsweeps)

    if op isa OpF
        if op.data isa Vector{<:QuantumOps}
            for nested in op.data
                st, nested_bits = _camps_apply_op!(st, nested; noise=noise,
                                                   track_measurements=track_measurements,
                                                   pars=pars, ckw...)
                track_measurements && append!(mid_measurements, nested_bits)
            end
        elseif op.data isa Function
            st = op.data(st)
            st isa CAMPSState || throw(ArgumentError("OpF callback must return a CAMPSState"))
            st = copy(st)
        elseif op.data isa AbstractMatrix
            dim = size(op.data, 1)
            if dim == 2 && get_N(st) == 1
                _camps_apply_1q_unitary!(st, op.data, 1; ckw...)
            elseif dim == 4 && get_N(st) == 2
                _camps_apply_2q_unitary!(st, op.data, 1, 2; ckw...)
            else
                throw(ArgumentError("dense full-register OpF matrices above 2 qubits are not supported on CAMPSState"))
            end
        end
    elseif op isa OpQC
        if op.q == 1
            _camps_apply_quantum_channel!(st, op.kraus, op.qubit; ckw...)
        elseif op.q == 2
            _camps_apply_quantum_channel!(st, op.kraus, op.qubit, op.target_qubit; ckw...)
        elseif op.q == 3
            _camps_apply_quantum_channel!(st, op.kraus, op.qubit, op.qubit + 1, op.qubit + 2; ckw...)
        else
            throw(ArgumentError("unsupported OpQC arity $(op.q) on CAMPSState"))
        end
    elseif op.type == "🔬"
        if op isa ifOp
            st, record = op.born_apply(st, noise; track_measurements=track_measurements, ckw...)
            track_measurements && append!(mid_measurements, record)
        else
            bit = _camps_born_measure!(st, op.name, op.qubit; ckw...)
            track_measurements && push!(mid_measurements, bit)
        end
    else
        mat = op.type == "f" ? op.mat(pars...) : op.mat
        if op.control == -2
            if op.q == 1
                up = uppercase(_clean_name(op.name))
                if up in ("I", "X", "Y", "Z", "H", "S", "SD", "SDG", "SX", "XSQRT",
                          "SXDG", "SXD", "XSQRTD", "XSQRTDG", "HSP", "HY") &&
                   isapprox(mat, gates(up); atol=1e-12, rtol=1e-12)
                    _tableau_left_gate!(st.tableau, up, op.qubit)
                elseif up == "T" && isapprox(mat, gate.T; atol=1e-12, rtol=1e-12)
                    _camps_apply_axis_rot!(st, :Z, op.qubit, π / 4; ckw...)
                elseif (up == "TD" || up == "TDG") && isapprox(mat, gate.TD; atol=1e-12, rtol=1e-12)
                    _camps_apply_axis_rot!(st, :Z, op.qubit, -π / 4; ckw...)
                else
                    _camps_apply_1q_unitary!(st, mat, op.qubit; ckw...)
                end
            elseif op.q == 2
                _camps_apply_2q_unitary!(st, mat, op.qubit, op.target_qubit; name=op.name, ckw...)
            else
                throw(ArgumentError("unsupported $(op.q)-qubit gate $(op.name) on CAMPSState"))
            end
        else
            if op.q == 1
                _camps_apply_controlled_1q!(st, mat, op.control, op.qubit; ckw...)
            elseif op.q == 2
                _camps_apply_controlled_2q!(st, mat, op.control, op.qubit, op.target_qubit; ckw...)
            else
                throw(ArgumentError("unsupported controlled $(op.q)-qubit gate $(op.name) on CAMPSState"))
            end
        end
    end

    noise isa NoiseModel && _camps_apply_noise!(st, op, noise; ckw...)
    return st, mid_measurements
end

function apply(state::CAMPSState, op::QuantumOps;
               noise::Union{NoiseModel,Bool}=false,
               track_measurements::Bool=false,
               kwargs...)
    _unsupported_keyword_check(kwargs, (:cutoff, :maxdim, :disentangle, :nsweeps, :pars))
    ckw = _extract_camps_kwargs(kwargs)
    pars = get(kwargs, :pars, nothing)
    st = copy(state)
    st, mid_measurements = _camps_apply_op!(st, op; noise=noise,
                                            track_measurements=track_measurements,
                                            pars=pars, ckw...)
    return track_measurements ? (st, mid_measurements) : st
end

apply(state::CAMPSState, op::Tuple; kwargs...) = apply(state, Op(op...); kwargs...)

function apply(state::CAMPSState, vector_of_ops::Union{_OpList,AbstractVector{Any}};
               noise::Union{NoiseModel,Bool}=false,
               track_measurements::Bool=false,
               kwargs...)
    _unsupported_keyword_check(kwargs, (:cutoff, :maxdim, :disentangle, :nsweeps, :pars))
    ckw = _extract_camps_kwargs(kwargs)
    pars = get(kwargs, :pars, nothing)
    st = copy(state)
    mid_measurements = Int[]
    for item in vector_of_ops
        st, new_vals = _camps_apply_op!(st, _as_op(item); noise=noise,
                                        track_measurements=track_measurements,
                                        pars=pars, ckw...)
        track_measurements && append!(mid_measurements, new_vals)
    end
    return track_measurements ? (st, mid_measurements) : st
end

"""
    camps(ops; N=get_N(ops), noise=false, cutoff=1e-12, maxdim=nothing,
          disentangle=true, nsweeps=2) -> CAMPSState

Evolve the `N`-qubit zero state `|0…0⟩` through `ops` using the
Clifford-Augmented Matrix Product State (`CAMPSState`) backend.
"""
function camps(ops::Union{_OpList,AbstractVector{Any}};
               N::Int=-1,
               noise::Union{NoiseModel,Bool}=false,
               kwargs...)
    op_list = _as_ops(ops)
    ops_n = get_N(op_list)
    N = N == -1 ? ops_n : N
    N > 0 || throw(ArgumentError("N must be positive; supply N explicitly for an empty operation list"))
    N >= ops_n || throw(ArgumentError("N must include every operated qubit"))
    return apply(CAMPSState(N), op_list; noise=noise, kwargs...)
end

# =============================================================================
# Diagnostics, Expectations, Sampling, Conversion & Fidelity
# =============================================================================

la.norm(st::CAMPSState) = la.norm(st.mps)
la.normalize(st::CAMPSState) = CAMPSState(copy(st.tableau), la.normalize(st.mps))
maxlinkdim(st::CAMPSState) = length(st.mps) <= 1 ? 1 : it.maxlinkdim(st.mps)

entanglement_entropy(st::CAMPSState, b::Int; spectrum_bool::Bool=false) =
    entanglement_entropy(st.mps, b; spectrum_bool=spectrum_bool)
entanglement_entropy(st::CAMPSState; spectrum_bool::Bool=false) =
    entanglement_entropy(st.mps; spectrum_bool=spectrum_bool)

function _camps_expect_pauli(st::CAMPSState, p::_PauliString)
    p_tilde = _tableau_pullback(st.tableau, p)
    pauli_ops = _pauli_to_ops(p_tilde)
    isempty(pauli_ops) && return Float64(p_tilde.phase)
    return Float64(p_tilde.phase) * real(it.inner(st.mps, _camps_apply_pauli_ops_mps(st.mps, pauli_ops)))
end

function expect(st::CAMPSState, op_str::String, qubit::Int)
    n = get_N(st)
    1 <= qubit <= n || throw(ArgumentError("qubit index $qubit out of range 1:$n"))
    up = uppercase(strip(op_str))
    up == "I" && return 1.0
    up == "X" && return _camps_expect_pauli(st, _pauli_single(n, qubit, :X))
    up == "Y" && return _camps_expect_pauli(st, _pauli_single(n, qubit, :Y))
    up == "Z" && return _camps_expect_pauli(st, _pauli_single(n, qubit, :Z))
    mat = gates(op_str)
    size(mat) == (2, 2) || throw(ArgumentError("expected a single-qubit operator, got `$op_str`"))
    total = 0.0
    for (coeff, P) in _matrix_pauli_expansion(mat, n, (qubit,))
        total += real(coeff) * _camps_expect_pauli(st, P)
    end
    return total
end

function expect(st::CAMPSState, op_str::String)
    n = get_N(st)
    if occursin(',', op_str)
        parts = strip.(split(op_str, ','))
        length(parts) == n || throw(DimensionMismatch("expected $n comma-separated operators, got $(length(parts))"))
        return correlation(st, op_str, collect(1:n))
    end
    return [expect(st, op_str, q) for q in 1:n]
end

function expect(st::CAMPSState, op::Op)
    n = get_N(st)
    op.mat isa AbstractMatrix || throw(ArgumentError("expect requires a bound matrix Op"))
    mat, qubits = if op.control == -2 && op.q == 1
        (op.mat, (op.qubit,))
    elseif op.control == -2 && op.q == 2
        (op.mat, (op.qubit, op.target_qubit))
    elseif op.control > 0 && op.q == 1
        (kron(gate.P0, Matrix{ComplexF64}(la.I, 2, 2)) + kron(gate.P1, Matrix{ComplexF64}(op.mat)),
         (op.control, op.qubit))
    elseif op.control > 0 && op.q == 2
        (kron(gate.P0, Matrix{ComplexF64}(la.I, 4, 4)) + kron(gate.P1, Matrix{ComplexF64}(op.mat)),
         (op.control, op.qubit, op.target_qubit))
    else
        throw(ArgumentError("unsupported Op in expect(::CAMPSState, ::Op)"))
    end
    total = 0.0
    for (coeff, P) in _matrix_pauli_expansion(mat, n, qubits)
        total += real(coeff) * _camps_expect_pauli(st, P)
    end
    return total
end

function expect(st::CAMPSState, matrix::AbstractMatrix)
    vec = to_state(st)
    return real(vec' * matrix * vec)
end

function correlation(st::CAMPSState, names::String, qubits::Vector)
    n = get_N(st)
    operators = strip.(split(names, ','))
    length(operators) == length(qubits) || throw(DimensionMismatch("one operator is required per qubit"))
    all(q -> q isa Integer && 1 <= q <= n, qubits) || throw(ArgumentError("qubit indices must lie in 1:$n"))

    ups = uppercase.(String.(operators))
    if allunique(qubits) && all(u -> u in ("I", "X", "Y", "Z"), ups)
        x = falses(n)
        z = falses(n)
        for (u, q) in zip(ups, qubits)
            (u == "X" || u == "Y") && (x[q] = true)
            (u == "Z" || u == "Y") && (z[q] = true)
        end
        return _camps_expect_pauli(st, _PauliString(Int8(1), x, z))
    end

    terms = Tuple{ComplexF64,_PauliString}[(1.0 + 0.0im, _PauliString(Int8(1), falses(n), falses(n)))]
    for (op_name, q) in zip(operators, qubits)
        mat = gates(String(op_name))
        size(mat) == (2, 2) || throw(ArgumentError("correlation expects single-qubit operators, got `$op_name`"))
        local_terms = _matrix_pauli_expansion(mat, n, (Int(q),))
        next_terms = Tuple{ComplexF64,_PauliString}[]
        for (c1, p1) in terms, (c2, p2) in local_terms
            ipow, p_prod = _pauli_mul_raw(p1, p2)
            c_prod = c1 * c2 * (ipow == 1 ? im : 1.0)
            abs(c_prod) > 1e-14 && push!(next_terms, (c_prod, p_prod))
        end
        terms = next_terms
    end

    total = 0.0 + 0.0im
    for (c, p) in terms
        total += c * _camps_expect_pauli(st, p)
    end
    return real(total)
end

correlation(st::CAMPSState, qubits::Vector) = correlation(st, join(fill("Z", length(qubits)), ','), qubits)

function _camps_sample_stabilizer_shot(base_pz::Vector{_PauliString})
    n = length(base_pz)
    pz = [copy(p) for p in base_pz]
    bits = Vector{Int}(undef, n)

    for j in 1:n
        p = pz[j]
        pivot = findfirst(p.x)
        if pivot === nothing
            bits[j] = p.phase == 1 ? 0 : 1
        else
            if p.z[pivot]
                _pauli_conj_gate!(p, "SD", pivot)
                for k in (j + 1):n
                    _pauli_conj_gate!(pz[k], "SD", pivot)
                end
            end
            for a in 1:n
                a == pivot && continue
                xa, za = p.x[a], p.z[a]
                if xa || za
                    gname = (xa && za) ? "CY" : (xa ? "CX" : "CZ")
                    _pauli_conj_gate!(p, gname, pivot, a)
                    for k in (j + 1):n
                        _pauli_conj_gate!(pz[k], gname, pivot, a)
                    end
                end
            end
            b = rand(Bool) ? 1 : 0
            bits[j] = b
            eig = (1 - 2 * b) * Int(p.phase)
            if eig == -1
                for k in (j + 1):n
                    _pauli_conj_gate!(pz[k], "Z", pivot)
                end
            end
            for k in (j + 1):n
                _pauli_conj_gate!(pz[k], "H", pivot)
            end
        end
    end
    return bits
end

function sample_bit(state::CAMPSState, shots::Int=1; basis::AbstractString="Z", cutoff::Real=1e-12)
    shots >= 0 || throw(ArgumentError("shots must be nonnegative"))
    shots == 0 && return Vector{Int}[]
    n = get_N(state)
    up_basis = uppercase(String(basis))
    st = copy(state)
    if up_basis == "X"
        for q in 1:n
            _tableau_left_gate!(st.tableau, "H", q)
        end
    elseif up_basis != "Z"
        throw(ArgumentError("basis must be Z or X"))
    end

    z_exps = real.(it.expect(st.mps, "Z"))
    if all(z -> z > 1.0 - 1e-11, z_exps)
        return [_camps_sample_stabilizer_shot(st.tableau.pz) for _ in 1:shots]
    end
    if n <= 10 && shots >= max(256, 1 << n)
        return int2bin.(sample(to_state(st), shots), n)
    end

    results = Vector{Vector{Int}}(undef, shots)
    for s in 1:shots
        shot = copy(st)
        bits = Vector{Int}(undef, n)
        for j in 1:n
            bits[j] = _camps_born_measure_pauli!(shot, _pauli_single(n, j, :Z);
                                                 cutoff=cutoff, disentangle=true, nsweeps=1)
        end
        results[s] = bits
    end
    return results
end

function sample(state::CAMPSState, shots::Int=1)
    shots >= 0 || throw(ArgumentError("shots must be nonnegative"))
    shots == 0 && return Int[]
    n = get_N(state)
    if n <= 10 && shots >= max(256, 1 << n)
        return sample(to_state(state), shots)
    end
    return bin2int.(sample_bit(state, shots))
end

sample_state(state::CAMPSState, shots::Int) =
    get_probs_from_sample(sample(state, shots), get_N(state))

function sample_exact(state::CAMPSState; max_qubits::Int=16)
    n = get_N(state)
    n <= max_qubits ||
        throw(ArgumentError("exact CAMPS probabilities require 2^N outcomes; use measure(state, shots), or explicitly raise max_qubits"))
    return collect(0:(1 << n) - 1), Vector(abs2.(to_state(state)))
end

function measure(state::CAMPSState, number_of_experiment::Int=-1; label::String="state to measurement")
    number_of_experiment == -1 || number_of_experiment > 0 ||
        throw(ArgumentError("shots must be positive, or -1 for exact probabilities"))
    N = get_N(state)
    bitstr, probabilities = number_of_experiment == -1 ? sample_exact(state) : sample_state(state, number_of_experiment)
    return _measurement_from_probs(bitstr, probabilities, N, number_of_experiment, "0", label)
end

function prob(state::CAMPSState, shots::Int, select_qubit::Int)
    shots > 0 || throw(ArgumentError("shots must be positive"))
    1 <= select_qubit <= get_N(state) || throw(ArgumentError("invalid selected qubit"))
    samples = sample_bit(state, shots)
    P1 = sum(b[select_qubit] for b in samples) / shots
    return 1.0 - P1, P1
end

"""
    to_state(state::CAMPSState)

Materialize `|Ψ⟩ = C |φ⟩` as a sparse `2^N` statevector (with qubit 1 the most
significant bit), up to a single global phase.
"""
function to_state(state::CAMPSState)
    vec = to_state(state.mps)
    _tableau_is_identity(state.tableau) && return vec
    return apply(vec, clifford_ops(state.tableau))
end

"""
    to_rho(state::CAMPSState)

Materialize the exact `2^N × 2^N` pure-state density matrix `|Ψ⟩⟨Ψ|`.
"""
function to_rho(state::CAMPSState)
    vec = to_state(state)
    return vec * vec'
end

"""
    to_MPS(state::CAMPSState; kwargs...)

Convert a `CAMPSState` into a standard `ITensorMPS.MPS` representing `C |φ⟩`
(up to a single global phase).
"""
function to_MPS(state::CAMPSState; kwargs...)
    psi = copy(state.mps)
    _tableau_is_identity(state.tableau) && return psi
    return apply(psi, clifford_ops(state.tableau); kwargs...)
end

function fidelity(a::CAMPSState, b::CAMPSState)
    get_N(a) == get_N(b) || throw(DimensionMismatch("states must have the same number of qubits"))
    if a.tableau == b.tableau
        return fidelity(a.mps, b.mps)
    elseif get_N(a) <= 16
        return fidelity(to_state(a), to_state(b))
    else
        rel = _tableau_relative(a.tableau, b.tableau)
        moved = apply(copy(b.mps), clifford_ops(rel); cutoff=1e-12)
        return fidelity(a.mps, moved)
    end
end

fidelity(a::CAMPSState, b::AbstractVector) = fidelity(to_state(a), b)
fidelity(a::AbstractVector, b::CAMPSState) = fidelity(a, to_state(b))

function fidelity(a::CAMPSState, b::it.MPS)
    get_N(a) == get_N(b) || throw(DimensionMismatch("states must have the same number of qubits"))
    return get_N(a) <= 16 ? fidelity(to_state(a), to_state(b)) : fidelity(to_MPS(a; cutoff=1e-12), b)
end

fidelity(a::it.MPS, b::CAMPSState) = fidelity(b, a)

# =============================================================================
# CAMPS QEC Helpers (used by `StabilizerCode` and `qec_round`)
# =============================================================================

function _qec_append_ancillas(st::CAMPSState, m::Int)
    m == 0 && return copy(st)
    m > 0 || throw(ArgumentError("number of ancillas must be nonnegative"))
    n = get_N(st)
    N = n + m
    pad = falses(m)
    px = Vector{_PauliString}(undef, N)
    pz = Vector{_PauliString}(undef, N)
    for j in 1:n
        px[j] = _PauliString(st.tableau.px[j].phase, vcat(st.tableau.px[j].x, pad), vcat(st.tableau.px[j].z, pad))
        pz[j] = _PauliString(st.tableau.pz[j].phase, vcat(st.tableau.pz[j].x, pad), vcat(st.tableau.pz[j].z, pad))
    end
    for i in 1:m
        px[n + i] = _pauli_single(N, n + i, :X)
        pz[n + i] = _pauli_single(N, n + i, :Z)
    end
    return CAMPSState(CliffordTableau(N, px, pz), _qec_append_ancillas(st.mps, m))
end

function _permute_pauli(p::_PauliString, perm::Vector{Int})
    n = length(p.x)
    x = falses(n)
    z = falses(n)
    @inbounds for i in 1:n
        x[perm[i]] = p.x[i]
        z[perm[i]] = p.z[i]
    end
    return _PauliString(p.phase, x, z)
end

function _qec_embed_logical_camps(logical_state::CAMPSState, n::Int, logical_indices::AbstractVector)
    k = get_N(logical_state)
    ext = _qec_append_ancillas(logical_state, n - k)
    ancillas = setdiff(1:n, logical_indices)
    perm = vcat(Int.(logical_indices), ancillas)
    px_new = Vector{_PauliString}(undef, n)
    pz_new = Vector{_PauliString}(undef, n)
    for old_i in 1:n
        px_new[perm[old_i]] = _permute_pauli(ext.tableau.px[old_i], perm)
        pz_new[perm[old_i]] = _permute_pauli(ext.tableau.pz[old_i], perm)
    end
    mps_new = it.movesites(ext.mps, collect(1:k) .=> Int.(logical_indices); cutoff=1e-14)
    return CAMPSState(CliffordTableau(n, px_new, pz_new), mps_new)
end
