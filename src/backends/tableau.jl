# Pauli string algebra (word-level UInt64 bitwise arithmetic), Clifford tableau
# frame tracking, O(N²) symplectic Gaussian elimination (`clifford_ops`), and
# two-qubit Clifford disentangler coset tables.

mutable struct _PauliString
    phase::Int8
    x::BitVector
    z::BitVector
end

Base.copy(p::_PauliString) = _PauliString(p.phase, copy(p.x), copy(p.z))
Base.:(==)(a::_PauliString, b::_PauliString) = a.phase == b.phase && a.x == b.x && a.z == b.z

function _pauli_single(n::Int, q::Int, kind::Symbol; phase::Int=1)
    x = falses(n)
    z = falses(n)
    if kind === :X
        x[q] = true
    elseif kind === :Z
        z[q] = true
    elseif kind === :Y
        x[q] = true
        z[q] = true
    elseif kind !== :I
        throw(ArgumentError("unknown Pauli kind: $kind"))
    end
    return _PauliString(Int8(phase), x, z)
end

function _pauli_to_string(p::_PauliString)
    chars = Vector{Char}(undef, length(p.x))
    @inbounds for q in eachindex(p.x)
        xq, zq = p.x[q], p.z[q]
        chars[q] = (xq && zq) ? 'Y' : (xq ? 'X' : (zq ? 'Z' : 'I'))
    end
    return (p.phase == 1 ? "+" : "-") * String(chars)
end

# Multiply two Hermitian Pauli strings word-by-word (64 qubits per iteration):
# A * B = (i^ipow) * C with ipow ∈ {0, 1}.
function _pauli_mul_raw(a::_PauliString, b::_PauliString)
    n = length(a.x)
    x = BitVector(undef, n)
    z = BitVector(undef, n)
    axc, azc = a.x.chunks, a.z.chunks
    bxc, bzc = b.x.chunks, b.z.chunks
    xc, zc = x.chunks, z.chunks

    ipow = 0
    @inbounds for w in eachindex(axc, azc, bxc, bzc, xc, zc)
        ax = axc[w]; az = azc[w]
        bx = bxc[w]; bz = bzc[w]
        xc[w] = ax ⊻ bx
        zc[w] = az ⊻ bz
        plus_mask  = (ax & ~az & bx & bz) | (~ax & az & bx & ~bz) | (ax & az & ~bx & bz)
        minus_mask = (ax & ~az & ~bx & bz) | (~ax & az & bx & bz) | (ax & az & bx & ~bz)
        ipow += Int(count_ones(plus_mask)) - Int(count_ones(minus_mask))
    end
    ipow_mod = mod(ipow, 4)
    ph = Int(a.phase) * Int(b.phase)
    if ipow_mod == 2
        ph = -ph
        ipow_mod = 0
    elseif ipow_mod == 3
        ph = -ph
        ipow_mod = 1
    end
    return ipow_mod, _PauliString(Int8(ph), x, z)
end

# In-place multiplication `a ← a * b` for commuting Pauli strings (zero allocations).
function _pauli_mul_commuting!(a::_PauliString, b::_PauliString)
    axc, azc = a.x.chunks, a.z.chunks
    bxc, bzc = b.x.chunks, b.z.chunks
    ipow = 0
    @inbounds for w in eachindex(axc, azc, bxc, bzc)
        ax = axc[w]; az = azc[w]
        bx = bxc[w]; bz = bzc[w]
        axc[w] = ax ⊻ bx
        azc[w] = az ⊻ bz
        plus_mask  = (ax & ~az & bx & bz) | (~ax & az & bx & ~bz) | (ax & az & ~bx & bz)
        minus_mask = (ax & ~az & ~bx & bz) | (~ax & az & bx & bz) | (ax & az & bx & ~bz)
        ipow += Int(count_ones(plus_mask)) - Int(count_ones(minus_mask))
    end
    ipow_mod = mod(ipow, 4)
    (ipow_mod == 0 || ipow_mod == 2) || error("expected commuting Pauli strings")
    ph = Int(a.phase) * Int(b.phase)
    ipow_mod == 2 && (ph = -ph)
    a.phase = Int8(ph)
    return a
end

function _pauli_mul_commuting(a::_PauliString, b::_PauliString)
    ipow, c = _pauli_mul_raw(a, b)
    ipow == 0 || error("expected commuting Pauli strings")
    return c
end

# Compute (imag_sign * i) * A * B for anticommuting Hermitian Pauli strings.
function _pauli_mul_anticommuting(a::_PauliString, b::_PauliString; imag_sign::Int=1)
    ipow, c = _pauli_mul_raw(a, b)
    ipow == 1 || error("expected anticommuting Pauli strings")
    return _PauliString(Int8(-imag_sign * Int(c.phase)), c.x, c.z)
end

function _pauli_two(n::Int, q::Int, k1::Symbol, t::Int, k2::Symbol)
    return _pauli_mul_commuting!(_pauli_single(n, q, k1), _pauli_single(n, t, k2))
end

function _pauli_to_ops(p::_PauliString)
    ops = Op[]
    @inbounds for q in eachindex(p.x)
        xq, zq = p.x[q], p.z[q]
        if xq && zq
            push!(ops, Op("Y", q; noisy=false))
        elseif xq
            push!(ops, Op("X", q; noisy=false))
        elseif zq
            push!(ops, Op("Z", q; noisy=false))
        end
    end
    return ops
end

# Conjugate a Pauli string in place: P ← D P D† for elementary Clifford gate D.
function _pauli_conj_gate!(p::_PauliString, name::AbstractString, q::Int, t::Int=-1)
    u = uppercase(String(name))
    xq, zq = p.x[q], p.z[q]
    if u == "I"
        return p
    elseif u == "H"
        p.x[q], p.z[q] = zq, xq
        (xq && zq) && (p.phase = -p.phase)
    elseif u == "S"
        (xq && zq) && (p.phase = -p.phase)
        p.z[q] = zq ⊻ xq
    elseif u == "SD" || u == "SDG"
        (xq && !zq) && (p.phase = -p.phase)
        p.z[q] = zq ⊻ xq
    elseif u == "X"
        zq && (p.phase = -p.phase)
    elseif u == "Z"
        xq && (p.phase = -p.phase)
    elseif u == "Y"
        (xq ⊻ zq) && (p.phase = -p.phase)
    elseif u == "CX" || u == "CNOT"
        xt, zt = p.x[t], p.z[t]
        if xq && zt && !(xt ⊻ zq)
            p.phase = -p.phase
        end
        p.x[t] = xt ⊻ xq
        p.z[q] = zq ⊻ zt
    elseif u == "CZ"
        _pauli_conj_gate!(p, "H", t)
        _pauli_conj_gate!(p, "CX", q, t)
        _pauli_conj_gate!(p, "H", t)
    elseif u == "CY"
        _pauli_conj_gate!(p, "SD", t)
        _pauli_conj_gate!(p, "CX", q, t)
        _pauli_conj_gate!(p, "S", t)
    elseif u == "SWAP"
        p.x[q], p.x[t] = p.x[t], p.x[q]
        p.z[q], p.z[t] = p.z[t], p.z[q]
    else
        throw(ArgumentError("unsupported Clifford gate in _pauli_conj_gate!: $name"))
    end
    return p
end

# =============================================================================
# CliffordTableau
# =============================================================================

"""
    CliffordTableau(N::Int)

Represent an `N`-qubit Clifford unitary `C` (up to global phase) by tracking
its inverse-conjugated Pauli basis: `px[j] = C† Xⱼ C` and `pz[j] = C† Zⱼ C`
for `j = 1:N`. Use `clifford_ops(tableau)` to synthesize an equivalent
`Vector{Op}` of elementary Clifford gates in `O(N²)` gates.
"""
mutable struct CliffordTableau
    n::Int
    px::Vector{_PauliString}
    pz::Vector{_PauliString}
end

function CliffordTableau(n::Int)
    n > 0 || throw(ArgumentError("number of qubits must be positive"))
    return CliffordTableau(
        n,
        [_pauli_single(n, j, :X) for j in 1:n],
        [_pauli_single(n, j, :Z) for j in 1:n],
    )
end

Base.copy(tab::CliffordTableau) = CliffordTableau(tab.n, copy.(tab.px), copy.(tab.pz))
Base.:(==)(a::CliffordTableau, b::CliffordTableau) = a.n == b.n && a.px == b.px && a.pz == b.pz

Base.show(io::IO, tab::CliffordTableau) = print(io, "CliffordTableau(N=$(tab.n))")

function Base.show(io::IO, ::MIME"text/plain", tab::CliffordTableau)
    println(io, "CliffordTableau(N=$(tab.n))")
    limit = min(tab.n, 8)
    for j in 1:limit
        println(io, "  C† X_$j C = ", _pauli_to_string(tab.px[j]),
                "    C† Z_$j C = ", _pauli_to_string(tab.pz[j]))
    end
    tab.n > limit && println(io, "  ⋮ ($(tab.n - limit) more qubits)")
end

function _tableau_is_identity(tab::CliffordTableau)
    @inbounds for j in 1:tab.n
        px, pz = tab.px[j], tab.pz[j]
        (px.phase == 1 && pz.phase == 1) || return false
        for q in 1:tab.n
            expected = (q == j)
            (px.x[q] == expected && !px.z[q]) || return false
            (!pz.x[q] && pz.z[q] == expected) || return false
        end
    end
    return true
end

# Left-multiply C ← U * C by an elementary Clifford gate U.
function _tableau_left_gate!(tab::CliffordTableau, name::AbstractString, q::Int, t::Int=-1)
    u = uppercase(String(name))
    if u == "I" || u == "CI"
        return tab
    elseif u == "H"
        tab.px[q], tab.pz[q] = tab.pz[q], tab.px[q]
    elseif u == "S"
        tab.px[q] = _pauli_mul_anticommuting(tab.px[q], tab.pz[q]; imag_sign=-1)
    elseif u == "SD" || u == "SDG"
        tab.px[q] = _pauli_mul_anticommuting(tab.px[q], tab.pz[q]; imag_sign=+1)
    elseif u == "SX" || u == "XSQRT"
        tab.pz[q] = _pauli_mul_anticommuting(tab.px[q], tab.pz[q]; imag_sign=+1)
    elseif u in ("SXDG", "SXD", "XSQRTD", "XSQRTDG")
        tab.pz[q] = _pauli_mul_anticommuting(tab.px[q], tab.pz[q]; imag_sign=-1)
    elseif u == "HSP"
        _tableau_left_gate!(tab, "SD", q)
        _tableau_left_gate!(tab, "H", q)
    elseif u == "HY"
        _tableau_left_gate!(tab, "S", q)
        _tableau_left_gate!(tab, "H", q)
    elseif u == "H2"
        _tableau_left_gate!(tab, "H", q)
        _tableau_left_gate!(tab, "H", t)
    elseif u == "X"
        tab.pz[q].phase = -tab.pz[q].phase
    elseif u == "Z"
        tab.px[q].phase = -tab.px[q].phase
    elseif u == "Y"
        tab.px[q].phase = -tab.px[q].phase
        tab.pz[q].phase = -tab.pz[q].phase
    elseif u == "CX" || u == "CNOT"
        _pauli_mul_commuting!(tab.px[q], tab.px[t])
        _pauli_mul_commuting!(tab.pz[t], tab.pz[q])
    elseif u == "CZ"
        _pauli_mul_commuting!(tab.px[q], tab.pz[t])
        _pauli_mul_commuting!(tab.px[t], tab.pz[q])
    elseif u == "CY"
        _tableau_left_gate!(tab, "SD", t)
        _tableau_left_gate!(tab, "CX", q, t)
        _tableau_left_gate!(tab, "S", t)
    elseif u == "SWAP"
        tab.px[q], tab.px[t] = tab.px[t], tab.px[q]
        tab.pz[q], tab.pz[t] = tab.pz[t], tab.pz[q]
    elseif u == "ISWAP"
        _tableau_left_gate!(tab, "S", q)
        _tableau_left_gate!(tab, "S", t)
        _tableau_left_gate!(tab, "CZ", q, t)
        _tableau_left_gate!(tab, "SWAP", q, t)
    elseif u == "FSWAP"
        _tableau_left_gate!(tab, "CZ", q, t)
        _tableau_left_gate!(tab, "SWAP", q, t)
    elseif u == "ECR"
        pxq, pzq, pxt, pzt = tab.px[q], tab.pz[q], tab.px[t], tab.pz[t]
        yq = _pauli_mul_anticommuting(pxq, pzq; imag_sign=+1)
        yt = _pauli_mul_anticommuting(pxt, pzt; imag_sign=+1)
        new_pzq = _pauli_mul_commuting(yq, pzt)
        new_pxt = _pauli_mul_commuting(pxq, yt)
        new_pxt.phase = -new_pxt.phase
        new_pzt = copy(pzt)
        new_pzt.phase = -new_pzt.phase
        tab.pz[q] = new_pzq
        tab.px[t] = new_pxt
        tab.pz[t] = new_pzt
    else
        throw(ArgumentError("unsupported Clifford gate in _tableau_left_gate!: $name"))
    end
    return tab
end

function _tableau_left_pauli!(tab::CliffordTableau, p::_PauliString)
    @inbounds for j in 1:tab.n
        p.z[j] && (tab.px[j].phase = -tab.px[j].phase)
        p.x[j] && (tab.pz[j].phase = -tab.pz[j].phase)
    end
    return tab
end

function _tableau_left_pauli_phase!(tab::CliffordTableau, p::_PauliString, sign::Int)
    p_tilde = _tableau_pullback(tab, p)
    @inbounds for j in 1:tab.n
        p.z[j] && (tab.px[j] = _pauli_mul_anticommuting(p_tilde, tab.px[j]; imag_sign=sign))
        p.x[j] && (tab.pz[j] = _pauli_mul_anticommuting(p_tilde, tab.pz[j]; imag_sign=sign))
    end
    return tab
end

# Right-multiply C ← C * D† (paired with |φ⟩ ← D |φ⟩ so C|φ⟩ is invariant).
function _tableau_right_dag_gate!(tab::CliffordTableau, name::AbstractString, q::Int, t::Int=-1)
    @inbounds for j in 1:tab.n
        _pauli_conj_gate!(tab.px[j], name, q, t)
        _pauli_conj_gate!(tab.pz[j], name, q, t)
    end
    return tab
end

# Compute C† P C for any Hermitian Pauli string P using in-place accumulation.
function _tableau_pullback(tab::CliffordTableau, p::_PauliString)
    acc = _PauliString(p.phase, falses(tab.n), falses(tab.n))
    @inbounds for q in 1:tab.n
        xq, zq = p.x[q], p.z[q]
        if xq && !zq
            _pauli_mul_commuting!(acc, tab.px[q])
        elseif !xq && zq
            _pauli_mul_commuting!(acc, tab.pz[q])
        elseif xq && zq
            py = _pauli_mul_anticommuting(tab.px[q], tab.pz[q]; imag_sign=+1)
            _pauli_mul_commuting!(acc, py)
        end
    end
    return acc
end

"""
    clifford_ops(tableau::CliffordTableau) -> Vector{Op}
    clifford_ops(state::CAMPSState) -> Vector{Op}

Synthesize a sequence of elementary Clifford `Op`s (`H`, `S`, `SD`, `X`, `Y`,
`Z`, `CX`, `CZ`, `CY`, `SWAP`, all with `noisy=false`) realizing the Clifford
unitary `C` tracked by `tableau` up to a single global phase, using `O(N²)`
symplectic Gaussian elimination.
"""
function clifford_ops(tab::CliffordTableau)
    t = copy(tab)
    n = t.n
    ops = Op[]

    function emit!(name::String, q::Int, target::Int=-1)
        _tableau_right_dag_gate!(t, name, q, target)
        push!(ops, target < 0 ? Op(name, q; noisy=false) : Op(name, q, target; noisy=false))
    end

    for k in 1:n
        pz = t.pz[k]
        support = Int[q for q in k:n if pz.x[q] || pz.z[q]]
        isempty(support) && error("corrupted CliffordTableau: identity Z row at qubit $k")
        for q in support
            xq, zq = pz.x[q], pz.z[q]
            if xq && zq
                emit!("S", q)
                emit!("H", q)
            elseif xq
                emit!("H", q)
            end
        end
        pivot = first(support)
        for idx in 2:length(support)
            emit!("CX", support[idx], pivot)
        end
        pivot != k && emit!("SWAP", k, pivot)

        px = t.px[k]
        (px.x[k] && px.z[k]) && emit!("SD", k)
        for q in (k + 1):n
            xq, zq = px.x[q], px.z[q]
            if xq && zq
                emit!("CY", k, q)
            elseif xq
                emit!("CX", k, q)
            elseif zq
                emit!("CZ", k, q)
            end
        end

        neg_x = (t.px[k].phase == -1)
        neg_z = (t.pz[k].phase == -1)
        if neg_x && neg_z
            emit!("Y", k)
        elseif neg_x
            emit!("Z", k)
        elseif neg_z
            emit!("X", k)
        end
    end

    return ops
end

function _tableau_relative(tab_a::CliffordTableau, tab_b::CliffordTableau)
    tab_a.n == tab_b.n || throw(DimensionMismatch("tableaux must have the same number of qubits"))
    rel = copy(tab_b)
    for op in Iterators.reverse(clifford_ops(tab_a))
        nm = uppercase(op.name)
        inv_nm = nm == "S" ? "SD" : (nm == "SD" || nm == "SDG") ? "S" : nm
        _tableau_left_gate!(rel, inv_nm, op.qubit, op.target_qubit)
    end
    return rel
end

# =============================================================================
# 2-Qubit Clifford Disentangler Cosets (C₁^{⊗2} \ C₂ : 19 cosets)
# =============================================================================

struct _CAMPSDisentangler2Q
    gates::Vector{Tuple{String,Int,Int}}
    mat::Matrix{ComplexF64}
end

function _camps_2q_elem_mat(name::String, q::Int, t::Int=-1)
    if t < 0
        g = Matrix{ComplexF64}(gates(name))
        I2 = Matrix{ComplexF64}(la.I, 2, 2)
        return q == 1 ? kron(g, I2) : kron(I2, g)
    elseif name == "CX"
        return q == 1 ? Matrix{ComplexF64}(gate.CX) :
               Matrix{ComplexF64}(gate.SWAP * gate.CX * gate.SWAP)
    elseif name == "SWAP"
        return Matrix{ComplexF64}(gate.SWAP)
    end
    error("unexpected disentangler gate: $name")
end

function _build_camps_2q_cosets()
    c_reps = [Tuple{String,Int,Int}[], [("H", 1, -1)], [("S", 1, -1), ("H", 1, -1)]]
    t_reps = [Tuple{String,Int,Int}[], [("H", 2, -1)], [("S", 2, -1)]]
    cosets = _CAMPSDisentangler2Q[]
    function add_seq(seq::Vector{Tuple{String,Int,Int}})
        M = Matrix{ComplexF64}(la.I, 4, 4)
        for (nm, q, t) in seq
            M = _camps_2q_elem_mat(nm, q, t) * M
        end
        push!(cosets, _CAMPSDisentangler2Q(seq, M))
    end
    add_seq(Tuple{String,Int,Int}[])
    for r1 in c_reps, r2 in t_reps
        add_seq(vcat(r1, r2, [("CX", 1, 2)]))
    end
    for r1 in c_reps, r2 in t_reps
        add_seq(vcat(r1, r2, [("CX", 1, 2), ("CX", 2, 1)]))
    end
    return cosets
end

const _CAMPS_COSETS_2Q = _build_camps_2q_cosets()
