# Stabilizer-code representation, standard form, encoding/syndrome circuits,
# logical gate compilation, QEC state preparation, and qubit reduction.

function stabilizers_to_generator(stabilizers::Vector)
    isempty(stabilizers) && throw(ArgumentError("at least one stabilizer is required"))
    rows = [strip.(split(strip(s), ",")) for s in stabilizers]
    num_qubits = length(first(rows))
    num_stabilizers = length(stabilizers)
    generator_matrix = zeros(Int, num_stabilizers, 2 * num_qubits)

    for (i, row) in enumerate(rows)
        length(row) == num_qubits || throw(ArgumentError("stabilizers must have the same number of qubits"))
        for (j, op) in enumerate(row)
            if op == "X"
                generator_matrix[i, j] = 1
            elseif op == "Z"
                generator_matrix[i, j + num_qubits] = 1
            elseif op == "Y"
                generator_matrix[i, j] = 1
                generator_matrix[i, j + num_qubits] = 1
            elseif op != "I"
                throw(ArgumentError("stabilizers must contain only I, X, Y, or Z; got `$op`"))
            end
        end
    end
    return generator_matrix
end

"""
    get_standard_form(G::AbstractMatrix)

Reduce a binary `m × 2n` commuting stabilizer check matrix `G` to Gottesman
standard form. Return `(G_standard, permute_matrix_inv, permute_vector_inv, logical_indices)`.
"""
function get_standard_form(G::AbstractMatrix)
    iseven(size(G, 2)) || throw(ArgumentError("a binary stabilizer matrix must have 2n columns"))
    all(x -> x == 0 || x == 1, G) || throw(ArgumentError("the stabilizer matrix must be binary"))
    G = Int.(G)
    n, m = size(G, 2) ÷ 2, size(G, 1)
    m <= n || throw(ArgumentError("there cannot be more independent stabilizers than qubits"))
    all(iszero, mod.(G[:, 1:n] * G[:, (n + 1):end]' + G[:, (n + 1):end] * G[:, 1:n]', 2)) ||
        throw(ArgumentError("stabilizers must commute"))
    reduced_row_echelon(G)[2] == m || throw(ArgumentError("stabilizers must be independent"))
    k = n - m

    G1 = G[:, 1:n]
    G2 = G[:, (n + 1):end]

    generator_rref, r, generator_transform_rows, generator_transform_cols = reduced_row_echelon(G1)
    G = hcat(generator_rref, mod.(generator_transform_rows * G2 * generator_transform_cols, 2))

    A = G[1:r, (r + 1):n]
    B = G[1:r, (n + 1):(n + r)]
    C = G[1:r, (n + r + 1):end]
    D = G[(r + 1):end, (n + 1):(n + r)]
    E = G[(r + 1):end, (n + r + 1):end]

    E_rref, _, E_transform_rows, E_transform_cols = reduced_row_echelon(E)

    if n - k - r != 0
        A = mod.(A * E_transform_cols, 2)
        C = mod.(C * E_transform_cols, 2)
        D = mod.(E_transform_rows * D, 2)

        G_row_1 = hcat(Matrix{Int}(la.I, r, r), A, B, C)
        G_row_2 = hcat(zeros(Int, n - k - r, n), D, E_rref)
        G = vcat(G_row_1, G_row_2)
    end

    permute_matrix_E = Matrix{Int}(la.I, n, n)
    len_E = size(E_transform_cols, 1)
    permute_matrix_E[(n - len_E + 1):n, (n - len_E + 1):n] .= E_transform_cols
    permute_matrix_inv = Matrix{Int}(permute_matrix_E' * generator_transform_cols')

    r == rank_of_rref(G) || error("internal error: standard-form rank mismatch")

    permute_vector_inv = Int[findfirst(==(1), permute_matrix_inv[i, :]) for i in 1:n]
    logical_indices = Int[permute_vector_inv[n - k + i] for i in 1:k]
    return G, permute_matrix_inv, permute_vector_inv, logical_indices
end

function _extract_blocks(G_standard_form::AbstractMatrix, r::Int)
    n, m = size(G_standard_form, 2) ÷ 2, size(G_standard_form, 1)
    k = n - m

    id  = G_standard_form[1:r, 1:r]
    A1  = G_standard_form[1:r, (r + 1):(n - k)]
    A2  = G_standard_form[1:r, (n - k + 1):n]
    B   = G_standard_form[1:r, (n + 1):(n + r)]
    C1  = G_standard_form[1:r, (n + r + 1):(2n - k)]
    C2  = G_standard_form[1:r, (2n - k + 1):(2n)]
    D   = G_standard_form[(r + 1):m, (n + 1):(n + r)]
    id2 = G_standard_form[(r + 1):m, (n + r + 1):(2n - k)]
    E   = G_standard_form[(r + 1):m, (2n - k + 1):(2n)]

    (la.one(id) ≈ id && la.one(id2) ≈ id2) || error("internal error: invalid stabilizer standard form")
    return id, A1, A2, B, C1, C2, D, E
end

function logical_vec_2_ops(logical_vec::AbstractVector)
    n = length(logical_vec) ÷ 2
    ops = Any[]
    for i in 1:n
        x, z = mod(logical_vec[i], 2), mod(logical_vec[i + n], 2)
        if x == 1 || z == 1
            push!(ops, (x == 1 ? (z == 1 ? "Y" : "X") : "Z", i))
        end
    end
    return ops
end

"""
    get_XZ_logicals(G_standard::AbstractMatrix, permute_matrix_inv::AbstractMatrix)
"""
get_XZ_logicals(G_standard::AbstractMatrix, permute_matrix_inv::AbstractMatrix) =
    get_XZ_logicals!(G_standard, permute_matrix_inv, Dict{Any,Any}())

"""
    get_XZ_logicals!(G_standard::AbstractMatrix, permute_matrix_inv::AbstractMatrix, logical_XZ_ops::Dict)
"""
function get_XZ_logicals!(G_standard::AbstractMatrix, permute_matrix_inv::AbstractMatrix, logical_XZ_ops::Dict)
    r = rank_of_rref(G_standard)
    n, m = size(G_standard, 2) ÷ 2, size(G_standard, 1)
    k = n - m
    _, _, A2, _, C1, C2, _, E = _extract_blocks(G_standard, r)

    U0 = zeros(Int, k, r)
    U2 = Matrix{Int}(E')
    U3 = Matrix{Int}(la.I, k, k)
    V1 = (E' * C1') + C2'
    U1 = zeros(Int, k, m - r)
    V3 = zeros(Int, k, k)

    X_vecs = hcat(U0, U2, U3, V1, U1, V3)
    Z_vecs = hcat(zeros(Int, k, n), A2', U1, Matrix{Int}(la.I, k, k))

    ip = permute_matrix_inv
    Xvecs = Int.(mod.(hcat(X_vecs[:, 1:n] * ip, X_vecs[:, (n + 1):end] * ip), 2))
    Zvecs = Int.(mod.(hcat(Z_vecs[:, 1:n] * ip, Z_vecs[:, (n + 1):end] * ip), 2))

    for ki in 1:k
        logical_XZ_ops["Z", ki] = logical_vec_2_ops(Zvecs[ki, :])
        logical_XZ_ops["X", ki] = logical_vec_2_ops(Xvecs[ki, :])
    end
    return logical_XZ_ops, sa.sparse(Xvecs), sa.sparse(Zvecs)
end

"""
    encoding_circuit_from_generator(generator_standard, Xvecs, permute_vector_inv)
"""
function encoding_circuit_from_generator(generator_standard::AbstractMatrix,
                                         Xvecs::AbstractMatrix,
                                         permute_vector_inv::AbstractVector)
    m, n = size(generator_standard, 1), size(generator_standard, 2) ÷ 2
    r = rank_of_rref(generator_standard)
    k = n - m
    encoding_circuit = Op[]

    for i in 1:k
        control_qubit = permute_vector_inv[n - k + i]
        for j in 1:n
            if control_qubit != j && Xvecs[i, j] == 1
                push!(encoding_circuit, Op("CX", control_qubit, j))
            end
        end
    end

    for i in 1:r
        control_qubit = permute_vector_inv[i]
        push!(encoding_circuit, Op("H", control_qubit))
        generator_standard[i, i + n] != 0 && push!(encoding_circuit, Op("S", control_qubit))
        for j in 1:n
            i == j && continue
            gx = generator_standard[i, j] == 1
            gz = generator_standard[i, j + n] == 1
            if gx && gz
                push!(encoding_circuit, Op("CY", control_qubit, permute_vector_inv[j]))
            elseif gx
                push!(encoding_circuit, Op("CX", control_qubit, permute_vector_inv[j]))
            elseif gz
                push!(encoding_circuit, Op("CZ", control_qubit, permute_vector_inv[j]))
            end
        end
    end
    return encoding_circuit
end

"""
    get_ops_syndrome(generator::AbstractMatrix)

Measure each +1 Pauli generator with one ancilla appended after the data qubits.
The measurement bit is zero for eigenvalue +1 and one for eigenvalue -1.
"""
function get_ops_syndrome(generator_standard::AbstractMatrix)
    m, n = size(generator_standard, 1), size(generator_standard, 2) ÷ 2
    syndrome_circuit = Op[]
    for i in 1:m
        push!(syndrome_circuit, Op("H", n + i))
    end
    for i in 1:m, j in 1:n
        gx = generator_standard[i, j] == 1
        gz = generator_standard[i, j + n] == 1
        if gx && gz
            push!(syndrome_circuit, Op("CY", n + i, j))
        elseif gx
            push!(syndrome_circuit, Op("CX", n + i, j))
        elseif gz
            push!(syndrome_circuit, Op("CZ", n + i, j))
        end
    end
    for i in 1:m
        push!(syndrome_circuit, Op("H", n + i))
    end
    for i in 1:m
        push!(syndrome_circuit, Op("MZ", n + i))
    end
    return syndrome_circuit
end

"""
    identify_error(syndrome::AbstractVector, generator_standard::AbstractMatrix)

Return a single-qubit Pauli with this syndrome, or an identity for zero syndrome.
"""
function identify_error(syndrome::AbstractVector, generator_standard::AbstractMatrix)
    length(syndrome) == size(generator_standard, 1) ||
        throw(DimensionMismatch("syndrome length: expected $(size(generator_standard, 1)), got $(length(syndrome))"))
    all(x -> x == 0 || x == 1, syndrome) || throw(ArgumentError("syndrome values must be zero or one"))
    all(iszero, syndrome) && return Op("I", 1; noisy=false)

    n = size(generator_standard, 2) ÷ 2
    for qubit in 1:n
        for (error_op, x, z) in (("X", 1, 0), ("Z", 0, 1), ("Y", 1, 1))
            if all(i -> mod(x * generator_standard[i, n + qubit] + z * generator_standard[i, qubit], 2) == syndrome[i],
                   eachindex(syndrome))
                return Op(error_op, qubit)
            end
        end
    end
    return "No single-qubit error matches this syndrome"
end

function _qec_recovery(syndrome::AbstractVector, generator::AbstractMatrix, decoder)
    decoder === nothing && return identify_error(syndrome, generator)
    length(syndrome) == size(generator, 1) ||
        throw(DimensionMismatch("syndrome length must match the number of stabilizers"))
    all(x -> x == 0 || x == 1, syndrome) || throw(ArgumentError("syndrome values must be zero or one"))
    recovery = decoder(copy(syndrome))
    ops = recovery isa Op ? [recovery] : recovery
    ops isa AbstractVector || throw(ArgumentError("a decoder must return an Op or a vector of Pauli Ops"))
    n = size(generator, 2) ÷ 2
    predicted = zeros(Int, size(generator, 1))
    for op in ops
        (op isa Op && op.q == 1 && op.control < 0 && 1 <= op.qubit <= n &&
         op.name in ("I", "X", "Y", "Z") && op.mat ≈ gates(op.name)) ||
            throw(ArgumentError("decoder recovery must contain single-qubit I, X, Y, or Z operations on the data qubits"))
        op.name in ("X", "Y") && (predicted .+= @view generator[:, n + op.qubit])
        op.name in ("Z", "Y") && (predicted .+= @view generator[:, op.qubit])
    end
    mod.(predicted, 2) == syndrome || throw(ArgumentError("decoder recovery does not match the measured syndrome"))
    return recovery
end

# =============================================================================
# Logical-to-physical compilation & Clifford Pauli conjugation
# =============================================================================

_physical_op_list(op::QuantumOps) = QuantumOps[op]
_physical_op_list(ops::AbstractVector) = QuantumOps[x isa QuantumOps ? x : Op(x...) for x in ops]

physical_ops(name::String, logical_qubit::Int, logicals::Dict) =
    _physical_op_list(logicals[name, logical_qubit])
physical_ops(name::String, logical_qubit::Int, target_qubit::Int, logicals::Dict) =
    _physical_op_list(logicals[name, logical_qubit, target_qubit])

function _qec_validate_logical_op(op::Op)
    op.control == -2 || throw(ArgumentError("provide an explicit logical gate mapping for controlled operations"))
    op.q in (1, 2) || throw(ArgumentError("logical Op mappings support one or two logical qubits"))
    name = _clean_name(op.name)
    if haskey(gate, Symbol(uppercase(strip(op.name)))) || haskey(_parameterized_gates, name)
        (op.mat isa AbstractMatrix && isapprox(op.mat, gates(op.name); atol=1e-12, rtol=1e-12)) ||
            throw(ArgumentError("logical operation $(op.name) must use its built-in matrix; give custom logical gates a distinct name"))
    end
    return nothing
end

function physical_ops(op::QuantumOps, logicals::Dict)
    if op isa OpF
        vals = logicals[op]
    elseif op isa Op
        _qec_validate_logical_op(op)
        vals = op.q == 1 ? logicals[op.name, op.qubit] : logicals[op.name, op.qubit, op.target_qubit]
    else
        throw(ArgumentError("logical compilation requires an Op or explicitly mapped OpF"))
    end
    return vals isa QuantumOps ? vals : _physical_op_list(vals)
end

function physical_ops(ops::Vector{<:QuantumOps}, logicals::Dict)
    list_of_ops = QuantumOps[]
    for op in ops
        mapped = physical_ops(op, logicals)
        mapped isa QuantumOps ? push!(list_of_ops, mapped) : append!(list_of_ops, mapped)
    end
    return list_of_ops
end

function _qec_conjugate_gate!(v, name::AbstractString, q::Int, t::Int=-1)
    n = length(v) ÷ 2
    x, z = v[q], v[n + q]
    if name == "H"
        v[q], v[n + q] = z, x
        return x * z == 1 ? -1 : 1
    elseif name == "S" || name == "SD"
        v[n + q] = xor(z, x)
        return x * (name == "S" ? z : 1 - z) == 1 ? -1 : 1
    elseif name == "CX" || name == "CNOT"
        xt, zt = v[t], v[n + t]
        sign = x * zt * xor(xor(xt, z), 1) == 1 ? -1 : 1
        v[t], v[n + q] = xor(xt, x), xor(z, zt)
        return sign
    elseif name == "CZ"
        return _qec_conjugate_gate!(v, "H", t) *
               _qec_conjugate_gate!(v, "CX", q, t) *
               _qec_conjugate_gate!(v, "H", t)
    elseif name == "CY"
        return _qec_conjugate_gate!(v, "SD", t) *
               _qec_conjugate_gate!(v, "CX", q, t) *
               _qec_conjugate_gate!(v, "S", t)
    elseif name in ("I", "X", "Y", "Z")
        anticommutes = name == "X" ? z : name == "Z" ? x : name == "Y" ? xor(x, z) : 0
        return anticommutes == 1 ? -1 : 1
    end
    throw(ArgumentError("unsupported encoding Clifford gate: $name"))
end

function _qec_conjugate_pauli(v, ops; inverse::Bool=false)
    result = Int.(v)
    sign = 1
    for op in (inverse ? Iterators.reverse(ops) : ops)
        name = inverse && op.name == "S" ? "SD" : op.name
        sign *= _qec_conjugate_gate!(result, name, op.qubit, op.target_qubit)
    end
    return result, sign
end

function _qec_fix_encoding_signs(ops::Vector{Op}, generator::Matrix{Int}, logical_indices::Vector{Int})
    m, n = size(generator, 1), size(generator, 2) ÷ 2
    ancillas = setdiff(1:n, logical_indices)
    checks = zeros(Int, m, m)
    signs = zeros(Int, m)
    for row in 1:m
        decoded, sign = _qec_conjugate_pauli(generator[row, :], ops; inverse=true)
        (all(iszero, decoded[1:n]) && all(iszero, decoded[n .+ logical_indices])) ||
            error("encoding circuit does not map the stabilizers to ancilla Z operators")
        checks[row, :] = decoded[n .+ ancillas]
        signs[row] = sign == -1
    end
    _, rank, rows, cols = reduced_row_echelon(checks)
    rank == m || error("encoding circuit has dependent ancilla checks")
    bits = mod.(cols * rows * signs, 2)
    preparation = Op[Op("X", ancillas[i]) for i in 1:m if bits[i] == 1]
    return vcat(preparation, ops)
end

_qec_append_ancillas(state::AbstractVector, m::Int) = kron(state, zero_state(m))
function _qec_append_ancillas(rho::AbstractMatrix, m::Int)
    ancillas = zero_state(m)
    return kron(rho, ancillas * ancillas')
end
function _qec_append_ancillas(psi::it.MPS, m::Int)
    return it.MPS(vcat(collect(deepcopy(psi)), collect(zero_state(N_MPS(m)))))
end

# Shared ideal stabilizer-sector projector for density matrices (used by `code.correct` and `qec_round`).
function _qec_project_density_sectors(stabilizers::Vector{String}, n::Int, rho::AbstractMatrix, trace_rho::Real)
    sectors = Tuple{AbstractMatrix,Vector{Int}}[(sa.sparse(rho), Int[])]
    identity = sa.sparse(1.0 * la.I, 1 << n, 1 << n)
    for stabilizer in stabilizers
        S = string_to_matrix(stabilizer)
        next_sectors = typeof(sectors)()
        for (branch, bits) in sectors, bit in 0:1
            projector = (identity + (1 - 2 * bit) * S) / 2
            projected = projector * branch * projector'
            real(la.tr(projected)) > 100eps(Float64) * trace_rho || continue
            push!(next_sectors, (projected, [bits; bit]))
        end
        sectors = next_sectors
    end
    return sectors
end

# =============================================================================
# StabilizerCode (concrete fields + zero-allocation property proxies)
# =============================================================================

"""
    StabilizerCode(stabilizers::Union{Vector{String},String}, logicals::Dict=Dict(); d=-1)

Construct a stabilizer code from independent commuting +1 Pauli generators.
Exposes `.ops`, `.apply`, `.encode`, `.decode`, `.syndrome`, and `.correct`
methods across statevector, density-matrix, MPS, and `CAMPSState` representations.
"""
struct StabilizerCode
    n::Int
    k::Int
    d::Int
    m::Int
    stabilizers::Vector{String}
    generator::Matrix{Int}
    generator_standard::Matrix{Int}
    permute_matrix_inv::Matrix{Int}
    permute_vector_inv::Vector{Int}
    logical_indices::Vector{Int}
    logicals::Dict{Any,Any}
    ops_encoding::Vector{Op}
    ops_syndrome::Vector{Op}
    info::NamedTuple{(:permute_vector, :len_logical, :logical_XZ_vecs),
                     Tuple{Vector{Int}, Int, Tuple{sa.SparseMatrixCSC{Int,Int}, sa.SparseMatrixCSC{Int,Int}}}}

    function StabilizerCode(stabilizers::Union{Vector{String},String}, logicals::Dict=Dict(); d::Int=-1)
        stab_vec = stabilizers isa String ?
            String[join(collect(line), ",") for line in split(chomp(stabilizers), '\n')] :
            String.(stabilizers)

        generator = stabilizers_to_generator(stab_vec)
        n = size(generator, 2) ÷ 2
        m = length(stab_vec)
        k = n - m

        generator_standard, permute_matrix_inv, permute_vector_inv, logical_indices = get_standard_form(generator)
        _, Xvecs, Zvecs = get_XZ_logicals(generator_standard, permute_matrix_inv)
        ops_encoding = encoding_circuit_from_generator(generator_standard, Xvecs, permute_vector_inv)
        ops_encoding = _qec_fix_encoding_signs(ops_encoding, generator, logical_indices)
        ops_syndrome = get_ops_syndrome(generator)

        owned_logicals = Dict{Any,Any}(logicals)
        for i in 1:k, name in ("I", "X", "Y", "Z")
            v = zeros(Int, 2n)
            v[logical_indices[i]] = name in ("X", "Y")
            v[n + logical_indices[i]] = name in ("Z", "Y")
            encoded, sign = _qec_conjugate_pauli(v, ops_encoding)
            rep = logical_vec_2_ops(encoded)
            sign == -1 && pushfirst!(rep, ("phase", -gate.I, 1))
            get!(owned_logicals, (name, i), rep)
            name == "X" && (Xvecs[i, :] = encoded)
            name == "Z" && (Zvecs[i, :] = encoded)
        end

        info = (
            permute_vector = Int[findfirst(==(1), permute_matrix_inv[:, i]) for i in 1:n],
            len_logical = length(owned_logicals),
            logical_XZ_vecs = (Xvecs, Zvecs),
        )
        return new(n, k, d, m, stab_vec, generator, generator_standard,
                   permute_matrix_inv, permute_vector_inv, logical_indices,
                   owned_logicals, ops_encoding, ops_syndrome, info)
    end
end

# Top-level code methods exposed through zero-allocation callable proxies.
_code_ops(code::StabilizerCode, name::String, logical_qubit::Int) =
    physical_ops(name, logical_qubit, code.logicals)
_code_ops(code::StabilizerCode, name::String, logical_qubit::Int, target_qubit::Int) =
    physical_ops(name, logical_qubit, target_qubit, code.logicals)
_code_ops(code::StabilizerCode, op::QuantumOps) = physical_ops(op, code.logicals)
_code_ops(code::StabilizerCode, ops::Vector{<:QuantumOps}) = physical_ops(ops, code.logicals)

function _code_encode(code::StabilizerCode, state_init_sym::Symbol=:zero;
                      random_op_count::Int=20, noise::Union{Bool,NoiseModel}=false, encoding::Vector=[])
    return _code_encode(code, code.n, state_init_sym; random_op_count, noise, encoding)
end

function _code_encode(code::StabilizerCode, N::Union{Int,Vector{<:its.Index}}, state_init_sym::Symbol=:zero;
                      random_op_count::Int=20, noise::Union{Bool,NoiseModel}=false, encoding::Vector=[])
    (N isa Int ? N : length(N)) == code.n || throw(DimensionMismatch("encoding requires $(code.n) physical qubits"))
    state = qec_state_prep(N, code.logical_indices, state_init_sym; random_op_count=random_op_count)[1]
    return apply(state, isempty(encoding) ? code.ops_encoding : encoding; noise=noise)
end

function _code_encode(code::StabilizerCode, logical_state::AbstractVector;
                      noise::Union{Bool,NoiseModel}=false, encoding::Vector=[])
    get_N(logical_state) == code.k || throw(DimensionMismatch("encoding requires a $(code.k)-qubit logical state"))
    state = sa.spzeros(promote_type(ComplexF64, eltype(logical_state)), 1 << code.n)
    @inbounds for basis in eachindex(logical_state)
        amp = logical_state[basis]
        iszero(amp) && continue
        physical_basis = 0
        for i in 1:code.k
            physical_basis |= (((basis - 1) >> (code.k - i)) & 1) << (code.n - code.logical_indices[i])
        end
        state[physical_basis + 1] = amp
    end
    return apply(state, isempty(encoding) ? code.ops_encoding : encoding; noise=noise)
end

function _code_encode(code::StabilizerCode, logical_rho::AbstractMatrix;
                      noise::Union{Bool,NoiseModel}=false, encoding::Vector=[])
    size(logical_rho) == (1 << code.k, 1 << code.k) ||
        throw(DimensionMismatch("encoding requires a $(code.k)-qubit logical density matrix"))
    indices = _partial_trace_offsets(fill(2, code.n), code.logical_indices) .+ 1
    rho = sa.spzeros(promote_type(ComplexF64, eltype(logical_rho)), 1 << code.n, 1 << code.n)
    rho[indices, indices] = logical_rho
    return apply(rho, isempty(encoding) ? code.ops_encoding : encoding; noise=noise)
end

function _code_encode(code::StabilizerCode, logical_state::it.MPS;
                      noise::Union{Bool,NoiseModel}=false, encoding::Vector=[])
    length(logical_state) == code.k || throw(DimensionMismatch("encoding requires a $(code.k)-qubit logical MPS"))
    state = _qec_append_ancillas(logical_state, code.n - code.k)
    state = it.movesites(state, collect(1:code.k) .=> code.logical_indices; cutoff=0.0)
    return apply(state, isempty(encoding) ? code.ops_encoding : encoding; noise=noise)
end

function _code_encode(code::StabilizerCode, logical_state::CAMPSState;
                      noise::Union{Bool,NoiseModel}=false, encoding::Vector=[], kwargs...)
    get_N(logical_state) == code.k || throw(DimensionMismatch("encoding requires a $(code.k)-qubit logical CAMPSState"))
    state = _qec_embed_logical_camps(logical_state, code.n, code.logical_indices)
    return apply(state, isempty(encoding) ? code.ops_encoding : encoding; noise=noise, kwargs...)
end

function _code_decode(code::StabilizerCode, state::AbstractVector;
                      noise::Union{Bool,NoiseModel}=false, decoding::Vector=[])
    get_N(state) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("decoding requires $(code.n) data qubits, optionally followed by $(code.m) reset ancillas"))
    state = apply(state, isempty(decoding) ? code.ops_encoding' : decoding; noise=noise)
    return reduce_and_relabel_qubits(state, code.logical_indices)
end

function _code_decode(code::StabilizerCode, rho::AbstractMatrix;
                      noise::Union{Bool,NoiseModel}=false, decoding::Vector=[])
    N = get_N(rho)
    N in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("decoding requires $(code.n) data qubits, optionally followed by $(code.m) ancillas"))
    rho = apply(rho, isempty(decoding) ? code.ops_encoding' : decoding; noise=noise)
    reduced = partial_trace(rho, fill(2, N), setdiff(1:N, code.logical_indices))
    sorted_logical = sort(code.logical_indices)
    permutation = Int[findfirst(==(q), sorted_logical) for q in code.logical_indices]
    indices = _partial_trace_offsets(fill(2, code.k), permutation) .+ 1
    return reduced[indices, indices]
end

function _code_decode(code::StabilizerCode, psi::it.MPS;
                      noise::Union{Bool,NoiseModel}=false, decoding::Vector=[])
    length(psi) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("decoding requires $(code.n) data qubits, optionally followed by $(code.m) ancillas"))
    psi = apply(psi, isempty(decoding) ? code.ops_encoding' : decoding; noise=noise)
    return reduce_and_relabel_qubits(psi, code.logical_indices)
end

function _code_decode(code::StabilizerCode, state::CAMPSState;
                      noise::Union{Bool,NoiseModel}=false, decoding::Vector=[], kwargs...)
    get_N(state) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("decoding requires $(code.n) data qubits, optionally followed by $(code.m) ancillas"))
    state = apply(state, isempty(decoding) ? code.ops_encoding' : decoding; noise=noise, kwargs...)
    return reduce_and_relabel_qubits(state, code.logical_indices)
end

function _code_syndrome(code::StabilizerCode, state_encoded::Union{AbstractVector,AbstractMatrix,it.MPS,CAMPSState};
                        noise::Union{Bool,NoiseModel}=false, decoder=nothing)
    get_N(state_encoded) == code.n || throw(DimensionMismatch("syndrome extraction requires $(code.n) data qubits"))
    state_anc = _qec_append_ancillas(state_encoded, code.m)
    state_anc, syndrome_vec = apply(state_anc, code.ops_syndrome; noise=noise, track_measurements=true)
    op_error = _qec_recovery(syndrome_vec, code.generator, decoder)
    resets = Op[Op("X", code.n + i; noisy=false) for i in 1:code.m if syndrome_vec[i] == 1]
    isempty(resets) || (state_anc = apply(state_anc, resets))
    return state_anc, syndrome_vec, op_error
end

function _code_correct(code::StabilizerCode,
                       state_encoded_ancillas::Union{AbstractVector,AbstractMatrix,it.MPS,CAMPSState},
                       syndrome_vec::AbstractVector;
                       noise::Union{Bool,NoiseModel}=false, decoder=nothing)
    if decoder === nothing && 0 < code.d <= 2
        throw(ArgumentError("a code of distance $(code.d) cannot correct an arbitrary single-qubit error"))
    end
    get_N(state_encoded_ancillas) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("correction requires $(code.n) data qubits, optionally followed by $(code.m) reset ancillas"))
    recovery = _qec_recovery(syndrome_vec, code.generator, decoder)
    recovery isa AbstractString && throw(ArgumentError(recovery))
    decoder === nothing && all(iszero, syndrome_vec) && return state_encoded_ancillas
    ops = recovery isa Op ? Op[recovery] : recovery
    return apply(state_encoded_ancillas, ops; noise=noise)
end

function _code_correct(code::StabilizerCode, state_encoded::Union{AbstractVector,it.MPS,CAMPSState};
                       noise::Union{Bool,NoiseModel}=false, decoder=nothing)
    state_anc, syndrome_vec, _ = _code_syndrome(code, state_encoded; noise=noise)
    return _code_correct(code, state_anc, syndrome_vec; noise=noise, decoder=decoder)
end

function _code_correct(code::StabilizerCode, rho::AbstractMatrix;
                       noise::Union{Bool,NoiseModel}=false, decoder=nothing)
    get_N(rho) == code.n || throw(DimensionMismatch("correction requires $(code.n) data qubits"))
    (decoder === nothing && 0 < code.d <= 2) &&
        throw(ArgumentError("a code of distance $(code.d) cannot correct an arbitrary single-qubit error"))
    recovered = zero(sa.sparse(rho))
    trace_rho = abs(la.tr(rho))
    if noise isa NoiseModel
        joint = _qec_append_ancillas(sa.sparse(rho), code.m)
        joint = apply(joint, code.ops_syndrome[1:(end - code.m)]; noise=noise)
        stride = 1 << code.m
        dim_total = 1 << (code.n + code.m)
        for outcome in 0:(stride - 1)
            indices = (outcome + 1):stride:dim_total
            branch = joint[indices, indices]
            real(la.tr(branch)) > 100eps() * trace_rho || continue
            recovered += _code_correct(code, branch, int2bin(outcome, code.m); noise=noise, decoder=decoder)
        end
    else
        for (branch, bits) in _qec_project_density_sectors(code.stabilizers, code.n, rho, trace_rho)
            recovered += _code_correct(code, branch, bits; decoder=decoder)
        end
    end
    return _qec_append_ancillas(recovered, code.m)
end

function _code_apply(code::StabilizerCode, state::Union{AbstractVector,AbstractMatrix,it.MPS,CAMPSState},
                     name::String, qubit::Int; noise::Union{Bool,NoiseModel}=false)
    1 <= qubit <= code.k || throw(ArgumentError("logical qubit must be between 1 and $(code.k)"))
    get_N(state) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("logical gates require an encoded $(code.n)-qubit state"))
    return apply(state, physical_ops(name, qubit, code.logicals); noise=noise)
end

function _code_apply(code::StabilizerCode, state::Union{AbstractVector,AbstractMatrix,it.MPS,CAMPSState},
                     name::String, logical_qubit::Int, target_qubit::Int; noise::Union{Bool,NoiseModel}=false)
    min_qt, max_qt = minmax(logical_qubit, target_qubit)
    (1 <= min_qt && max_qt <= code.k) || throw(ArgumentError("logical qubits must be between 1 and $(code.k)"))
    logical_qubit != target_qubit || throw(ArgumentError("logical qubits must differ"))
    get_N(state) in (code.n, code.n + code.m) ||
        throw(DimensionMismatch("logical gates require an encoded $(code.n)-qubit state"))
    haskey(code.logicals, (name, logical_qubit, target_qubit)) ||
        throw(ArgumentError("logical gate `$name` on qubits ($logical_qubit, $target_qubit) is not defined"))
    return apply(state, physical_ops(name, logical_qubit, target_qubit, code.logicals); noise=noise)
end

function _code_apply(code::StabilizerCode, state::Union{AbstractVector,AbstractMatrix,it.MPS,CAMPSState},
                     op::Op; noise::Union{Bool,NoiseModel}=false)
    _qec_validate_logical_op(op)
    return op.q == 1 ? _code_apply(code, state, op.name, op.qubit; noise=noise) :
                       _code_apply(code, state, op.name, op.qubit, op.target_qubit; noise=noise)
end

struct _CodeMethod{S} <: Function
    code::StabilizerCode
end
(m::_CodeMethod{:ops})(args...; kwargs...)      = _code_ops(m.code, args...; kwargs...)
(m::_CodeMethod{:apply})(args...; kwargs...)    = _code_apply(m.code, args...; kwargs...)
(m::_CodeMethod{:encode})(args...; kwargs...)   = _code_encode(m.code, args...; kwargs...)
(m::_CodeMethod{:decode})(args...; kwargs...)   = _code_decode(m.code, args...; kwargs...)
(m::_CodeMethod{:syndrome})(args...; kwargs...) = _code_syndrome(m.code, args...; kwargs...)
(m::_CodeMethod{:correct})(args...; kwargs...)  = _code_correct(m.code, args...; kwargs...)

function Base.getproperty(code::StabilizerCode, sym::Symbol)
    sym === :ops      && return _CodeMethod{:ops}(code)
    sym === :apply    && return _CodeMethod{:apply}(code)
    sym === :encode   && return _CodeMethod{:encode}(code)
    sym === :decode   && return _CodeMethod{:decode}(code)
    sym === :syndrome && return _CodeMethod{:syndrome}(code)
    sym === :correct  && return _CodeMethod{:correct}(code)
    return getfield(code, sym)
end
Base.propertynames(::StabilizerCode, private::Bool=false) = (
    :n, :k, :d, :m, :stabilizers, :generator, :generator_standard,
    :permute_matrix_inv, :permute_vector_inv, :logical_indices, :logicals,
    :ops_encoding, :ops_syndrome, :info,
    :ops, :apply, :encode, :decode, :syndrome, :correct,
)

# =============================================================================
# QECState, initial-state preparation, and qubit reduction across all backends
# =============================================================================

struct QECState
    logical::Union{AbstractVector,it.MPS}
    physical::Union{AbstractVector,it.MPS}
    encoded_state::Union{Nothing,AbstractVector,it.MPS}
    sym::Symbol
    is_mps::Bool
    dims::Vector{Int}
    ops_random::Vector{Op}
    qubit_mapping::Vector{Int}

    function QECState(
        n::Union{Int,Vector},
        logical_indices::Vector,
        state_init_sym::Union{Symbol,Vector}=:zero;
        random_op_count::Int=20,
        return_random::Bool=false,
        random_u3_count::Int=0,
        cutoff::Union{Nothing,Real}=nothing,
        encoding_circuit::Union{Nothing,AbstractVector{<:QuantumOps}}=nothing,
        qubit_mapping::AbstractVector{<:Integer}=Int[],
    )
        if return_random
            state_physical, state_logical, ops_random = qec_state_prep(
                n, logical_indices, state_init_sym;
                random_op_count, return_random=true, random_u3_count)
        else
            state_physical, state_logical = qec_state_prep(
                n, logical_indices, state_init_sym;
                random_op_count, return_random=false, random_u3_count)
            ops_random = Op[]
        end
        sym = state_init_sym isa Symbol ? state_init_sym : :unknown
        is_mps = !(n isa Int)

        if is_mps && cutoff !== nothing
            it.truncate!(state_logical; cutoff=cutoff)
            it.truncate!(state_physical; cutoff=cutoff)
        end

        final_qubit_mapping = Int.(collect(qubit_mapping))
        encoded_state = nothing
        if encoding_circuit !== nothing
            N = is_mps ? length(n) : n
            append!(final_qubit_mapping, (length(final_qubit_mapping) + 1):N)
            encoding_ops_no_swap, final_qubit_mapping = relabel_swap(collect(encoding_circuit), final_qubit_mapping)
            encoded_state = (cutoff === nothing || !is_mps) ?
                apply(deepcopy(state_physical), encoding_ops_no_swap) :
                apply(deepcopy(state_physical), encoding_ops_no_swap; cutoff=cutoff)
        end

        dims = is_mps ?
            [it.maxlinkdim(state_logical), it.maxlinkdim(state_physical)] :
            [length(state_logical), length(state_physical)]
        return new(state_logical, state_physical, encoded_state, sym, is_mps, dims, ops_random, final_qubit_mapping)
    end
end

function matchgate_ops(n::Int, depth::Int; include_z::Bool=true)
    ops = Op[]
    for layer in 1:depth
        if include_z
            for i in 1:n
                push!(ops, Op("RZ($(randn() * π))", i))
            end
        end
        start = isodd(layer) ? 1 : 2
        for i in start:2:(n - 1)
            push!(ops, Op("GIVENS($(randn() * π))", i, i + 1))
        end
    end
    return ops
end

"""
    qec_state_prep(n, logical_indices, state_init_sym=:zero;
                   random_op_count=20, return_random=false, random_u3_count=0)

Prepare the input to an encoder. Return `(physical, logical)`, where logical
qubit `i` occupies wire `logical_indices[i]` in the physical register and all
other wires start in `|0⟩`. Supply a qubit count for statevectors or a vector
of site indices for MPS. For example, `qec_state_prep(3, [3, 1], [1, 0])`
returns the physical state `|001⟩` and logical state `|10⟩`.

Pass a bit vector or choose `:zero`, `:one`, `:plus`, `:minus`, `:zero_plus`,
`:random`, or `:gaussian` (alias `:matchgate`). For product inputs,
`random_u3_count` replaces that many randomly chosen logical inputs with
random single-qubit states. Set `return_random=true` to append the generated
random operations to the return tuple.
"""
function qec_state_prep(
    n::Union{Int,Vector},
    logical_indices::Vector,
    state_init_sym::Union{Symbol,Vector}=:zero;
    random_op_count::Int=20,
    return_random::Bool=false,
    random_u3_count::Int=0,
)
    mps_bool = !(n isa Integer)
    len_k = length(logical_indices)
    N = mps_bool ? length(n) : n
    all(i -> i isa Integer && 1 <= i <= N, logical_indices) ||
        throw(ArgumentError("logical indices must lie between 1 and $N"))
    allunique(logical_indices) || throw(ArgumentError("logical indices must be unique"))
    random_op_count >= 0 || throw(ArgumentError("random_op_count must be nonnegative"))
    (0 <= random_u3_count <= len_k) || throw(ArgumentError("random_u3_count must be between 0 and $len_k"))
    if random_u3_count > 0 && state_init_sym in (:random, :gaussian, :matchgate)
        throw(ArgumentError("random_u3_count is only supported for product initial states"))
    end
    random_u3_sites = random_u3_count == 0 ? Int[] : sort!(Int.(sb.sample(1:len_k, random_u3_count; replace=false)))

    k = mps_bool ? n[1:len_k] : len_k
    state = zero_state(n)
    state_logical = zero_state(k)
    ops_random_u3 = Op[]

    if state_init_sym isa Vector
        length(state_init_sym) == len_k || throw(DimensionMismatch("provide one bit per logical qubit"))
        all(x -> x == 0 || x == 1, state_init_sym) ||
            throw(ArgumentError("a product-state vector must contain only zero and one"))
        for i in 1:len_k
            (i in random_u3_sites || state_init_sym[i] == 0) && continue
            state = Op("X", logical_indices[i]) * state
            state_logical = Op("X", i) * state_logical
        end
    elseif state_init_sym in (:zero, :zeros)
        nothing
    elseif state_init_sym in (:one, :ones)
        for i in 1:len_k
            i in random_u3_sites && continue
            state = Op("X", logical_indices[i]) * state
            state_logical = Op("X", i) * state_logical
        end
    elseif state_init_sym === :plus
        for i in 1:len_k
            i in random_u3_sites && continue
            state = Op("H", logical_indices[i]) * state
            state_logical = Op("H", i) * state_logical
        end
    elseif state_init_sym === :minus
        for i in 1:len_k
            i in random_u3_sites && continue
            state = Op("H", logical_indices[i]) * (Op("X", logical_indices[i]) * state)
            state_logical = Op("H", i) * (Op("X", i) * state_logical)
        end
    elseif state_init_sym === :zero_plus
        for i in 2:len_k
            i in random_u3_sites && continue
            state = Op("H", logical_indices[i]) * state
            state_logical = Op("H", i) * state_logical
        end
    elseif state_init_sym === :random || state_init_sym === :gaussian || state_init_sym === :matchgate
        if state_init_sym !== :random
            n_filled = len_k ÷ 2 + ((isodd(len_k) && rand(Bool)) ? 1 : 0)
            occ = n_filled == 0 ? Int[] : sb.sample(1:len_k, n_filled; replace=false)
            for i in occ
                state = Op("X", logical_indices[i]) * state
                state_logical = Op("X", i) * state_logical
            end
            ops_random = matchgate_ops(len_k, random_op_count)
        else
            ops_random = random_ops(len_k, random_op_count)
        end
        for o in ops_random
            state_logical = o * state_logical
            if o.q == 1
                state = Op(o.name, o.mat, logical_indices[o.qubit]) * state
            elseif o.q == 2
                state = Op(o.name, o.mat, logical_indices[o.qubit], logical_indices[o.target_qubit]) * state
            end
        end
        return return_random ? (state, state_logical, ops_random) : (state, state_logical)
    else
        throw(ArgumentError("invalid state name: $state_init_sym"))
    end

    for i in random_u3_sites
        theta = acos(1 - 2 * rand())
        phi = 2 * π * rand()
        op = Op("U3($(theta),$(phi),0)", i)
        push!(ops_random_u3, op)
        state_logical = op * state_logical
        state = Op(op.name, op.mat, logical_indices[i]) * state
    end
    return return_random ? (state, state_logical, ops_random_u3) : (state, state_logical)
end

# Shared validation & remapping for all `reduce_and_relabel_qubits` backends.
function _resolve_retained_qubits(n::Int, logical_indices::Vector, qubit_mapping::Vector)
    if !isempty(qubit_mapping)
        mapping = vcat(qubit_mapping, collect((length(qubit_mapping) + 1):n))
        sort(mapping) == collect(1:n) ||
            throw(ArgumentError("qubit_mapping must permute its qubits without repetition"))
        logical_indices = Int[findfirst(==(q), mapping) for q in logical_indices]
    end
    all(q -> q isa Integer && 1 <= q <= n, logical_indices) && allunique(logical_indices) ||
        throw(ArgumentError("retained qubits must be distinct valid indices"))
    return Int.(logical_indices)
end

"""
    reduce_and_relabel_qubits(state, logical_indices::Vector, qubit_mapping::Vector=Int[])

Keep the listed qubits in the requested order. Every discarded qubit must be
in |0⟩; use `partial_trace` when discarding an occupied or entangled subsystem.
Supports statevectors, MPS, and `CAMPSState`.
"""
function reduce_and_relabel_qubits(psi::AbstractVector, logical_indices::Vector, qubit_mapping::Vector=Int[])
    n = get_N(psi)
    retained = _resolve_retained_qubits(n, logical_indices, qubit_mapping)
    k = length(retained)
    shifts = Int[n - q for q in retained]

    # Bitwise index construction: zero per-basis-state allocations.
    psi_new = sa.spzeros(ComplexF64, 1 << k)
    @inbounds for j in 0:((1 << k) - 1)
        full_idx = 0
        for idx in 1:k
            bit = (j >> (k - idx)) & 1
            full_idx |= bit << shifts[idx]
        end
        val = psi[full_idx + 1]
        !iszero(val) && (psi_new[j + 1] = val)
    end
    isapprox(sum(abs2, psi_new), sum(abs2, psi); atol=1e-12, rtol=1e-10) ||
        throw(ArgumentError("discarded qubits are not in |0⟩; correct/reset them first, or use partial_trace"))
    return psi_new
end

function reduce_and_relabel_qubits(psi::it.MPS, logical_indices::Vector, qubit_mapping::Vector=Int[])
    n = length(psi)
    retained = _resolve_retained_qubits(n, logical_indices, qubit_mapping)
    k = length(retained)

    if issorted(retained)
        sites = get_M(psi)
        retained_set = Set(retained)
        tensors = its.ITensor[]
        environment = its.ITensor(1.0)
        for q in 1:n
            if q in retained_set
                push!(tensors, environment * psi[q])
                environment = its.ITensor(1.0)
            else
                environment *= psi[q] * its.state(sites[q], "0")
            end
        end
        if k == 0
            result = ComplexF64[its.scalar(environment)]
        else
            tensors[end] *= environment
            result = it.MPS(tensors)
        end
    else
        order = vcat(retained, setdiff(1:n, retained))
        reordered = it.movesites(psi, order .=> collect(1:n); cutoff=0.0)
        sites = get_M(reordered)
        environment = its.ITensor(1.0)
        for q in n:-1:(k + 1)
            environment *= reordered[q] * its.state(sites[q], "0")
        end
        tensors = [reordered[q] for q in 1:k]
        tensors[end] *= environment
        result = it.MPS(tensors)
    end
    isapprox(la.norm(result), la.norm(psi); atol=1e-12, rtol=1e-10) ||
        throw(ArgumentError("discarded qubits are not in |0⟩; correct/reset them first"))
    return result
end

function reduce_and_relabel_qubits(state::CAMPSState, logical_indices::Vector, qubit_mapping::Vector=Int[])
    n = get_N(state)
    retained = _resolve_retained_qubits(n, logical_indices, qubit_mapping)
    k = length(retained)

    discarded = setdiff(1:n, retained)
    for q in discarded
        isapprox(expect(state, "Z", q), 1.0; atol=1e-10) ||
            throw(ArgumentError("discarded qubits are not in |0⟩; correct/reset them first"))
    end

    st = copy(state)
    sites = it.siteinds(st.mps)
    locked = Set{Int}()
    for q in discarded
        function apply_both!(name::String, a::Int, b::Int=-1)
            op_t = b < 0 ? it.op(gates(name), sites[a]) : it.op(gates(name), sites[b], sites[a])
            st.mps = la.normalize(it.apply(op_t, st.mps; cutoff=1e-12))
            _tableau_right_dag_gate!(st.tableau, name, a, b)
        end

        pz = st.tableau.pz[q]
        support = Int[s for s in 1:n if !(s in locked) && (pz.x[s] || pz.z[s])]
        for s in support
            xs, zs = pz.x[s], pz.z[s]
            if xs && zs
                apply_both!("S", s)
                apply_both!("H", s)
            elseif xs
                apply_both!("H", s)
            end
        end
        pivot = first(support)
        for idx in 2:length(support)
            apply_both!("CX", support[idx], pivot)
        end
        pivot != q && apply_both!("SWAP", q, pivot)
        st.tableau.pz[q].phase == -1 && apply_both!("X", q)

        px = st.tableau.px[q]
        (px.x[q] && px.z[q]) && _tableau_right_dag_gate!(st.tableau, "SD", q)
        for a in 1:n
            a == q && continue
            xa, za = px.x[a], px.z[a]
            if xa && za
                _tableau_right_dag_gate!(st.tableau, "CY", q, a)
            elseif xa
                _tableau_right_dag_gate!(st.tableau, "CX", q, a)
            elseif za
                _tableau_right_dag_gate!(st.tableau, "CZ", q, a)
            end
        end
        st.tableau.px[q].phase == -1 && _tableau_right_dag_gate!(st.tableau, "Z", q)
        push!(locked, q)
    end

    mps_reduced = reduce_and_relabel_qubits(st.mps, retained)
    k == 0 && return mps_reduced

    px_red = Vector{_PauliString}(undef, k)
    pz_red = Vector{_PauliString}(undef, k)
    for (new_j, old_j) in enumerate(retained)
        px_old = st.tableau.px[old_j]
        pz_old = st.tableau.pz[old_j]
        px_red[new_j] = _PauliString(px_old.phase,
                                     BitVector([px_old.x[q] for q in retained]),
                                     BitVector([px_old.z[q] for q in retained]))
        pz_red[new_j] = _PauliString(pz_old.phase,
                                     BitVector([pz_old.x[q] for q in retained]),
                                     BitVector([pz_old.z[q] for q in retained]))
    end
    return CAMPSState(CliffordTableau(k, px_red, pz_red), mps_reduced)
end
