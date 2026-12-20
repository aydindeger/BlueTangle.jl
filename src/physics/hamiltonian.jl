# Sparse 1D/2D spin Hamiltonians, exact matrix-exponential evolution,
# and 1st/2nd/4th-order Trotter-Suzuki-Yoshida product formulas.

function _validate_hamiltonian_terms(terms::Vector, boundary::String)
    boundary in ("open", "periodic") || throw(ArgumentError("Boundary must be open or periodic."))
    iseven(length(terms)) || throw(ArgumentError("Hamiltonian terms must alternate coupling and operator string."))
    all(x -> x isa Number, terms[1:2:end]) || throw(ArgumentError("Hamiltonian couplings must be numbers."))
    all(x -> x isa String && !isempty(strip(x)), terms[2:2:end]) ||
        throw(ArgumentError("Hamiltonian operators must be nonempty strings."))
    return nothing
end

"""
    hamiltonian(N::Int, string_of_ops::Vector, boundary::String="open")

Construct a sparse Hamiltonian for an `N`-qubit chain. `string_of_ops` alternates
coupling constants and comma-separated operator strings. Each string is summed
over consecutive sites; for example, `[.1, "Z,Z", .5, "X"]` gives
`0.1*sum(Z_i*Z_{i+1}) + 0.5*sum(X_i)`.

With `boundary="open"`, include only strings that fit within the chain.
With `"periodic"`, start a term at every site and wrap its indices around the
chain.
"""
function hamiltonian(N::Int, string_of_ops::Vector, boundary::String="open")
    N > 0 || throw(ArgumentError("N must be positive."))
    _validate_hamiltonian_terms(string_of_ops, boundary)

    couplings = string_of_ops[1:2:end]
    ops = string_of_ops[2:2:end]
    dim = _statevector_dim(N)
    H = sa.spzeros(ComplexF64, dim, dim)

    for (coupling, op) in zip(couplings, ops)
        len_op = count(==(','), op) + 1
        if boundary == "open"
            for site in 1:(N - len_op + 1)
                H += coupling * expand_multi_op(op, collect(site:(site + len_op - 1)), N)
            end
        else
            for site in 1:N
                H += coupling * expand_multi_op(op, [mod1(i, N) for i in site:(site + len_op - 1)], N)
            end
        end
    end
    return H
end

"""
    hamiltonian(rows_cols::Union{Tuple{Int,Int},Vector{Int}}, string_of_ops::Vector, boundary::String="open")

Construct a sparse Hamiltonian on a rectangular lattice of `(rows, columns)`
qubits, numbered row by row. Multi-site strings run along both rows and columns;
single-site terms are counted once.
"""
function hamiltonian(rows_cols::Union{Tuple{Int,Int},Vector{Int}}, string_of_ops::Vector, boundary::String="open")
    length(rows_cols) == 2 && all(>(0), rows_cols) ||
        throw(ArgumentError("Lattice dimensions must be two positive integers."))
    _validate_hamiltonian_terms(string_of_ops, boundary)

    rows, cols = rows_cols
    N = rows * cols
    couplings = string_of_ops[1:2:end]
    ops = string_of_ops[2:2:end]
    dim = _statevector_dim(N)
    H = sa.spzeros(ComplexF64, dim, dim)

    for (coupling, op) in zip(couplings, ops)
        len_op = count(==(','), op) + 1

        for row in 1:rows
            if boundary == "open"
                for col in 1:(cols - len_op + 1)
                    qubits = [(row - 1) * cols + c for c in col:(col + len_op - 1)]
                    H += coupling * expand_multi_op(op, qubits, N)
                end
            else
                for col in 1:cols
                    qubits = [(row - 1) * cols + mod1(c, cols) for c in col:(col + len_op - 1)]
                    H += coupling * expand_multi_op(op, qubits, N)
                end
            end
        end

        if len_op > 1
            for col in 1:cols
                if boundary == "open"
                    for row in 1:(rows - len_op + 1)
                        qubits = [(r - 1) * cols + col for r in row:(row + len_op - 1)]
                        H += coupling * expand_multi_op(op, qubits, N)
                    end
                else
                    for row in 1:rows
                        qubits = [(mod1(r, rows) - 1) * cols + col for r in row:(row + len_op - 1)]
                        H += coupling * expand_multi_op(op, qubits, N)
                    end
                end
            end
        end
    end
    return H
end

"""
    evolve(state, H, time)

Exact evolution by `exp(-im*time*H)` for a statevector or density matrix.
This materializes the matrix exponential; use `hamiltonian_exp` for a circuit
approximation when the full Hilbert-space matrix is too large.
"""
function evolve(state::Union{AbstractVector,AbstractMatrix}, H::AbstractMatrix, time::Real)
    size(H, 1) == size(H, 2) == size(state, 1) ||
        throw(DimensionMismatch("Hamiltonian and state dimensions must agree"))
    U = exp(-im * time * Matrix(H))
    result = state isa AbstractVector ? U * state : U * state * U'
    return sa.issparse(state) ? sa.sparse(result) : result
end

"""
    trotter_ising(N, total_time, J, h; dt=0.1, order=1)

Product-formula evolution for `H = -J*sum(Z_i*Z_{i+1}) - h*sum(X_i)`.
"""
trotter_ising(N::Int, total_time::Real, J::Real, h::Real; dt=0.1, order=1) =
    hamiltonian_exp(N, total_time, [-h, "X", -J, "Z,Z"]; dt=dt, order=order)

# exp(-i*angle/2*P): rotate each nonidentity Pauli to Z, collect its parity,
# rotate the parity qubit, and undo the parity circuit and basis rotations.
function _apply_term(all_ops::Vector{QuantumOps}, terms::AbstractVector, angle::Real, qubits::Vector{Int})
    iszero(angle) && return
    active = findall(!=("I"), terms)
    if isempty(active)
        push!(all_ops, Op("global phase", cis(-angle / 2) * gate.I, first(qubits)))
        return
    end
    if length(active) == 1
        index = only(active)
        pauli = terms[index]
        matrix = pauli == "X" ? _RX(angle) : pauli == "Y" ? _RY(angle) : _RZ(angle)
        push!(all_ops, Op("R$pauli($angle)", matrix, qubits[index]))
        return
    end
    qs = qubits[active]
    rotations = Op[]
    for index in active
        terms[index] == "X" && push!(rotations, Op("H", qubits[index]))
        terms[index] == "Y" && push!(rotations, Op("HSP", qubits[index]))
    end
    append!(all_ops, rotations)
    ladder = Op[Op("CX", qs[i], qs[i + 1]) for i in 1:(length(qs) - 1)]
    append!(all_ops, ladder)
    push!(all_ops, Op("RZ($angle)", _RZ(angle), last(qs)))
    append!(all_ops, reverse(ladder))
    append!(all_ops, adjoint(rotations))
end

function _get_qubit_index(rows::Int, cols::Int, row::Int, col::Int, style::Symbol)
    style === :rowwise && return (row - 1) * cols + col
    style === :colwise && return (col - 1) * rows + row
    throw(ArgumentError("enumeration_style must be :rowwise or :colwise"))
end

function _trotter_commutes(a, b)
    odd = false
    for (pa, qa) in zip(a[2], a[3]), (pb, qb) in zip(b[2], b[3])
        if qa == qb && pa != "I" && pb != "I" && pa != pb
            odd = !odd
        end
    end
    return !odd
end

function _apply_trotter_group!(result::Vector{QuantumOps}, local_terms, group, duration)
    for index in group
        coupling, strings, qs = local_terms[index]
        _apply_term(result, strings, 2 * duration * coupling, qs)
    end
end

"""
    hamiltonian_exp(N, total_time, terms; dt=0.01, order=1, full=true)
    hamiltonian_exp((rows, cols), total_time, terms; dt=0.01, order=1, full=true, enumeration_style=:rowwise)

Construct a product-formula approximation to `exp(-im*total_time*H)` for
`H = hamiltonian(N, terms)` with open boundaries. Choose `order=1` (Lie–Trotter),
`order=2` (symmetric Strang), or `order=4` (Yoshida's three-stage composition).
"""
hamiltonian_exp(N::Int, total_time::Real, terms::Vector; dt=0.01, order=1, full=true) =
    hamiltonian_exp((1, N), total_time, terms; dt=dt, order=order, full=full)

function hamiltonian_exp(shape::Union{Tuple{Int,Int},Vector{Int}}, total_time::Real, terms::Vector;
                         dt=0.01, order=1, full=true, enumeration_style::Symbol=:rowwise)
    length(shape) == 2 || throw(ArgumentError("lattice dimensions must contain two integers"))
    rows, cols = shape
    (rows > 0 && cols > 0) || throw(ArgumentError("lattice dimensions must be positive"))
    (dt isa Real && isfinite(dt) && dt > 0 && isfinite(total_time)) ||
        throw(ArgumentError("time must be finite and dt must be positive"))
    (order isa Integer && order in (1, 2, 4)) || throw(ArgumentError("order must be 1, 2, or 4"))
    iseven(length(terms)) || throw(ArgumentError("terms must alternate couplings and Pauli strings"))
    _get_qubit_index(rows, cols, 1, 1, enumeration_style)

    couplings = terms[1:2:end]
    all(x -> x isa Real && isfinite(x), couplings) || throw(ArgumentError("couplings must be finite real numbers"))
    all(x -> x isa AbstractString, terms[2:2:end]) || throw(ArgumentError("Pauli terms must be strings"))
    paulis = [String.(strip.(split(uppercase(term), ','))) for term in terms[2:2:end]]
    all(p -> all(in(("I", "X", "Y", "Z")), p), paulis) ||
        throw(ArgumentError("Trotter terms must contain I, X, Y, or Z"))

    local_terms = Tuple{Real,Vector{String},Vector{Int}}[]
    for (coupling, strings) in zip(couplings, paulis)
        iszero(coupling) && continue
        span = length(strings)
        for row in 1:rows, col in 1:(cols - span + 1)
            qs = [_get_qubit_index(rows, cols, row, c, enumeration_style) for c in col:(col + span - 1)]
            push!(local_terms, (coupling, strings, qs))
        end
        if span > 1
            for col in 1:cols, row in 1:(rows - span + 1)
                qs = [_get_qubit_index(rows, cols, r, col, enumeration_style) for r in row:(row + span - 1)]
                push!(local_terms, (coupling, strings, qs))
            end
        end
    end

    result = QuantumOps[]
    (isempty(local_terms) || (full && iszero(total_time))) && return result

    groups = [Int[]]
    for index in eachindex(local_terms)
        if !all(j -> _trotter_commutes(local_terms[index], local_terms[j]), last(groups))
            push!(groups, Int[])
        end
        push!(last(groups), index)
    end

    direction = total_time < 0 ? -1 : 1
    duration = full ? total_time : direction * dt
    if length(groups) == 1
        _apply_trotter_group!(result, local_terms, only(groups), duration)
        return result
    end

    n = length(groups)
    sweep = order == 1 ? [(i, 1.0) for i in 1:n] :
        vcat([(i, 0.5) for i in 1:(n - 1)], [(n, 1.0)], [(i, 0.5) for i in (n - 1):-1:1])
    w = 1 / (2 - cbrt(2))
    stages = order == 4 ? (w, 1 - 2w, w) : (1.0,)
    count_steps = full ? floor(Int, abs(total_time) / dt) : 1
    remainder = full ? max(zero(duration), abs(total_time) - count_steps * dt) : zero(duration)

    pending_group = 0
    pending_duration = zero(float(duration))
    for step in 1:(count_steps + !iszero(remainder))
        width = direction * (step <= count_steps ? dt : remainder)
        for stage in stages, (group, weight) in sweep
            piece = width * stage * weight
            if group == pending_group
                pending_duration += piece
            else
                pending_group == 0 || _apply_trotter_group!(result, local_terms, groups[pending_group], pending_duration)
                pending_group = group
                pending_duration = piece
            end
        end
    end
    pending_group == 0 || _apply_trotter_group!(result, local_terms, groups[pending_group], pending_duration)
    return result
end
