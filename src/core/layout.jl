# Physical qubit connectivity layouts and explicit SWAP routing.

function enumerate_qubits(qubit_grid::sa.SparseMatrixCSC{Int,Int})
    qubit_number = 0
    qubit_num_to_pos = Dict{Int,CartesianIndex{2}}()
    pos_to_qubit_num = Dict{CartesianIndex{2},Int}()
    for pos in findall(>(0), qubit_grid)
        qubit_number += 1
        qubit_num_to_pos[qubit_number] = pos
        pos_to_qubit_num[pos] = qubit_number
    end
    return qubit_num_to_pos, pos_to_qubit_num
end

function illustrate_physical_qubits(qubit_grid::sa.SparseMatrixCSC{Int,Int},
                                    qubit_num_to_pos::Dict{Int,CartesianIndex{2}})
    num_rows, num_cols = size(qubit_grid)
    illustrated = zeros(Int, num_rows, num_cols)
    for (qubit_num, pos) in qubit_num_to_pos
        illustrated[pos] = qubit_num
    end
    return sa.sparse(illustrated)
end

const _CARDINAL_OFFSETS = (
    CartesianIndex(-1, 0), CartesianIndex(1, 0),
    CartesianIndex(0, -1), CartesianIndex(0, 1),
)

function generate_neighbors_dict(qubit_num_to_pos::Dict{Int,CartesianIndex{2}},
                                 pos_to_qubit_num::Dict{CartesianIndex{2},Int})
    neighbors_dict = Dict{Int,Set{Int}}()
    for (qubit_num, pos) in qubit_num_to_pos
        nbrs = Set{Int}()
        for delta in _CARDINAL_OFFSETS
            neighbor_pos = pos + delta
            nbr = get(pos_to_qubit_num, neighbor_pos, 0)
            nbr != 0 && push!(nbrs, nbr)
        end
        neighbors_dict[qubit_num] = nbrs
    end
    return neighbors_dict
end

function _average_connectivity(neighbors_dict::Dict{Int,Set{Int}})
    isempty(neighbors_dict) && return 0.0
    return sum(length, values(neighbors_dict)) / length(neighbors_dict)
end

function _average_connectivity(qubit_grid::sa.SparseMatrixCSC{Int,Int})
    q2p, p2q = enumerate_qubits(qubit_grid)
    return _average_connectivity(generate_neighbors_dict(q2p, p2q))
end

function _find_shortest_path(neighbors_dict::Dict{Int,Set{Int}}, start_qubit::Int, end_qubit::Int)
    start_qubit == end_qubit && return Int[start_qubit]
    visited = Set{Int}((start_qubit,))
    queue = Tuple{Int,Vector{Int}}[(start_qubit, Int[start_qubit])]
    head = 1
    while head <= length(queue)
        current, path = queue[head]
        head += 1
        for neighbor in neighbors_dict[current]
            neighbor == end_qubit && return push!(copy(path), neighbor)
            if !(neighbor in visited)
                push!(visited, neighbor)
                push!(queue, (neighbor, push!(copy(path), neighbor)))
            end
        end
    end
    return Int[]
end

function _make_swaps(op::QuantumOps, neighbors::Dict{Int,Set{Int}};
                     noisy_swap::Bool=false, fswap::Bool=false)
    op isa OpF && return QuantumOps[op]
    if op isa ifOp
        b0 = Op[r for o in op.if01[1] for r in _make_swaps(o, neighbors; noisy_swap, fswap)]
        b1 = Op[r for o in op.if01[2] for r in _make_swaps(o, neighbors; noisy_swap, fswap)]
        return QuantumOps[ifOp(op.name, op.qubit, b0, b1)]
    end
    if op isa Op && op.q == 1 && op.control > 0
        op.qubit in neighbors[op.control] && return QuantumOps[op]
        path = _find_shortest_path(neighbors, op.control, op.qubit)
        isempty(path) && throw(ArgumentError("the control and target are disconnected in this layout"))
        swap_name = fswap ? "FSWAP" : "SWAP"
        swaps = Op[Op(swap_name, path[i], path[i + 1]; noisy=noisy_swap) for i in 1:(length(path) - 2)]
        routed = Op(op.name, op.mat, op.qubit; noisy=op.noisy, control=path[end - 1])
        return QuantumOps[swaps; routed; reverse(swaps)]
    end
    (op.q == 1 || op.q == 3 || op.qubit in neighbors[op.target_qubit]) && return QuantumOps[op]
    path = _find_shortest_path(neighbors, op.qubit, op.target_qubit)
    isempty(path) && throw(ArgumentError("the operated qubits are disconnected in this layout"))
    swap_name = fswap ? "FSWAP" : "SWAP"
    swaps = Op[Op(swap_name, path[i], path[i + 1]; noisy=noisy_swap) for i in 1:(length(path) - 2)]
    control = op.control
    for swap in swaps
        control = control == swap.qubit ? swap.target_qubit :
                  control == swap.target_qubit ? swap.qubit : control
    end
    routed = if op isa OpQC
        OpQC(op.name, op.kraus, path[end - 1], op.target_qubit; type=op.type)
    else
        Op(op.name, op.mat, path[end - 1], op.target_qubit; noisy=op.noisy, control=control)
    end
    return QuantumOps[swaps; routed; reverse(swaps)]
end

"""
    Layout(layout; noisy_swap=false, fswap=false, verbose=false)

Create a physical qubit layout from a 2D grid matrix (nonzero entries denote
present qubits). Set `verbose=true` to print its numbered grid.
"""
struct Layout
    N::Int
    layout::sa.SparseMatrixCSC{Int,Int}
    connectivity::Float64
    neighbors::Dict{Int,Set{Int}}
    geometry::sa.SparseMatrixCSC{Int,Int}
    noisy_swap::Bool
    fswap::Bool

    function Layout(grid::Union{Matrix,Vector,sa.SparseMatrixCSC};
                    noisy_swap::Bool=false, fswap::Bool=false, verbose::Bool=false)
        sparse_grid = if grid isa Matrix
            sa.sparse(Int.(grid))
        elseif grid isa Vector
            sa.sparse(Int.(hcat(grid...)))
        else
            sa.SparseMatrixCSC{Int,Int}(grid)
        end

        q2p, p2q = enumerate_qubits(sparse_grid)
        N = length(q2p)
        neighbors_dict = generate_neighbors_dict(q2p, p2q)
        connectivity = _average_connectivity(neighbors_dict)
        geometry = illustrate_physical_qubits(sparse_grid, q2p)

        if verbose
            println("Physical Qubits:")
            num_rows, num_cols = size(sparse_grid)
            for row in 1:num_rows
                for col in 1:num_cols
                    s = geometry[row, col]
                    print(s == 0 ? "." : s, "\t")
                end
                println()
            end
        end

        return new(N, sparse_grid, connectivity, neighbors_dict, geometry, noisy_swap, fswap)
    end
end

struct _LayoutCheck <: Function
    layout::Layout
end
(c::_LayoutCheck)(q1::Int, q2::Int) = q1 in c.layout.neighbors[q2]

struct _LayoutSwap <: Function
    layout::Layout
end
(s::_LayoutSwap)(op::QuantumOps) =
    _make_swaps(op, s.layout.neighbors; noisy_swap=s.layout.noisy_swap, fswap=s.layout.fswap)

function Base.getproperty(l::Layout, sym::Symbol)
    sym === :check && return _LayoutCheck(l)
    sym === :swap && return _LayoutSwap(l)
    return getfield(l, sym)
end
Base.propertynames(::Layout, private::Bool=false) =
    (:N, :layout, :connectivity, :neighbors, :geometry, :noisy_swap, :fswap, :check, :swap)

"""
    route(ops, layout::Layout) -> Vector{QuantumOps}

Insert swaps so supported nonlocal operations respect `layout`. The returned
list restores the original qubit ordering after each routed operation; the input
list is unchanged. Routing is optional: `apply(state, ops)` uses the given gates
directly. Set `Layout(...; noisy_swap=true)` to include routing-swap noise when
applying a noise model. Layers and statistics remain available through
`get_layers(routed_ops)` and `get_stats(routed_ops)`.
"""
function route(ops::Vector{<:QuantumOps}, layout::Layout)
    get_N(ops) <= layout.N ||
        throw(DimensionMismatch("the layout must cover every operated qubit"))
    routed = QuantumOps[]
    for op in ops
        append!(routed, _make_swaps(op, layout.neighbors;
                                    noisy_swap=layout.noisy_swap, fswap=layout.fswap))
    end
    return routed
end

route(ops::Union{_OpList, AbstractVector{Any}}, layout::Layout) = route(_as_ops(ops), layout)
