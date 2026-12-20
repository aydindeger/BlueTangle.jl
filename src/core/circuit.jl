# Circuit analysis, layer scheduling, ideal gate cancellation, SWAP relabeling,
# and manual noise-amplification folding.

"""
    get_stats(ops)

Return a named tuple with register size `N`, operation count `len`, scheduled
`depth`, and counts of CNOTs, SWAPs, two-qubit operations, and measurements.
Counts refer to the top-level list; `OpF` blocks are excluded from gate counts.
The input operation list is unchanged.
"""
function get_stats(ops::Vector{<:QuantumOps})
    max_index = get_N(ops)
    len = 0
    cx_count = 0
    swap_count = 0
    two_qubit_count = 0
    mid_measurement_count = 0

    for op in ops
        op isa OpF && continue
        len += 1
        oname = uppercase(op.name)
        (oname == "CX" || oname == "CNOT") && (cx_count += 1)
        oname == "SWAP" && (swap_count += 1)
        op.q == 2 && (two_qubit_count += 1)
        op.type == "🔬" && (mid_measurement_count += 1)
    end

    return (
        N = max_index,
        len = len,
        depth = _calculate_circuit_depth(ops),
        cx_count = cx_count,
        swap_count = swap_count,
        two_qubit_count = two_qubit_count,
        mid_measurement_count = mid_measurement_count,
    )
end

get_stats(ops::Union{_OpList, AbstractVector{Any}}) = get_stats(_as_ops(ops))

function _calculate_circuit_depth(ops::Vector{<:QuantumOps})
    qubit_layers = Dict{Int,Int}()
    circuit_depth = 0
    barrier_layer = 0

    for op in ops
        if op isa OpF
            circuit_depth += 1
            barrier_layer = circuit_depth
            continue
        end
        qubits = _operated_qubits(op)
        max_layer = barrier_layer
        for q in qubits
            max_layer = max(max_layer, get(qubit_layers, q, 0))
        end
        current_layer = max_layer + 1
        circuit_depth = max(circuit_depth, current_layer)
        for q in qubits
            qubit_layers[q] = current_layer
        end
    end
    return circuit_depth
end

"""
    get_layers(ops) -> Vector{Vector{QuantumOps}}

Return parallel layers, preserving operation order on every shared qubit.
Conditional operations reserve all branch qubits, and `OpF` separates layers.
Use this to inspect or select layers; `plotq(ops)` computes them automatically.
"""
function get_layers(ops::Vector{<:QuantumOps})
    layers = Vector{Vector{QuantumOps}}()
    qubit_layers = Dict{Int,Int}()
    barrier_layer = 0

    for op in ops
        if op isa OpF
            push!(layers, QuantumOps[op])
            barrier_layer = length(layers)
            continue
        end
        qubits = _operated_qubits(op)
        op_layer = barrier_layer + 1
        for q in qubits
            op_layer = max(op_layer, get(qubit_layers, q, 0) + 1)
        end
        while length(layers) < op_layer
            push!(layers, QuantumOps[])
        end
        push!(layers[op_layer], op)
        for q in qubits
            qubit_layers[q] = op_layer
        end
    end
    return layers
end

get_layers(ops::Union{_OpList, AbstractVector{Any}}) = get_layers(_as_ops(ops))

# =============================================================================
# Conservative ideal gate cancellation
# =============================================================================

const _SELF_INVERSE_1Q = ("X", "Y", "Z", "H")
const _ORDER4_1Q = ("S", "SX", "XSQRT")
const _SELF_INVERSE_2Q = ("CX", "CNOT", "CY", "CZ", "ECR", "SWAP", "FSWAP")

function _same_cancellation_gate(a::Op, b::QuantumOps)
    return b isa Op && b.name == a.name && b.qubit == a.qubit &&
           b.target_qubit == a.target_qubit && b.control == a.control &&
           b.noisy == a.noisy && b.mat isa AbstractMatrix && b.mat == a.mat
end

function _remove_duplicate!(layers::Vector{Vector{QuantumOps}}, l::Int, i::Int, num_layers::Int)
    l + num_layers <= length(layers) || return false
    op = layers[l][i]
    positions = Vector{Int}(undef, num_layers)
    for j in 1:num_layers
        pos = findfirst(x -> _same_cancellation_gate(op, x), layers[l + j])
        pos === nothing && return false
        positions[j] = pos
    end
    deleteat!(layers[l], i)
    for j in 1:num_layers
        deleteat!(layers[l + j], positions[j])
    end
    return true
end

"""
    optimize_simple(layers::Vector{Vector{QuantumOps}})

Cancel exact identities of matching built-in gates without mutating the caller's
layer vectors. This optimizes the ideal circuit; applying a noise model to the
shorter circuit naturally changes its noise exposure. Gates with different
`noisy` flags are kept distinct.
"""
function optimize_simple(layers::Vector{Vector{QuantumOps}})
    current = Vector{QuantumOps}[copy(layer) for layer in layers]
    prev_len = -1
    while prev_len != length(current)
        prev_len = length(current)
        for l in eachindex(current)
            layer = current[l]
            i = 1
            while i <= length(layer)
                op = layer[i]
                removed = false
                if op isa Op && op.mat isa AbstractMatrix && op.control == -2 && l < length(current)
                    u = uppercase(op.name)
                    if op.q == 1 && u in _SELF_INVERSE_1Q && op.mat == gates(u)
                        removed = _remove_duplicate!(current, l, i, 1)
                    elseif op.q == 1 && u in _ORDER4_1Q && op.mat == gates(u)
                        removed = _remove_duplicate!(current, l, i, 3)
                    elseif op.q == 2 && u in _SELF_INVERSE_2Q && op.mat == gates(u)
                        removed = _remove_duplicate!(current, l, i, 1)
                    end
                end
                removed || (i += 1)
            end
        end
        flat = QuantumOps[op for layer in current for op in layer]
        isempty(flat) && return Vector{QuantumOps}[]
        current = get_layers(flat)
    end
    return current
end

"""
    get_optimized_layers(ops)

Schedule `ops` into parallel layers and cancel exact identities via `optimize_simple`.
"""
get_optimized_layers(ops::Vector{<:QuantumOps}) = optimize_simple(get_layers(ops))
get_optimized_layers(ops::Union{_OpList, AbstractVector{Any}}) = get_optimized_layers(_as_ops(ops))

# =============================================================================
# SWAP elimination by wire relabeling
# =============================================================================

function _relabel_operation(op::QuantumOps, mapping::Vector{Int})
    relabel(q) = q > 0 ? findfirst(==(q), mapping) : q
    if op isa Op
        return Op(op.name, op.mat, relabel(op.qubit), relabel(op.target_qubit);
                  control=relabel(op.control), noisy=op.noisy)
    elseif op isa OpQC
        if op.q == 3
            qubits = [relabel(q) for q in op.qubit:(op.qubit + 2)]
            qubits == collect(first(qubits):(first(qubits) + 2)) ||
                throw(ArgumentError("three-qubit channels require consecutive qubits in their original order after relabeling"))
        end
        return OpQC(op.name, op.kraus, relabel(op.qubit), relabel(op.target_qubit); type=op.type)
    elseif op isa ifOp
        return ifOp(op.name, relabel(op.qubit),
                    Op[_relabel_operation(o, mapping) for o in op.if01[1]],
                    Op[_relabel_operation(o, mapping) for o in op.if01[2]])
    elseif op isa OpF && op.data isa Vector{<:QuantumOps}
        return OpF(op.name, QuantumOps[_relabel_operation(o, mapping) for o in op.data])
    elseif mapping == collect(eachindex(mapping))
        return op
    end
    throw(ArgumentError("an opaque OpF cannot be relabeled; provide its constituent gates instead"))
end

"""
    relabel_swap(ops::Vector{<:QuantumOps}, qubit_mapping::Vector{Int}=Int[])

Remove unconditional SWAP gates by relabeling subsequent operations. Return
`(relabeled_ops, final_mapping)`, where `final_mapping[i]` gives the final
physical label of qubit `i` in the relabeled circuit. Account for this mapping
when interpreting the final state or measurements.

The initial mapping is the identity unless supplied as a permutation of `1:N`;
newly encountered higher-index qubits extend it with identity entries. Controlled
SWAPs cannot be removed this way. An opaque whole-state `OpF` cannot be relabeled
after a permutation; use a block containing explicit operations instead.
"""
function relabel_swap(ops::Vector{T}, qubit_mapping::Vector{Int}=Int[]) where {T<:QuantumOps}
    max_qubit = get_N(ops)
    if isempty(qubit_mapping)
        mapping = collect(1:max_qubit)
    else
        N = length(qubit_mapping)
        sort(qubit_mapping) == collect(1:N) ||
            throw(ArgumentError("qubit_mapping must be a permutation of 1:$N"))
        mapping = copy(qubit_mapping)
        max_qubit > N && append!(mapping, (N + 1):max_qubit)
    end

    relabeled_ops = T[]
    for op in ops
        if op isa Op && uppercase(op.name) == "SWAP" && op.mat == gate.SWAP
            op.control == -2 ||
                throw(ArgumentError("a controlled SWAP cannot be replaced by a fixed relabeling"))
            i = findfirst(==(op.qubit), mapping)
            j = findfirst(==(op.target_qubit), mapping)
            mapping[i], mapping[j] = mapping[j], mapping[i]
        else
            push!(relabeled_ops, _relabel_operation(op, mapping))
        end
    end
    return relabeled_ops, mapping
end

# =============================================================================
# Manual gate folding for noise amplification
# =============================================================================

"""
    cnot_amplifier!(ops::Vector{<:QuantumOps}, CNOT_pair::Int=0)

Insert `CNOT_pair` extra pairs before every operation named `"CNOT"` or `"CX"`,
modifying `ops` in place. For standard CNOT gates each pair is an ideal identity,
so the circuit's ideal action is preserved while its gate-noise exposure grows.
The inserted operations retain the original gate's `noisy` setting.
"""
function cnot_amplifier!(ops::Vector{T}, CNOT_pair::Int=0) where {T<:QuantumOps}
    CNOT_pair >= 0 || throw(ArgumentError("CNOT_pair must be nonnegative"))
    CNOT_pair == 0 && return ops
    extra = 2 * CNOT_pair
    out = T[]
    sizehint!(out, length(ops) + extra * count(o -> uppercase(o.name) in ("CNOT", "CX"), ops))
    for op in ops
        if uppercase(op.name) in ("CNOT", "CX")
            for _ in 1:extra
                push!(out, op)
            end
        end
        push!(out, op)
    end
    resize!(ops, length(out))
    copyto!(ops, out)
    return ops
end

"""
    op_amplifier!(ops::Vector{<:QuantumOps}, op_pair::Int=0)

Insert `2*op_pair` copies before every operation, modifying `ops` in place.
For gates that square to the identity, each repeated pair preserves the ideal
action. General rotations, channels, and measurements can change the
computation when repeated this way.
"""
function op_amplifier!(ops::Vector{T}, op_pair::Int=0) where {T<:QuantumOps}
    op_pair >= 0 || throw(ArgumentError("op_pair must be nonnegative"))
    op_pair == 0 && return ops
    copies = 2 * op_pair + 1
    out = Vector{T}(undef, length(ops) * copies)
    pos = 1
    @inbounds for op in ops
        for _ in 1:copies
            out[pos] = op
            pos += 1
        end
    end
    resize!(ops, length(out))
    copyto!(ops, out)
    return ops
end

# =============================================================================
# Pauli twirling (static lookup tables — zero allocation per lookup)
# =============================================================================

const _TWIRL_ECR = (
    ("Y", "Y", "Y", "Y"), ("Y", "Z", "Z", "I"), ("Y", "I", "Z", "Z"), ("Y", "X", "Y", "X"),
    ("Z", "Y", "Z", "Y"), ("Z", "Z", "Y", "I"), ("Z", "I", "Y", "Z"), ("Z", "X", "Z", "X"),
    ("I", "Y", "X", "X"), ("I", "Z", "I", "Z"), ("I", "I", "I", "I"), ("I", "X", "X", "Y"),
    ("X", "Y", "I", "X"), ("X", "Z", "X", "Z"), ("X", "I", "X", "I"), ("X", "X", "I", "Y"),
)

const _TWIRL_ECR_REV = (
    ("Y", "Y", "Y", "Y"), ("Y", "Z", "Y", "Z"), ("Y", "I", "X", "X"), ("Y", "X", "X", "I"),
    ("Z", "Y", "I", "Z"), ("Z", "Z", "I", "Y"), ("Z", "I", "Z", "I"), ("Z", "X", "Z", "X"),
    ("I", "Y", "Z", "Z"), ("I", "Z", "Z", "Y"), ("I", "I", "I", "I"), ("I", "X", "I", "X"),
    ("X", "Y", "X", "Y"), ("X", "Z", "X", "Z"), ("X", "I", "Y", "X"), ("X", "X", "Y", "I"),
)

const _TWIRL_CNOT = (
    ("Y", "Y", "X", "Z"), ("Y", "Z", "X", "Y"), ("Y", "I", "Y", "X"), ("Y", "X", "Y", "I"),
    ("Z", "Y", "I", "Y"), ("Z", "Z", "I", "Z"), ("Z", "I", "Z", "I"), ("Z", "X", "Z", "X"),
    ("I", "Y", "Z", "Y"), ("I", "Z", "Z", "Z"), ("I", "I", "I", "I"), ("I", "X", "I", "X"),
    ("X", "Y", "Y", "Z"), ("X", "Z", "Y", "Y"), ("X", "I", "X", "X"), ("X", "X", "X", "I"),
)

const _TWIRL_CNOT_REV = (
    ("Y", "Y", "Z", "X"), ("Y", "Z", "Y", "I"), ("Y", "I", "Y", "Z"), ("Y", "X", "Z", "Y"),
    ("Z", "Y", "Y", "X"), ("Z", "Z", "Z", "I"), ("Z", "I", "Z", "Z"), ("Z", "X", "Y", "Y"),
    ("I", "Y", "X", "Y"), ("I", "Z", "I", "Z"), ("I", "I", "I", "I"), ("I", "X", "X", "X"),
    ("X", "Y", "I", "Y"), ("X", "Z", "X", "Z"), ("X", "I", "X", "I"), ("X", "X", "I", "X"),
)

function _twirl_set(name::String, qubit::Int, target_qubit::Int)
    is_ecr = uppercase(name) == "ECR"
    if qubit < target_qubit
        return is_ecr ? rand(_TWIRL_ECR) : rand(_TWIRL_CNOT)
    else
        return is_ecr ? rand(_TWIRL_ECR_REV) : rand(_TWIRL_CNOT_REV)
    end
end

_is_cnot_like(op::QuantumOps) =
    op isa Op && op.q == 2 && op.control == -2 &&
    uppercase(op.name) in ("CNOT", "CX") &&
    op.mat isa AbstractMatrix && op.mat == gate.CX

_is_twirlable(op::QuantumOps) =
    op isa Op && op.q == 2 && op.control == -2 &&
    op.mat isa AbstractMatrix && begin
        u = uppercase(op.name)
        (u in ("CNOT", "CX") && op.mat == gate.CX) || (u == "ECR" && op.mat == gate.ECR)
    end

"""
    apply_twirl(op::QuantumOps) -> Vector{QuantumOps}

Surround a standard CNOT/CX or ECR gate with randomly chosen one-qubit Pauli
gates that preserve its ideal action up to global phase. Other operations
return unchanged in a one-element vector. Noise is applied when the returned
operations are executed with a noise model; the added Pauli gates have
`noisy=true`.
"""
function apply_twirl(op::QuantumOps)
    if _is_twirlable(op)
        first_qubit, second_qubit = minmax(op.qubit, op.target_qubit)
        p1, p2, p3, p4 = _twirl_set(op.name, op.qubit, op.target_qubit)
        return QuantumOps[
            Op(p1, first_qubit),
            Op(p2, second_qubit),
            op,
            Op(p3, first_qubit),
            Op(p4, second_qubit),
        ]
    end
    return QuantumOps[op]
end
