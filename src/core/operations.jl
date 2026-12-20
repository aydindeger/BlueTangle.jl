# Core quantum operation types (`Op`, `ifOp`, `OpQC`, `OpF`), Hilbert-space
# operator embedding, adjoints, register-size inference, and `*` shorthand.

"""
    QuantumOps

Abstract supertype representing quantum operations (`Op`, `ifOp`, `OpQC`, `OpF`).
"""
abstract type QuantumOps end

# =============================================================================
# OpQC: explicit Kraus-channel operation
# =============================================================================

"""
    OpQC(name::String, kraus_ops::Vector{<:AbstractMatrix}, qubit::Int, target_qubit::Int=-1; type="")
    OpQC(model::String, p::Float64, qubit::Int, target_qubit::Int=-1)

An explicit one-, two-, or three-qubit quantum channel operation in a circuit.
Kraus operators are copied on construction and shared by `.prob` and `.apply`.
Direct edits to `kraus` are not revalidated; construct a new `OpQC` to validate
changed operators.
"""
struct OpQC <: QuantumOps
    q::Int
    name::String
    qubit::Int
    target_qubit::Int
    control::Int
    kraus::Vector{AbstractMatrix}
    noisy::Bool
    type::String

    function OpQC(name::String, kraus_ops::Vector{<:AbstractMatrix},
                  qubit::Int, target_qubit::Int=-1; type::String="")
        is_valid_quantum_channel(kraus_ops) ||
            throw(ArgumentError("Kraus operators must be nonempty, finite square matrices satisfying sum(K' * K) ≈ I"))
        d = size(kraus_ops[1], 1)
        d in (2, 4, 8) ||
            throw(ArgumentError("OpQC supports one, two or three qubits (2×2, 4×4 or 8×8 Kraus operators)"))
        owned = AbstractMatrix[copy(K) for K in kraus_ops]
        q = trailing_zeros(d)
        lname = lowercase(name)

        if q == 1
            target_qubit > 0 && throw(ArgumentError("for 1-qubit quantum channel, target_qubit should be -1"))
            return new(1, lname, qubit, target_qubit, -2, owned, false, type)
        elseif q == 2
            target_qubit < 0 && throw(ArgumentError("for 2-qubit quantum channel, you must select the target_qubit"))
            return new(2, lname, qubit, target_qubit, -2, owned, false, type)
        else # q == 3
            return new(3, lname, qubit, -1, -2, owned, false, type)
        end
    end

    function OpQC(model::String, p::Float64, qubit::Int, target_qubit::Int=-1)
        q = target_qubit > 0 ? 2 : 1
        m = lowercase(model)
        kraus_ops = q == 1 ? noise_model1(m, p) : noise_model2(m, p)
        return OpQC(m, kraus_ops, qubit, target_qubit; type="$(p)")
    end
end

struct _OpQCProb <: Function
    op::OpQC
end
struct _OpQCApply <: Function
    op::OpQC
end

function (f::_OpQCProb)(state::Union{AbstractVector,AbstractMatrix})
    op = f.op
    if op.q == 1
        return __calc_prob(state, op.kraus, op.qubit)
    elseif op.q == 2
        return __calc_prob(state, op.kraus, op.qubit, op.target_qubit)
    else
        return state isa AbstractMatrix ?
            __calc_prob(state, op.kraus, op.qubit, op.qubit + 1, op.qubit + 2) :
            __calc_prob3(state, op.kraus, op.qubit)
    end
end

function (f::_OpQCApply)(state::Union{AbstractVector,AbstractMatrix})
    op = f.op
    if op.q == 1
        return __QuantumChannel_new_apply(state, op.kraus, op.qubit)
    elseif op.q == 2
        return __QuantumChannel_new_apply(state, op.kraus, op.qubit, op.target_qubit)
    else
        return __QuantumChannel_new_apply3(state, op.kraus, op.qubit)
    end
end

function Base.getproperty(op::OpQC, sym::Symbol)
    sym === :prob && return _OpQCProb(op)
    sym === :apply && return _OpQCApply(op)
    return getfield(op, sym)
end
Base.propertynames(::OpQC, private::Bool=false) =
    (:q, :name, :qubit, :target_qubit, :control, :kraus, :noisy, :type, :prob, :apply)

# =============================================================================
# Op: local gates, parameterized gates, and standalone measurements
# =============================================================================

function _get_op_num_qubits(qubit::Int, target_qubit::Int, control::Int)
    if target_qubit == -1
        qubit == control && throw(ArgumentError("`qubit` must differ from `control` qubit"))
        return 1
    else
        qubit == target_qubit && throw(ArgumentError("`qubit` and `target_qubit` must differ"))
        (qubit == control || target_qubit == control) &&
            throw(ArgumentError("`control` must differ from both operated qubits"))
        return 2
    end
end

"""
    Op(name, qubit[, target_qubit]; noisy=true, control=-2)
    Op(name, matrix_or_function, qubit[, target_qubit]; noisy=true, control=-2)

Construct a built-in gate, custom matrix gate, or parameterized gate function.
Qubits are numbered from 1; qubit 1 is the most significant bit. `noisy` controls
whether the circuit's noise model is applied after this gate, and `control`
optionally adds a control qubit.

The common `Op` entry point also accepts a channel (`Op(channel, qubit)`), a
measurement with conditional branches (`Op("MZ", qubit; if0="I", if1="X")`),
or a named whole-register block (`Op(name, operations_or_matrix_or_callback)`).
These constructors return `OpQC`, `ifOp`, or `OpF` as appropriate.

`Op("RESET", qubit)` and `Op("RES", qubit)` return the ideal reset channel to
`|0⟩`. Reset adds no measurement bit when tracking mid-circuit measurements.
Use `apply(state, ifOp("MZ", qubit, "I", "X"); track_measurements=true)` (or
`measure(...).mid_measurements`) to retain the pre-reset outcome.
Those explicit feedback gates receive gate noise by default; use
`Op("I", qubit; noisy=false)` and `Op("X", qubit; noisy=false)` as the branches
when the correction should be ideal under a gate-noise model.
"""
struct Op <: QuantumOps
    q::Int
    name::String
    qubit::Int
    target_qubit::Int
    control::Int
    mat::Union{AbstractMatrix, Function}
    noisy::Bool
    type::String

    function Op(name::String, f::Function, qubit::Int, target_qubit::Int;
                type=nothing, noisy::Bool=true, control::Int=-2)
        isnothing(type) ||
            throw(ArgumentError("setting `type` for gates constructed from functions is not supported"))
        q = _get_op_num_qubits(qubit, target_qubit, control)
        return new(q, name, qubit, target_qubit, control, f, noisy, "f")
    end

    function Op(name::String, mat::AbstractMatrix, qubit::Int, target_qubit::Int;
                type::String="", noisy::Bool=true, control::Int=-2)
        q = _get_op_num_qubits(qubit, target_qubit, control)
        size(mat) == (1 << q, 1 << q) ||
            throw(ArgumentError("size of matrix $(size(mat)) not compatible with $(q)-qubit operation"))

        if q == 1 && _is_it_measurement(name)
            control == -2 || throw(ArgumentError("measurement and control operations are incompatible."))
            return new(q, name, qubit, target_qubit, control, mat, false, "🔬")
        end
        op_type = _name_with_arg_bool(name) ? "phase" : "op"
        return new(q, name, qubit, target_qubit, control, mat, noisy, op_type)
    end
end

# Zero-allocation callable proxy preserving `op.expand(N[, pars...])` and `op.expand(sites[, pars...])`.
struct _OpExpander <: Function
    op::Op
end

function (e::_OpExpander)(N::Int)
    op = e.op
    if op.mat isa Function
        m = op.mat()
        return op.target_qubit == -1 ?
            hilbert(N, m, op.qubit; control=op.control) :
            hilbert(N, m, op.qubit, op.target_qubit; control=op.control)
    elseif op.target_qubit == -1
        return op.type == "🔬" ?
            __measurement_hilbert(N, op.name, op.qubit) :
            hilbert(N, op.mat, op.qubit; control=op.control)
    else
        return hilbert(N, op.mat, op.qubit, op.target_qubit; control=op.control)
    end
end

function (e::_OpExpander)(N::Int, p1, prest...)
    op = e.op
    m = op.mat(p1, prest...)
    return op.target_qubit == -1 ?
        hilbert(N, m, op.qubit; control=op.control) :
        hilbert(N, m, op.qubit, op.target_qubit; control=op.control)
end

function (e::_OpExpander)(sites::Vector)
    op = e.op
    m = op.mat isa Function ? op.mat() : op.mat
    return _operation_tensor(sites, m, op.qubit, op.target_qubit, op.control)
end

function (e::_OpExpander)(sites::Vector, p1, prest...)
    op = e.op
    return _operation_tensor(sites, op.mat(p1, prest...), op.qubit, op.target_qubit, op.control)
end

function Base.getproperty(op::Op, sym::Symbol)
    sym === :expand && return _OpExpander(op)
    return getfield(op, sym)
end
Base.propertynames(::Op, private::Bool=false) =
    (:q, :name, :qubit, :target_qubit, :control, :mat, :noisy, :type, :expand)

# Convenience constructors for Op
function Op(name::String, qubit::Int; if0=nothing, if1=nothing, kwargs...)
    if !isnothing(if0) || !isnothing(if1)
        _is_it_measurement(name) || throw(ArgumentError("if0/if1 branches require a measurement operation"))
        isempty(kwargs) || throw(ArgumentError("conditional measurements do not accept gate keywords"))
        branch(value) = value === nothing ? Op[Op("I", qubit)] :
                        value isa String  ? Op[Op(value, qubit)] :
                        value isa Op      ? Op[value] : Op[value...]
        return ifOp(name, qubit, branch(if0), branch(if1))
    end

    u = uppercase(name)
    if u == "RES" || u == "RESET"
        return OpQC("RES", [[1.0 0.0; 0.0 0.0], [0.0 1.0; 0.0 0.0]], qubit)
    end
    return Op(name, qubit, -1; kwargs...)
end

Op(name::String, qubit::Int, target_qubit::Int; kwargs...) =
    Op(name, gates(name), qubit, target_qubit; kwargs...)

function Op(name::String, qubit::Int, control_qubit::Int, target_qubit::Int)
    u = uppercase(name)
    if u == "CCZ"
        return Op("CZ", qubit, target_qubit; control=control_qubit)
    elseif u == "CCX"
        return Op("CX", qubit, target_qubit; control=control_qubit)
    elseif u == "CCY"
        return Op("CY", qubit, target_qubit; control=control_qubit)
    elseif u == "CSWAP"
        return Op("SWAP", qubit, target_qubit; control=control_qubit)
    end
    throw(ArgumentError("Unsupported three-qubit operation: $name"))
end

Op(name::String, matf::Union{Function,AbstractMatrix}, qubit::Int; kwargs...) =
    Op(name, matf, qubit, -1; kwargs...)

Op(nameAngle::Vector, qubit::Int; type::String="", noisy::Bool=true, control::Int=-2) =
    Op("$(nameAngle[1])($(nameAngle[2]...))", qubit; type=type, noisy=noisy, control=control)

Op(nameAngle::Vector, qubit::Int, target_qubit::Int; type::String="", noisy::Bool=true, control::Int=-2) =
    Op("$(nameAngle[1])($(nameAngle[2]))", qubit, target_qubit; type=type, noisy=noisy, control=control)

# =============================================================================
# ifOp: mid-circuit measurement with classical feed-forward branches
# =============================================================================

"""
    ifOp(name, qubit, if0, if1)

Measure a qubit in the X, Y, Z, or uniformly random Pauli basis (`"MX"`, `"MY"`,
`"MZ"`, or `"MR"`), then apply the branch for outcome 0 or 1. Each branch is an
`Op` or a vector of `Op`s. Two gate-name strings instead act on the measured qubit.

For example, `ifOp("MZ", 1, Op("I", 1), Op("X", 2))` flips qubit 2 only when
qubit 1 is measured as 1. Equivalently, use the common constructor
`Op("MZ", 1; if0=Op("I", 1), if1=Op("X", 2))`.

Vector, MPS, and CAMPS evolution sample the measurement. `apply(rho, op)` sums
both branches; `apply(rho, op; track_measurements=true)` returns a conditional
density matrix and its measurement record.
Records include the outer outcome followed by measurements in the chosen
branch. MPS and CAMPS truncation settings also apply to branch operations.
"""
struct ifOp <: QuantumOps
    q::Int
    name::String
    mat::AbstractMatrix
    qubit::Int
    if01::Tuple{Vector{Op},Vector{Op}}
    type::String

    function ifOp(name::String, qubit::Int, if0::Vector{Op}, if1::Vector{Op})
        _is_it_measurement(name) ||
            throw(ArgumentError("select MX, MY, MZ, or MR measurement basis; got `$name`"))
        return new(1, name, gates(name), qubit, (if0, if1), "🔬")
    end

    ifOp(name::String, qubit::Int, if0::Op, if1::Op) = ifOp(name, qubit, [if0], [if1])
    ifOp(name::String, qubit::Int, if0::Op, if1::Vector{Op}) = ifOp(name, qubit, [if0], if1)
    ifOp(name::String, qubit::Int, if0::Vector{Op}, if1::Op) = ifOp(name, qubit, if0, [if1])
    ifOp(name::String, qubit::Int, if0::String="I", if1::String="I") =
        ifOp(name, qubit, [Op(if0, qubit)], [Op(if1, qubit)])
end

struct _IfOpExpander <: Function
    op::ifOp
end
(e::_IfOpExpander)(N::Int) = __measurement_hilbert(N, e.op.name, e.op.qubit)
(e::_IfOpExpander)(sites::Vector) =
    _mat_to_tensor(sites, _measurement_mat(_resolve_measurement_name(e.op.name)), e.op.qubit)

struct _IfOpBornApply <: Function
    op::ifOp
end
(ba::_IfOpBornApply)(state, noise=false; kwargs...) =
    __ifOp_apply(state, ba.op.name, ba.op.qubit, ba.op.if01[1], ba.op.if01[2], noise; kwargs...)

function Base.getproperty(op::ifOp, sym::Symbol)
    sym === :expand && return _IfOpExpander(op)
    sym === :born_apply && return _IfOpBornApply(op)
    return getfield(op, sym)
end
Base.propertynames(::ifOp, private::Bool=false) =
    (:q, :name, :mat, :qubit, :if01, :type, :expand, :born_apply)

# =============================================================================
# OpF: whole-register block, matrix, or state callback
# =============================================================================

"""
    OpF(name::String, f::Function)
    OpF(name::String, mat::AbstractMatrix)
    OpF(name::String, ops::AbstractVector)

Wrap a whole-register state transformation, full-register matrix, or named
sub-circuit block as a single `QuantumOps` entry.
"""
struct OpF <: QuantumOps
    q::Int
    name::String
    data::Union{Function, AbstractMatrix, Vector{<:QuantumOps}}

    OpF(name::String, f::Function) = new(1, name, f)
    OpF(name::String, mat::AbstractMatrix) = new(1, name, mat)
    OpF(name::String, ops::Vector{T}) where {T<:QuantumOps} = new(1, name, ops)
end

struct _OpFApply <: Function
    op::OpF
end

function (a::_OpFApply)(state; kwargs...)
    d = a.op.data
    if d isa Function
        return d(state; kwargs...)
    elseif d isa Vector{<:QuantumOps}
        return apply(state, d; kwargs...)
    else # AbstractMatrix
        if state isa AbstractVector
            return d * state
        elseif state isa AbstractMatrix
            return d * state * d'
        elseif state isa it.MPS
            return it.apply(it.op(d, reverse(get_M(state))...), state; kwargs...)
        else
            throw(ArgumentError("cannot apply dense matrix OpF to state of type $(typeof(state))"))
        end
    end
end

function Base.getproperty(op::OpF, sym::Symbol)
    sym === :apply && return _OpFApply(op)
    return getfield(op, sym)
end
Base.propertynames(::OpF, private::Bool=false) = (:q, :name, :apply, :data)

# =============================================================================
# Tuple-shorthand normalization & unified `Op(...)` entry points
# =============================================================================

const _OpInput = Union{QuantumOps, Tuple}
const _OpList = AbstractVector{<:_OpInput}

_as_op(op::QuantumOps) = op
_as_op(spec::Tuple) = Op(spec...)
_as_op(x) = throw(ArgumentError("expected QuantumOps or Tuple operation specification, got $(typeof(x))"))

_as_ops(ops::Vector{<:QuantumOps}) = ops
function _as_ops(ops::AbstractVector)
    out = Vector{QuantumOps}(undef, length(ops))
    @inbounds for (i, op) in enumerate(ops)
        out[i] = _as_op(op)
    end
    return out
end

OpF(name::String, ops::Union{_OpList, AbstractVector{Any}}) = OpF(name, _as_ops(ops))

Op(channel::QuantumChannel, qubit::Int, target_qubit::Int=-1) =
    OpQC(channel.name, channel.kraus, qubit, target_qubit)
Op(name::String, data::Union{AbstractMatrix, _OpList, AbstractVector{Any}}) = OpF(name, data)
Op(name::String, f::Function) = OpF(name, f)

# =============================================================================
# Adjoints, arity helpers, and register size (`get_N`)
# =============================================================================

_find_argument_number(func::Function) = length(methods(func)[1].sig.parameters) - 1

struct _AdjointGate{F} <: Function
    parent::F
end
(f::_AdjointGate)(args...) = adjoint(f.parent(args...))
_find_argument_number(f::_AdjointGate) = _find_argument_number(f.parent)

la.ishermitian(op::Op) = op.mat isa AbstractMatrix && la.ishermitian(op.mat)

function Base.adjoint(op::OpF)
    op.data isa Function && throw(ArgumentError("cannot infer the adjoint of a state callback"))
    name = endswith(op.name, "†") ? String(chop(op.name)) : op.name * "†"
    return OpF(name, adjoint(op.data))
end
Base.adjoint(op::ifOp) = op

function Base.adjoint(op::Op)
    la.ishermitian(op) && return op
    matf = op.mat
    if matf isa _AdjointGate
        name = endswith(op.name, "†") ? String(chop(op.name)) : op.name * "†"
        adjmatf = matf.parent
    elseif matf isa Function
        name = op.name * "†"
        adjmatf = _AdjointGate(matf)
    elseif matf isa la.Adjoint
        name = endswith(op.name, "†") ? String(chop(op.name)) : op.name * "†"
        adjmatf = matf.parent
    else
        name = op.name * "†"
        adjmatf = adjoint(matf)
    end
    return Op(name, adjmatf, op.qubit, op.target_qubit; noisy=op.noisy, control=op.control)
end

Base.adjoint(ops::Vector{T}) where {T<:QuantumOps} = reverse(Base.adjoint.(ops))

_target_find(op::Union{ifOp,OpF}) = -1
_target_find(op::QuantumOps) = op.target_qubit

_control_find(op::Union{ifOp,OpQC,OpF}) = -2
_control_find(op::QuantumOps) = op.control

function _operated_qubits(op::QuantumOps)
    if op isa OpQC && op.q == 3
        return op.qubit:(op.qubit + 2)
    end
    return filter(>(0), (op.qubit, op.target_qubit, op.control))
end

function _operated_qubits(op::OpF)
    if op.data isa Vector{<:QuantumOps}
        qs = Int[]
        for nested in op.data
            append!(qs, _operated_qubits(nested))
        end
        return unique!(qs)
    elseif op.data isa AbstractMatrix
        return 1:get_N(op.data)
    end
    return ()
end

function _operated_qubits(op::ifOp)
    qubits = Int[op.qubit]
    for branch in op.if01, branch_op in branch
        append!(qubits, _operated_qubits(branch_op))
    end
    return unique!(qubits)
end

"""
    get_N(state::AbstractVector) -> Int
    get_N(rho::AbstractMatrix) -> Int
    get_N(psi::ITensorMPS.MPS) -> Int
    get_N(state::CAMPSState) -> Int
    get_N(ops) -> Int

Return the number of qubits for a quantum state, density matrix, MPS,
`CAMPSState`, or operation list (including conditional branches, blocks, and
tuple shorthands). Empty operation lists return zero.
"""
function get_N(state::AbstractVector{<:Number})
    len = length(state)
    ispow2(len) || throw(DimensionMismatch("statevector length must be a positive power of two, got $len"))
    return trailing_zeros(len)
end

function get_N(rho::AbstractMatrix)
    m, n = size(rho)
    (m == n && ispow2(m)) ||
        throw(DimensionMismatch("density matrix must be square with power-of-two dimension, got ($m, $n)"))
    return trailing_zeros(m)
end

get_M(state::it.MPS) = it.siteinds(state)
get_N(psi::it.MPS) = length(psi)

function get_N(ops::Vector{<:QuantumOps})
    max_index = 0
    for op in ops, qubit in _operated_qubits(op)
        max_index = max(max_index, qubit)
    end
    return max_index
end

get_N(ops::_OpList) = get_N(_as_ops(ops))

function get_N(v::AbstractVector{Any})
    if !isempty(v) && all(x -> x isa Number, v)
        len = length(v)
        ispow2(len) || throw(DimensionMismatch("statevector length must be a positive power of two, got $len"))
        return trailing_zeros(len)
    end
    return get_N(_as_ops(v))
end

# =============================================================================
# Hilbert-space sparse matrix embeddings (`hilbert`, `hilbert3`, `expand_multi_op`)
# =============================================================================

"""
    hilbert(N::Int, mat::AbstractMatrix, qubit::Int; control=-2)

Embed a 2×2 matrix on `qubit` in an `N`-qubit register, returning a sparse
matrix. Qubit 1 is the most significant tensor factor. Set `control` to a
distinct qubit to apply `mat` only when the control is |1⟩; the default adds
no control.
"""
function hilbert(N::Int, mat::AbstractMatrix, qubit::Int; control::Int=-2)
    1 <= qubit <= N || throw(ArgumentError("qubit index must be within 1:$N"))
    size(mat) == (2, 2) || throw(ArgumentError("a single-qubit matrix must be 2×2"))
    if control != -2
        (1 <= control <= N && control != qubit) ||
            throw(ArgumentError("control must be a distinct qubit within 1:$N"))
    end

    dim = _statevector_dim(N)
    bit_q = 1 << (N - qubit)
    bit_c = control == -2 ? 0 : (1 << (N - control))
    T = eltype(mat)
    m11, m21, m12, m22 = mat[1, 1], mat[2, 1], mat[1, 2], mat[2, 2]
    oneT = one(T)

    colptr = Vector{Int}(undef, dim + 1)
    nnz_est = 2 * dim
    rowval = Vector{Int}(undef, nnz_est)
    nzval = Vector{T}(undef, nnz_est)
    ptr = 1

    @inbounds for col0 in 0:(dim - 1)
        colptr[col0 + 1] = ptr
        if bit_c != 0 && iszero(col0 & bit_c)
            rowval[ptr] = col0 + 1
            nzval[ptr] = oneT
            ptr += 1
        else
            base = col0 & ~bit_q
            if iszero(col0 & bit_q)
                if !iszero(m11)
                    rowval[ptr] = base + 1
                    nzval[ptr] = m11
                    ptr += 1
                end
                if !iszero(m21)
                    rowval[ptr] = base + bit_q + 1
                    nzval[ptr] = m21
                    ptr += 1
                end
            else
                if !iszero(m12)
                    rowval[ptr] = base + 1
                    nzval[ptr] = m12
                    ptr += 1
                end
                if !iszero(m22)
                    rowval[ptr] = base + bit_q + 1
                    nzval[ptr] = m22
                    ptr += 1
                end
            end
        end
    end
    colptr[dim + 1] = ptr
    resize!(rowval, ptr - 1)
    resize!(nzval, ptr - 1)
    return sa.SparseMatrixCSC{T,Int}(dim, dim, colptr, rowval, nzval)
end

"""
    hilbert(N::Int, mat::AbstractMatrix, qubit::Int, target_qubit::Int; control=-2)

Embed a 4×4 matrix on two distinct qubits of an `N`-qubit register, returning
a sparse matrix. The matrix's first tensor factor acts on `qubit` and its
second on `target_qubit`, including when their indices are reversed or nonlocal.
Qubit 1 is the most significant tensor factor of the full register.

Set `control` to a third, distinct qubit to apply `mat` only when that qubit
is in state |1⟩. The default `control=-2` adds no control.
"""
function hilbert(N::Int, mat::AbstractMatrix, qubit::Int, target_qubit::Int; control::Int=-2)
    (1 <= qubit <= N && 1 <= target_qubit <= N) ||
        throw(ArgumentError("qubit indices must be within 1:$N"))
    qubit != target_qubit || throw(ArgumentError("operated qubits must differ"))
    size(mat) == (4, 4) || throw(ArgumentError("a two-qubit matrix must be 4×4"))
    if control != -2
        (1 <= control <= N && control != qubit && control != target_qubit) ||
            throw(ArgumentError("control must be a distinct qubit within 1:$N"))
    end

    dim = _statevector_dim(N)
    s_q = N - qubit
    s_t = N - target_qubit
    bit_q = 1 << s_q
    bit_t = 1 << s_t
    op_mask = bit_q | bit_t
    bit_c = control == -2 ? 0 : (1 << (N - control))
    T = eltype(mat)
    oneT = one(T)

    # Row-offset order that guarantees strictly ascending row indices per column.
    if qubit < target_qubit
        row_order = (1, 2, 3, 4)
        row_offsets = (0, bit_t, bit_q, op_mask)
    else
        row_order = (1, 3, 2, 4)
        row_offsets = (0, bit_q, bit_t, op_mask)
    end

    # Pre-count nonzeros per 4×4 column for exact preallocation.
    col_nnz = ntuple(c -> count(r -> !iszero(mat[r, c]), 1:4), 4)
    max_col_nnz = max(1, maximum(col_nnz))

    colptr = Vector{Int}(undef, dim + 1)
    rowval = Vector{Int}(undef, max_col_nnz * dim)
    nzval = Vector{T}(undef, max_col_nnz * dim)
    ptr = 1

    @inbounds for col0 in 0:(dim - 1)
        colptr[col0 + 1] = ptr
        if bit_c != 0 && iszero(col0 & bit_c)
            rowval[ptr] = col0 + 1
            nzval[ptr] = oneT
            ptr += 1
        else
            c_idx = (((col0 >> s_q) & 1) << 1) | ((col0 >> s_t) & 1) + 1
            base = (col0 & ~op_mask) + 1
            for k in 1:4
                val = mat[row_order[k], c_idx]
                if !iszero(val)
                    rowval[ptr] = base + row_offsets[k]
                    nzval[ptr] = val
                    ptr += 1
                end
            end
        end
    end
    colptr[dim + 1] = ptr
    resize!(rowval, ptr - 1)
    resize!(nzval, ptr - 1)
    return sa.SparseMatrixCSC{T,Int}(dim, dim, colptr, rowval, nzval)
end

function hilbert3(N::Int, mat::AbstractMatrix, first_qubit::Int)
    third_qubit = first_qubit + 2
    (1 <= first_qubit && third_qubit <= N) ||
        throw(ArgumentError("three-qubit block $(first_qubit):$(third_qubit) exceeds 1:$N"))
    size(mat) == (8, 8) || throw(ArgumentError("hilbert3 requires an 8×8 matrix"))

    left = first_qubit > 1 ? sa.sparse(ComplexF64, la.I, 1 << (first_qubit - 1), 1 << (first_qubit - 1)) : nothing
    right = third_qubit < N ? sa.sparse(ComplexF64, la.I, 1 << (N - third_qubit), 1 << (N - third_qubit)) : nothing
    acc = sa.sparse(ComplexF64.(mat))
    left !== nothing && (acc = kron(left, acc))
    right !== nothing && (acc = kron(acc, right))
    return acc
end

function __measurement_hilbert(N::Int, name::String, qubit::Int)
    rname = _resolve_measurement_name(name)
    return hilbert(N, _measurement_mat(rname), qubit)
end

function sa.sparse(ops::Vector{<:QuantumOps})
    N = get_N(ops)
    return prod(o.expand(N) for o in reverse(ops))
end

hilbert(ops::Union{_OpList, AbstractVector{Any}}) = sa.sparse(_as_ops(ops))

"""
    string_to_matrix(list_of_operators::String)

Convert a comma-separated string of gate names (e.g. `"Z,Z,RX(0.2)"`) into a
sparse Kronecker-product matrix.
"""
function string_to_matrix(list_of_operators::String)
    ops_str = split(list_of_operators, ',')
    return foldl(kron, (sa.sparse(gates(s)) for s in ops_str))
end

"""
    expand_multi_op(list_of_operators::String, qubits_applied::Vector{Int}, N::Int)

Embed a product of single-qubit operators in an `N`-qubit register, with
identity on all other qubits. Pair each comma-separated operator with an entry
of `qubits_applied`; for example, `"X,Z"` on `[1, 3]` gives `X ⊗ I ⊗ Z` when
`N=3`. Qubit 1 is the most significant tensor factor.
"""
function expand_multi_op(list_of_operators::String, qubits_applied::Vector{Int}, N::Int)
    ops_str = split(list_of_operators, ',')
    length(qubits_applied) == length(ops_str) ||
        throw(DimensionMismatch("qubit count ($(length(qubits_applied))) does not match operator count ($(length(ops_str)))"))
    factors = Vector{Any}(undef, N)
    I2 = sa.sparse(gate.I)
    fill!(factors, I2)
    for (op_s, q) in zip(ops_str, qubits_applied)
        1 <= q <= N || throw(ArgumentError("qubit index $q out of range 1:$N"))
        factors[q] = sa.sparse(gates(op_s))
    end
    return foldl(kron, factors)
end

expand_multi_op(list_of_operators::String, qubit::Int, N::Int) =
    expand_multi_op(list_of_operators, [qubit], N)

"""
    get_operator(observable, qubits, N)
    get_operator(observable, N)
    get_operator(observable)

Construct the sparse matrix representation of a single- or multi-qubit operator
specification (comma-separated string or vector of strings).
"""
function get_operator(list_of_operators::Union{String,Vector{String}}, qubits_applied::Vector{Int}, N::Int)
    s = list_of_operators isa Vector{String} ? join(list_of_operators, ",") : list_of_operators
    return expand_multi_op(s, qubits_applied, N)
end

function get_operator(list_of_operators::Union{String,Vector{String}}, qubit::Int, N::Int)
    s = list_of_operators isa Vector{String} ? join(list_of_operators, ",") : list_of_operators
    return expand_multi_op(s, [qubit], N)
end

function get_operator(observable::Union{String,Vector{String}}, N::Int)
    s = observable isa Vector{String} ? join(observable, ",") : observable
    return string_to_matrix(join(fill(s, N), ","))
end

function get_operator(observable::Union{String,Vector{String}})
    s = observable isa Vector{String} ? join(observable, ",") : observable
    return string_to_matrix(s)
end

# =============================================================================
# `*` operator shorthands
# =============================================================================

*(o::QuantumOps, state::AbstractVector) = apply(state, o)
*(o::QuantumOps, rho::AbstractMatrix) = apply(rho, o)
*(o::QuantumOps, psi::it.MPS) = apply(psi, o)
*(tensor::its.ITensor, psi::it.MPS) = it.apply(tensor, psi)

*(spec::Tuple, state::AbstractVector) = apply(state, Op(spec...))
*(specs::AbstractVector{<:Tuple}, state::AbstractVector) = apply(state, specs)

*(spec::Tuple, rho::AbstractMatrix) = apply(rho, Op(spec...))
*(specs::AbstractVector{<:Tuple}, rho::Union{Matrix,sa.SparseMatrixCSC,la.Hermitian}) = apply(rho, specs)

*(spec::Tuple, psi::it.MPS) = apply(psi, Op(spec...))
*(specs::AbstractVector{<:Tuple}, psi::it.MPS) = apply(psi, specs)
