# Built-in gate matrices, parameterized gate constructors, safe expression parser,
# and random circuit generators.

"""
    gate

Named tuple of common gate and projector matrices, accessed as `gate.H`,
`gate.CX`, and so on. One-qubit matrices are 2×2 and two-qubit matrices are 4×4.

Entries include the identity and Pauli matrices, H, S, T and their adjoints,
square roots of X, projectors `P0 = |0⟩⟨0|` and `P1 = |1⟩⟨1|`, controlled
gates, SWAP/ISWAP/FSWAP, ECR, and SYC. `CNOT` aliases `CX`, and
`SX = exp(im*pi/4)*RX(pi/2)`.
"""
const gate = (
    I       = [1.0 0.0; 0.0 1.0],
    X       = [0.0 1.0; 1.0 0.0],
    SX      = 0.5 * [1.0 + 1im 1.0 - 1im; 1.0 - 1im 1.0 + 1im], # exp(iπ/4) RX(π/2)
    XSQRT   = 0.5 * [1.0 + 1im 1.0 - 1im; 1.0 - 1im 1.0 + 1im],
    SXDG    = 0.5 * [1.0 - 1im 1.0 + 1im; 1.0 + 1im 1.0 - 1im], # exp(-iπ/4) RX(-π/2)
    SXD     = 0.5 * [1.0 - 1im 1.0 + 1im; 1.0 + 1im 1.0 - 1im],
    XSQRTDG = 0.5 * [1.0 - 1im 1.0 + 1im; 1.0 + 1im 1.0 - 1im],
    XSQRTD  = 0.5 * [1.0 - 1im 1.0 + 1im; 1.0 + 1im 1.0 - 1im],
    Y       = [0.0 -im; im 0.0],
    Z       = [1.0 0.0; 0.0 -1.0],
    H       = (1 / sqrt(2)) * [1.0 1.0; 1.0 -1.0],
    S       = [1.0 0.0; 0.0 im],
    SD      = [1.0 0.0; 0.0 -im],
    T       = [1.0 0.0; 0.0 cis(π / 4)],
    TD      = [1.0 0.0; 0.0 cis(-π / 4)],
    HSP     = (1 / sqrt(2)) * ComplexF64[1.0 -im; 1.0 im],      # H * S†
    HY      = (1 / sqrt(2)) * ComplexF64[1.0 im; 1.0 -im],      # H * S
    H2      = [0.5 0.5 0.5 0.5; 0.5 -0.5 0.5 -0.5; 0.5 0.5 -0.5 -0.5; 0.5 -0.5 -0.5 0.5],
    P0      = [1.0 0.0; 0.0 0.0],
    P1      = [0.0 0.0; 0.0 1.0],
    SP      = [0 1; 0 0],
    SM      = [0 0; 1 0],
    CX      = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 1.0; 0.0 0.0 1.0 0.0],
    CNOT    = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 1.0; 0.0 0.0 1.0 0.0],
    CY      = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 -im; 0.0 0.0 im 0.0],
    CZ      = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 -1.0],
    CS      = la.Diagonal([1, 1, 1, im]),
    CT      = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 cis(π / 4)],
    CTD     = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 cis(-π / 4)],
    CSD     = la.Diagonal([1.0, 1.0, 1.0, -im]),
    CI      = la.Diagonal([1.0, 1.0, 1.0, 1.0]),
    CH      = [1.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 1/sqrt(2) 1/sqrt(2); 0.0 0.0 1/sqrt(2) -1/sqrt(2)],
    SWAP    = [1.0 0.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 1.0],
    ISWAP   = [1.0 0.0 0.0 0.0; 0.0 0.0 im 0.0; 0.0 im 0.0 0.0; 0.0 0.0 0.0 1.0],
    FSWAP   = [1.0 0.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 1.0 0.0 0.0; 0.0 0.0 0.0 -1.0],
    SYC     = [1.0 0.0 0.0 0.0; 0.0 0.0 -im 0.0; 0.0 -im 0.0 0.0; 0.0 0.0 0.0 cis(-π / 6)],
    ECR     = (1 / sqrt(2)) * ComplexF64[0 1 0 im; 1 0 -im 0; 0 im 0 1; -im 0 1 0], # (IX - XY)/√2
    CCX     = [1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0;
               0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0;
               0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0;
               0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0;
               0.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0;
               0.0 0.0 0.0 0.0 0.0 1.0 0.0 0.0;
               0.0 0.0 0.0 0.0 0.0 0.0 0.0 1.0;
               0.0 0.0 0.0 0.0 0.0 0.0 1.0 0.0],
    CCZ     = [1.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0;
               0.0 1.0 0.0 0.0 0.0 0.0 0.0 0.0;
               0.0 0.0 1.0 0.0 0.0 0.0 0.0 0.0;
               0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0;
               0.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0;
               0.0 0.0 0.0 0.0 0.0 1.0 0.0 0.0;
               0.0 0.0 0.0 0.0 0.0 0.0 1.0 0.0;
               0.0 0.0 0.0 0.0 0.0 0.0 0.0 -1.0],
)

const one_qubit_gates = [
    "I", "X", "Y", "Z", "SX", "XSQRT", "SXDG", "SXD", "XSQRTDG", "XSQRTD",
    "H", "T", "S", "SD", "P", "U2", "U3",
]
const two_qubit_gates = [
    "CX", "CNOT", "CY", "CZ", "CP", "RXX", "RYY", "RZZ", "RXY",
    "GIVENS", "FSIM", "SWAP", "ISWAP", "FSWAP", "SYC", "ECR",
]
const gates_with_phase = [
    "P", "RX", "RY", "RZ", "U1", "U2", "U3",
    "CP", "GIVENS", "FSIM", "SWAPA", "RXX", "RYY", "RZZ", "RXY",
]
const _ONE_QUBIT_GATE_SET = Set(one_qubit_gates)
const _TWO_QUBIT_GATE_SET = Set(two_qubit_gates)
const _PHASE_GATE_SET = Set(gates_with_phase)
const _ALL_RANDOM_GATES = vcat(one_qubit_gates, two_qubit_gates)

# =============================================================================
# Parameterized gate matrices
# =============================================================================

"""
    _P(λ) = [1 0; 0 exp(im*λ)]
"""
_P(λ) = [1 0; 0 exp(im * λ)]

_RX(θ) = [cos(θ / 2) -im * sin(θ / 2);
          -im * sin(θ / 2) cos(θ / 2)]

_RY(θ) = [cos(θ / 2) -sin(θ / 2);
          sin(θ / 2)  cos(θ / 2)]

_RZ(θ) = [exp(-im * θ / 2) 0;
          0 exp(im * θ / 2)]

"""
    _U1(λ) = _P(λ)
"""
_U1(λ) = [1 0; 0 exp(im * λ)]

"""
    _U2(φ, λ) = (1/sqrt(2)) * [1 -exp(im*λ); exp(im*φ) exp(im*(φ + λ))]
"""
_U2(φ, λ) = (1 / sqrt(2)) * [1 -exp(im * λ); exp(im * φ) exp(im * (φ + λ))]

"""
    _U3(θ, φ, λ)
"""
_U3(θ, φ, λ) = [cos(θ / 2) -exp(im * λ) * sin(θ / 2);
                exp(im * φ) * sin(θ / 2) exp(im * (φ + λ)) * cos(θ / 2)]

const U1 = _U1
const U2 = _U2
const U3 = _U3

_CP(λ) = [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 exp(im * λ)]

_GIVENS(θ) = [1 0 0 0; 0 cos(θ) -sin(θ) 0; 0 sin(θ) cos(θ) 0; 0 0 0 1]

_FSIM(θ, φ) = [1 0 0 0; 0 cos(θ) -im * sin(θ) 0; 0 -im * sin(θ) cos(θ) 0; 0 0 0 exp(im * φ)]

_SWAPA(a) = 0.5 * [2.0 0 0 0;
                   0 1 + exp(im * π * a) 1 - exp(im * π * a) 0;
                   0 1 - exp(im * π * a) 1 + exp(im * π * a) 0;
                   0 0 0 2.0]

_RXX(ϕ) = [cos(ϕ) 0 0 -im * sin(ϕ);
           0 cos(ϕ) -im * sin(ϕ) 0;
           0 -im * sin(ϕ) cos(ϕ) 0;
           -im * sin(ϕ) 0 0 cos(ϕ)]

_RYY(ϕ) = [cos(ϕ) 0 0 im * sin(ϕ);
           0 cos(ϕ) -im * sin(ϕ) 0;
           0 -im * sin(ϕ) cos(ϕ) 0;
           im * sin(ϕ) 0 0 cos(ϕ)]

_RZZ(ϕ) = [exp(-im * ϕ / 2) 0 0 0;
           0 exp(im * ϕ / 2) 0 0;
           0 0 exp(im * ϕ / 2) 0;
           0 0 0 exp(-im * ϕ / 2)]

_RXY(ϕ) = [1 0 0 0;
           0 cos(ϕ) -im * sin(ϕ) 0;
           0 -im * sin(ϕ) cos(ϕ) 0;
           0 0 0 1]

const _parameterized_gates = Dict{String,Function}(
    "P" => _P, "RX" => _RX, "RY" => _RY, "RZ" => _RZ,
    "U1" => _U1, "U2" => _U2, "U3" => _U3, "CP" => _CP,
    "GIVENS" => _GIVENS, "SWAPA" => _SWAPA, "FSIM" => _FSIM,
    "RXX" => _RXX, "RYY" => _RYY, "RZZ" => _RZZ, "RXY" => _RXY,
)

# =============================================================================
# Safe numeric gate-expression parser & gate lookup
# =============================================================================

const _MEASUREMENT_NAMES = Set(["MZ", "M(Z)", "MX", "M(X)", "MY", "M(Y)", "MR", "M(R)"])

_is_it_measurement(name::AbstractString) = uppercase(String(name)) in _MEASUREMENT_NAMES

function _measurement_mat(name::AbstractString)
    u = uppercase(String(name))
    if u == "M(Z)" || u == "MZ"
        return gate.I
    elseif u == "M(X)" || u == "MX"
        return gate.H
    elseif u == "M(Y)" || u == "MY"
        return gate.HSP
    end
    throw(ArgumentError("unsupported measurement basis: $name"))
end

function _resolve_measurement_name(name::AbstractString)
    u = uppercase(String(name))
    return (u == "MR" || u == "M(R)") ? rand(("MX", "MY", "MZ")) : u
end

const _numeric_functions = Dict{Symbol,Function}(
    :+ => +, :- => -, :* => *, :/ => /, :^ => ^, :// => //,
    :sin => sin, :cos => cos, :tan => tan,
    :asin => asin, :acos => acos, :atan => atan,
    :sinh => sinh, :cosh => cosh, :tanh => tanh,
    :sqrt => sqrt, :cbrt => cbrt, :exp => exp, :ln => log,
    :log => log, :log2 => log2, :log10 => log10, :abs => abs,
    :sinpi => sinpi, :cospi => cospi,
)

# Parse Julia's familiar arithmetic syntax (including `2pi`), without ever calling `eval`.
function _numeric_value(expression)
    value = if expression isa Real && !(expression isa Bool)
        expression
    elseif expression === :pi || expression === :π
        pi
    elseif expression === :e || expression === :ℯ
        ℯ
    elseif expression isa Expr && expression.head === :call &&
           expression.args[1] isa Symbol && haskey(_numeric_functions, expression.args[1])
        f = _numeric_functions[expression.args[1]]
        arguments = map(_numeric_value, expression.args[2:end])
        applicable(f, arguments...) || throw(ArgumentError("Invalid numeric function arguments."))
        # Reproduce Julia's literal negative integer power lowering safely.
        f === (^) && length(arguments) == 2 && arguments[1] isa Integer && arguments[2] < 0 ?
            float(arguments[1]) ^ arguments[2] : f(arguments...)
    else
        throw(ArgumentError("Gate parameters accept only real arithmetic and supported numeric functions."))
    end
    value isa Real && isfinite(value) || throw(ArgumentError("Gate parameters must be finite real numbers."))
    return value
end

function _clean_name(op_name::AbstractString)
    idx = findfirst('(', op_name)
    prefix = idx === nothing ? op_name : SubString(op_name, firstindex(op_name), prevind(op_name, idx))
    return uppercase(strip(prefix))
end

_name_with_arg_bool(name::AbstractString) = _clean_name(name) in _PHASE_GATE_SET
_name_with_two_qubit_gates_bool(name::AbstractString) =
    (c = _clean_name(name); c in _TWO_QUBIT_GATE_SET || c == "SWAPA")

function _get_name_and_arguments(op_name0::AbstractString)
    name = strip(op_name0)
    op_name = _clean_name(name)
    op_name in _PHASE_GATE_SET || return op_name
    expression = try
        Meta.parse(name)
    catch
        throw(ArgumentError("Invalid gate parameter expression: $name"))
    end
    expression isa Expr && expression.head === :call && expression.args[1] isa Symbol &&
        uppercase(string(expression.args[1])) == op_name ||
        throw(ArgumentError("Expected a gate name followed by numeric parameters: $name"))
    arguments = map(_numeric_value, expression.args[2:end])
    applicable(_parameterized_gates[op_name], arguments...) ||
        throw(ArgumentError("Wrong number of parameters for $op_name."))
    argument_text = String(name[findfirst('(', name):end])
    return op_name, argument_text, arguments
end

"""
    gates(op_name::AbstractString, param_bool::Bool=false)

Return the matrix for a built-in, measurement-basis, or parameterized gate name
(e.g. `"H"`, `"CX"`, `"RX(pi/2)"`, `"U3(0.1,0.2,0.3)"`). When `param_bool=true`
on a parameterized gate, return `(matrix, argument_text, numeric_values)`.
"""
function gates(op_name::AbstractString, param_bool::Bool=false)
    clean_name = _clean_name(op_name)
    if haskey(_parameterized_gates, clean_name)
        _, arg_str, arg_vec = _get_name_and_arguments(op_name)
        res = _parameterized_gates[clean_name](arg_vec...)
        return param_bool ? (res, arg_str, arg_vec) : res
    end

    uppercase_name = uppercase(strip(op_name))
    if uppercase_name in ("M(Z)", "MZ", "M(R)", "MR", "RES")
        return gate.I
    elseif uppercase_name == "M(X)" || uppercase_name == "MX"
        return gate.H
    elseif uppercase_name == "M(Y)" || uppercase_name == "MY"
        return gate.HSP
    end

    sym = Symbol(uppercase_name)
    haskey(gate, sym) && return gate[sym]
    throw(ArgumentError("Gate $op_name not found."))
end

# =============================================================================
# Random gate and circuit generators
# =============================================================================

function _random_named_op(s::String, q::Int, target::Int=-1)
    if s in _PHASE_GATE_SET
        p1 = round(randn() * π, digits=2)
        if s == "U2" || s == "FSIM"
            p2 = round(randn() * π, digits=2)
            label = "$(s)($(p1),$(p2))"
            mat = _parameterized_gates[s](p1, p2)
        elseif s == "U3"
            p2 = round(randn() * π, digits=2)
            p3 = round(randn() * π, digits=2)
            label = "$(s)($(p1),$(p2),$(p3))"
            mat = _U3(p1, p2, p3)
        else
            label = "$(s)($(p1))"
            mat = _parameterized_gates[s](p1)
        end
        return target < 0 ? Op(label, mat, q) : Op(label, mat, q, target)
    end
    return target < 0 ? Op(s, q) : Op(s, q, target)
end

const _RANDOM_1Q_CHOICES = ("I", "X", "Y", "Z", "H", "S", "SX", "T", "P", "RX", "RY", "RZ")
const _RANDOM_1Q_PARAM = ("P", "RX", "RY", "RZ")
const _RANDOM_2Q_PARAM = ("CP", "GIVENS", "SWAPA", "RXX", "RYY", "RZZ", "RXY")

"""
    random_gate_1(N::Int) -> Op

Generate a random single-qubit gate acting on a randomly chosen qubit in `1:N`.
"""
function random_gate_1(N::Int)
    op_name = rand(_RANDOM_1Q_CHOICES)
    if op_name in _RANDOM_1Q_PARAM
        lambda = round(rand(), digits=2)
        name_return = "$(op_name)($(lambda)π)"
        return Op(name_return, _parameterized_gates[op_name](lambda * π), rand(1:N))
    end
    return Op(op_name, rand(1:N))
end

"""
    random_gate_2(N::Int) -> Op

Generate a random nearest-neighbor two-qubit gate acting on `(r, r+1)` for `r ∈ 1:N-1`.
"""
function random_gate_2(N::Int)
    op_name = rand(two_qubit_gates)
    r = rand(1:(N - 1))
    if op_name in _RANDOM_2Q_PARAM
        p1 = round(rand(), digits=2)
        return Op("$(op_name)($(p1)π)", _parameterized_gates[op_name](p1 * π), r, r + 1)
    elseif op_name == "FSIM"
        p1 = round(rand(), digits=2)
        p2 = round(rand(), digits=2)
        return Op("$(op_name)($(p1)π,$(p2)π)", _FSIM(p1 * π, p2 * π), r, r + 1)
    end
    return Op(op_name, r, r + 1)
end

"""
    random_gate(N::Int) -> Op

Generate a random single- or nearest-neighbor two-qubit gate on `N` qubits.
"""
random_gate(N::Int) = (N == 1 || rand(Bool)) ? random_gate_1(N) : random_gate_2(N)

"""
    random_ops(N, depth; measure_prob=0.0, measure_basis=["MX", "MY", "MZ"])

Generate `depth` layers of random single-qubit and nearest-neighbor two-qubit
gates on an open chain. Each unitary layer covers the qubits with disjoint gates.
After each layer, independently measure each qubit with probability
`measure_prob`, choosing its basis uniformly from `measure_basis`.

The returned vector contains both gates and measurements; `depth` counts unitary
layers, not individual operations. This uses the package's discrete gate family
and random rotation parameters, rather than Haar-random two-qubit unitaries.
"""
function random_ops(N::Int, depth::Int;
                    measure_prob::Float64=0.0,
                    measure_basis::Vector{String}=["MX", "MY", "MZ"])
    opList = QuantumOps[]
    for _ in 1:depth
        c = 1
        while c <= N
            s = c == N ? rand(one_qubit_gates) : rand(_ALL_RANDOM_GATES)
            if s in _ONE_QUBIT_GATE_SET
                push!(opList, _random_named_op(s, c))
                c += 1
            else
                push!(opList, _random_named_op(s, c, c + 1))
                c += 2
            end
        end
        if measure_prob > 0
            for i in 1:N
                rand() < measure_prob && push!(opList, Op(rand(measure_basis), i))
            end
        end
    end
    return opList
end

"""
    random_ops_len(N::Int, len::Int; measure_prob=0.0, measure_basis=["MX", "MY", "MZ"])

Generate `len` random single- or nearest-neighbor two-qubit gates on `N` qubits,
optionally inserting measurements with probability `measure_prob` per qubit after each gate.
"""
function random_ops_len(N::Int, len::Int;
                        measure_prob::Float64=0.0,
                        measure_basis::Vector{String}=["MX", "MY", "MZ"])
    opList = QuantumOps[]
    for _ in 1:len
        c = rand(1:N)
        s = c == N ? rand(one_qubit_gates) : rand(_ALL_RANDOM_GATES)
        if s in _ONE_QUBIT_GATE_SET
            push!(opList, _random_named_op(s, c))
        else
            c2 = c == 1 ? 1 : rand((1, -1))
            push!(opList, _random_named_op(s, c, c + c2))
        end
        if measure_prob > 0
            for i in 1:N
                rand() < measure_prob && push!(opList, Op(rand(measure_basis), i))
            end
        end
    end
    return opList
end

"""
    random_clifford(N::Int, len::Int; measure_prob=0.0, measure_basis=["MX", "MY", "MZ"])

Choose `len` gates independently from X, Y, Z, H, S, CNOT, SWAP, and CZ.
Two-qubit gates act on a randomly chosen adjacent pair; single-qubit gates act
on a random qubit. For `N=1`, only the one-qubit gates are used. This constructs
a random gate sequence, without sampling uniformly from the Clifford group.

After each gate, add a measurement with probability `measure_prob`, choosing
a random qubit and a basis uniformly from `measure_basis`. Measurements are
additional operations, so the returned vector can contain more than `len` entries.
"""
function random_clifford(N::Int, len::Int;
                         measure_prob::Float64=0.0,
                         measure_basis::Vector{String}=["MX", "MY", "MZ"])
    N > 0 || throw(ArgumentError("N must be positive."))
    ops = QuantumOps[]
    choices = N == 1 ? ("X", "Y", "Z", "H", "S") : ("X", "Y", "Z", "H", "S", "CNOT", "SWAP", "CZ")
    for _ in 1:len
        name = rand(choices)
        if name in ("CNOT", "SWAP", "CZ")
            r = rand(1:(N - 1))
            push!(ops, Op(name, r, r + 1))
        else
            push!(ops, Op(name, rand(1:N)))
        end
        if measure_prob > 0 && rand() < measure_prob
            push!(ops, ifOp(rand(measure_basis), rand(1:N)))
        end
    end
    return ops
end
