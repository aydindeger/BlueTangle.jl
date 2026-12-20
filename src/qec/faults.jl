# Symbolic Pauli fault algebra: syndrome computation, Clifford propagation,
# and logical Pauli classification.

_qec_fault_ops(errors::Op) = (errors,)
_qec_fault_ops(errors::AbstractVector) = errors

function _qec_pauli_vector(errors, n::Integer)
    n >= 0 || throw(ArgumentError("nqubits must be nonnegative"))
    v = zeros(Int, 2n)
    for op in _qec_fault_ops(errors)
        (op isa Op && op.q == 1 && op.control == -2 && op.target_qubit == -1 &&
         op.name in ("I", "X", "Y", "Z") && op.mat isa AbstractMatrix &&
         isapprox(op.mat, gates(op.name); atol=1e-12, rtol=1e-12)) ||
            throw(ArgumentError("faults must be single-qubit I, X, Y, or Z operations without extra controls"))
        1 <= op.qubit <= n || throw(ArgumentError("fault qubits must be between 1 and $n"))
        op.name in ("X", "Y") && (v[op.qubit] ⊻= 1)
        op.name in ("Z", "Y") && (v[n + op.qubit] ⊻= 1)
    end
    return v
end

function _qec_pauli_syndrome(code::StabilizerCode, v::AbstractVector)
    n = code.n
    return mod.(code.generator[:, 1:n] * v[(n + 1):end] +
                code.generator[:, (n + 1):end] * v[1:n], 2)
end

"""
    pauli_syndrome(code::StabilizerCode, errors) -> Vector{Int}

Compute the syndrome of a physical Pauli fault without simulating a state.
"""
pauli_syndrome(code::StabilizerCode, errors::Union{Op,AbstractVector}) =
    _qec_pauli_syndrome(code, _qec_pauli_vector(errors, code.n))

"""
    propagate_pauli(errors, circuit; nqubits=nothing) -> Vector{Op}

Propagate a Pauli fault through a Clifford circuit (`U * E * U'`, up to global phase).
Supported gates: I, X, Y, Z, H, S, SD, CX/CNOT, CY, CZ, and SWAP.
"""
function propagate_pauli(errors::Union{Op,AbstractVector}, circuit::AbstractVector;
                         nqubits::Union{Nothing,Integer}=nothing)
    largest_qubit = 0
    for op in _qec_fault_ops(errors)
        op isa Op || throw(ArgumentError("faults must be Pauli operations"))
        largest_qubit = max(largest_qubit, op.qubit)
    end
    for op in circuit
        op isa Op || throw(ArgumentError("Pauli propagation requires unitary Clifford operations"))
        single = op.name in ("I", "X", "Y", "Z", "H", "S", "SD")
        pair = op.name in ("CX", "CNOT", "CY", "CZ", "SWAP")
        ((single || pair) && op.q == (single ? 1 : 2) && op.control == -2 &&
         op.mat isa AbstractMatrix && isapprox(op.mat, gates(op.name); atol=1e-12, rtol=1e-12)) ||
            throw(ArgumentError("unsupported Clifford operation: $(op.name)"))
        (op.qubit >= 1 && (single ? op.target_qubit == -1 : (op.target_qubit >= 1 && op.target_qubit != op.qubit))) ||
            throw(ArgumentError("Clifford operation has invalid qubit indices"))
        largest_qubit = max(largest_qubit, op.qubit, op.target_qubit)
    end
    n = isnothing(nqubits) ? largest_qubit : Int(nqubits)
    n >= largest_qubit || throw(ArgumentError("nqubits must include every operated qubit"))
    v = _qec_pauli_vector(errors, n)
    for op in circuit
        q, t = op.qubit, op.target_qubit
        if op.name == "SWAP"
            v[q], v[t] = v[t], v[q]
            v[n + q], v[n + t] = v[n + t], v[n + q]
        else
            _qec_conjugate_gate!(v, op.name, q, t)
        end
    end
    return Op[Op(name, q; noisy=false) for (name, q) in logical_vec_2_ops(v)]
end

"""
    logical_pauli(code::StabilizerCode, residual) -> (x=bits, z=bits)

Classify a zero-syndrome physical Pauli in the encoder's logical basis.
"""
function logical_pauli(code::StabilizerCode, residual::Union{Op,AbstractVector})
    v = _qec_pauli_vector(residual, code.n)
    all(iszero, _qec_pauli_syndrome(code, v)) ||
        throw(ArgumentError("logical Pauli classification requires zero syndrome"))
    n = code.n
    X, Z = code.info.logical_XZ_vecs
    x = mod.(Z[:, 1:n] * v[(n + 1):end] + Z[:, (n + 1):end] * v[1:n], 2)
    z = mod.(X[:, 1:n] * v[(n + 1):end] + X[:, (n + 1):end] * v[1:n], 2)
    return (x=Vector{Int}(x), z=Vector{Int}(z))
end
