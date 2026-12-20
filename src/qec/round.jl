# Ideal composable stabilizer QEC round (`qec_round`) across all four backends:
# statevector, MPS, density matrix, and CAMPS.

"""
    qec_round(code::StabilizerCode, state; decoder=nothing, kwargs...)

Measure the code's stabilizers ideally, apply a Pauli recovery, and return
`(state=corrected_data, syndrome=bits)`. The returned state contains exactly
`code.n` data qubits, so rounds can be interleaved with logical gates without
accumulating ancillas. Syndrome bits follow the input-generator order, with
zero for eigenvalue +1 and one for eigenvalue -1.

Statevectors, MPS, and `CAMPSState` sample a selective syndrome and return a
normalized pure state. Density matrices sum the recovered syndrome sectors
deterministically and return `syndrome=nothing`.

This is an ideal recovery operation using projectors `(I + (-1)^bit S)/2`.
Use `shor_qec_round` for noisy fault-tolerant syndrome extraction.
"""
function qec_round(code::StabilizerCode, state::Union{AbstractVector,it.MPS}; decoder=nothing)
    get_N(state) == code.n || throw(DimensionMismatch("an ideal QEC round requires $(code.n) data qubits"))
    state_norm = la.norm(state)
    (isfinite(state_norm) && state_norm > 0) ||
        throw(ArgumentError("the input state must have a finite, positive norm"))
    psi = la.normalize(state)
    bits = Int[]
    for row in eachrow(code.generator)
        pauli_ops = Op[Op(name, q; noisy=false) for (name, q) in logical_vec_2_ops(collect(row))]
        Spsi = apply(psi, pauli_ops)
        p_zero = clamp((1 + real(inner(psi, Spsi))) / 2, 0, 1)
        bit = Int(rand() >= p_zero)
        psi = _qec_project_pure(psi, Spsi, 1 - 2 * bit)
        push!(bits, bit)
    end
    return (state=code.correct(psi, bits; decoder=decoder), syndrome=bits)
end

_qec_project_pure(psi::AbstractVector, Spsi::AbstractVector, sign) = la.normalize(psi + sign * Spsi)

function _qec_project_pure(psi::it.MPS, Spsi::it.MPS, sign)
    projected = +(psi, sign * Spsi; alg="directsum")
    it.truncate!(projected; cutoff=0.0)
    return la.normalize(projected)
end

function qec_round(code::StabilizerCode, rho::AbstractMatrix; decoder=nothing)
    size(rho) == (1 << code.n, 1 << code.n) ||
        throw(DimensionMismatch("an ideal QEC round requires a $(code.n)-qubit density matrix"))
    trace_rho = real(la.tr(rho))
    (isfinite(trace_rho) && trace_rho > 0) ||
        throw(ArgumentError("the input density matrix must have a finite, positive trace"))

    recovered = zero(sa.sparse(rho))
    for (branch, bits) in _qec_project_density_sectors(code.stabilizers, code.n, rho, trace_rho)
        recovered += code.correct(branch, bits; decoder=decoder)
    end
    return (state=recovered, syndrome=nothing)
end

function qec_round(code::StabilizerCode, state::CAMPSState;
                   decoder=nothing,
                   cutoff::Real=1e-12,
                   maxdim::Union{Nothing,Int}=nothing,
                   disentangle::Bool=true,
                   nsweeps::Int=2)
    get_N(state) == code.n || throw(DimensionMismatch("an ideal QEC round requires $(code.n) data qubits"))
    state_norm = la.norm(state)
    (isfinite(state_norm) && state_norm > 0) ||
        throw(ArgumentError("the input state must have a finite, positive norm"))
    st = la.normalize(state)
    bits = Int[]
    n = code.n
    for row in eachrow(code.generator)
        x = BitVector(row[1:n] .== 1)
        z = BitVector(row[(n + 1):(2n)] .== 1)
        stab = _PauliString(Int8(1), x, z)
        bit = _camps_born_measure_pauli!(st, stab; cutoff=cutoff, maxdim=maxdim,
                                         disentangle=disentangle, nsweeps=nsweeps)
        push!(bits, bit)
    end
    return (state=code.correct(st, bits; decoder=decoder), syndrome=bits)
end
