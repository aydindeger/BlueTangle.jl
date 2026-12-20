# Fault-tolerant Steane gadgets: state preparation, Hamming-decoded destructive
# logical readout, magic-state T consumption, and Knill-style logical teleportation.

"""
    steane_prepare(basis::Symbol=:zero; blocks=1, backend=:statevector,
                   noise=false, prep_error=0.0, measurement_error=0.0,
                   fault=nothing, max_rounds=6, max_attempts=20)

Prepare independent logical |0⟩ or |+⟩ Steane blocks using physical product
preparation followed by verified Shor syndrome extraction and recovery.
"""
function steane_prepare(basis::Symbol=:zero; blocks::Int=1,
                        backend::Symbol=:statevector,
                        noise::Union{Bool,NoiseModel}=false,
                        prep_error::Real=0.0, measurement_error::Real=0.0,
                        fault=nothing, max_rounds::Int=6, max_attempts::Int=20)
    basis in (:zero, :plus) || throw(ArgumentError("basis must be :zero or :plus"))
    backend in (:statevector, :tensor) || throw(ArgumentError("backend must be :statevector or :tensor"))
    _qec_check_error_probabilities(prep_error, measurement_error)
    code = steane_code(blocks)
    state = zero_state(backend === :statevector ? code.n : N_MPS(code.n))
    trace = NamedTuple[]
    context = (stage=:data_prep, round=0, check=0, attempt=0)
    for q in 1:code.n
        state, _ = _qec_run_location(state, Op("I", q; noisy=false), context, trace;
                                     kind=:prep, prep_error=prep_error, fault=fault)
    end
    if basis === :plus
        context = (stage=:data_basis, round=0, check=0, attempt=0)
        for q in 1:code.n
            state, _ = _qec_run_location(state, Op("H", q), context, trace;
                                         noise=noise, fault=fault)
        end
    end
    result = _shor_qec_round(code, state, trace; noise=noise, prep_error=prep_error,
                             measurement_error=measurement_error, fault=fault,
                             max_rounds=max_rounds, max_attempts=max_attempts)
    return merge(result, (basis=basis,))
end

"""
    steane_readout(bits::AbstractVector)

Decode seven physical Z- or X-measurement bits from one Steane block via the
[7,4,3] Hamming parity checks. Return `(outcome, bits, corrected_bits, syndrome, corrected_qubit)`.
"""
function steane_readout(bits::AbstractVector)
    length(bits) == 7 || throw(DimensionMismatch("Steane readout requires seven bits"))
    all(b -> b == 0 || b == 1, bits) || throw(ArgumentError("readout bits must be zero or one"))
    word = Int.(bits)
    s1 = word[1] ⊻ word[2] ⊻ word[3] ⊻ word[4]
    s2 = word[1] ⊻ word[2] ⊻ word[5] ⊻ word[6]
    s3 = word[1] ⊻ word[3] ⊻ word[5] ⊻ word[7]
    syndrome = Int[s1, s2, s3]
    qubit = _steane_syndrome_qubit(s1, s2, s3)
    corrected = copy(word)
    qubit != 0 && (corrected[qubit] ⊻= 1)
    return (outcome=mod(sum(corrected), 2), bits=word, corrected_bits=corrected,
            syndrome=syndrome, corrected_qubit=qubit)
end

_qec_join_magic(state::AbstractVector, magic::AbstractVector) = kron(state, magic)
function _qec_join_magic(state::it.MPS, magic::it.MPS)
    resource = it.replace_siteinds(it.sim(it.linkinds, magic), N_MPS(7))
    return it.MPS(vcat(collect(deepcopy(state)), collect(resource)))
end

function _qec_check_steane_register(code::StabilizerCode, state, block::Int)
    steane_decoder(code)
    get_N(state) == code.n || throw(DimensionMismatch("expected $(code.n) encoded data qubits"))
    1 <= block <= code.k || throw(ArgumentError("block must be between 1 and $(code.k)"))
    magnitude = la.norm(state)
    (isfinite(magnitude) && magnitude > 0) ||
        throw(ArgumentError("the input state must have finite positive norm"))
    return nothing
end

function _qec_readout_block(state, wires, trace, context;
                            noise=false, measurement_error=0.0, fault=nothing, cutoff=nothing)
    bits = Int[]
    for q in wires
        state, bit = _qec_run_location(state, Op("MZ", q), context, trace;
                                       kind=:measure, noise=noise,
                                       measurement_error=measurement_error, fault=fault, cutoff=cutoff)
        push!(bits, bit)
        bit == 1 && (state = apply(state, Op("X", q; noisy=false)))
    end
    return state, steane_readout(bits)
end

"""
    steane_measure(code, state; block=1, basis=:Z, noise=false,
                   measurement_error=0.0, fault=nothing, cutoff=nothing)

Destructively measure logical Z or X on one Steane block using seven physical
measurements and classical Hamming decoding.
"""
function steane_measure(code::StabilizerCode, state::Union{AbstractVector,it.MPS};
                        block::Int=1, basis::Symbol=:Z, noise::Union{Bool,NoiseModel}=false,
                        measurement_error::Real=0.0, fault=nothing, cutoff::Union{Nothing,Real}=nothing)
    _qec_check_steane_register(code, state, block)
    basis in (:X, :Z) || throw(ArgumentError("Steane destructive readout supports basis=:X or :Z"))
    _qec_check_error_probabilities(0.0, measurement_error)
    psi = la.normalize(deepcopy(state))
    wires = (7 * (block - 1) + 1):(7 * block)
    trace = NamedTuple[]
    if basis === :X
        context = (stage=:readout_basis, round=0, check=block, attempt=0)
        for q in wires
            psi, _ = _qec_run_location(psi, Op("H", q), context, trace;
                                       noise=noise, fault=fault, cutoff=cutoff)
        end
    end
    context = (stage=:readout, round=0, check=block, attempt=0)
    psi, result = _qec_readout_block(psi, wires, trace, context;
                                     noise=noise, measurement_error=measurement_error,
                                     fault=fault, cutoff=cutoff)
    remaining = setdiff(collect(1:code.n), wires)
    psi = reduce_and_relabel_qubits(psi, remaining)
    return merge((state=psi,), result, (trace=trace,))
end

"""
    steane_t(code, state, magic; block=1, dagger=false, noise=false,
             measurement_error=0.0, fault=nothing, cutoff=nothing)

Apply logical T (or T† when `dagger=true`) by consuming a seven-qubit encoded
magic state `|A_L⟩` (or `|A†_L⟩`).
"""
function steane_t(code::StabilizerCode, state::Union{AbstractVector,it.MPS},
                  magic::Union{AbstractVector,it.MPS}; block::Int=1, dagger::Bool=false,
                  noise::Union{Bool,NoiseModel}=false, measurement_error::Real=0.0,
                  fault=nothing, cutoff::Union{Nothing,Real}=nothing)
    _qec_check_steane_register(code, state, block)
    get_N(magic) == 7 || throw(DimensionMismatch("the magic resource must be one seven-qubit Steane block"))
    (state isa it.MPS) == (magic isa it.MPS) ||
        throw(ArgumentError("data and magic must use the same state representation"))
    magnitude = la.norm(magic)
    (isfinite(magnitude) && magnitude > 0) ||
        throw(ArgumentError("the magic resource must have finite positive norm"))
    _qec_check_error_probabilities(0.0, measurement_error)
    psi = _qec_join_magic(la.normalize(state), la.normalize(magic))
    trace = NamedTuple[]
    context = (stage=:t_cnot, round=0, check=block, attempt=0)
    for q in 1:7
        psi, _ = _qec_run_location(psi, Op("CX", 7 * (block - 1) + q, code.n + q), context, trace;
                                   noise=noise, fault=fault, cutoff=cutoff)
    end
    context = (stage=:t_readout, round=0, check=block, attempt=0)
    psi, result = _qec_readout_block(psi, (code.n + 1):(code.n + 7), trace, context;
                                     noise=noise, measurement_error=measurement_error,
                                     fault=fault, cutoff=cutoff)
    psi = reduce_and_relabel_qubits(psi, collect(1:code.n))
    if result.outcome == 1
        context = (stage=:t_correction, round=0, check=block, attempt=0)
        for q in (7 * (block - 1) + 1):(7 * block)
            psi, _ = _qec_run_location(psi, Op(dagger ? "S" : "SD", q), context, trace;
                                       noise=noise, fault=fault, cutoff=cutoff)
        end
    end
    return merge((state=psi,), result, (trace=trace,))
end

"""
    steane_teleport(code, state; block=1, noise=false, prep_error=0.0,
                    measurement_error=0.0, fault=nothing, max_rounds=6,
                    max_attempts=20, cutoff=1e-12)

Teleport logical qubit `block` of a `steane_code` register onto a fresh
seven-qubit receiver using Knill-style encoded Bell teleportation.
"""
function steane_teleport(code::StabilizerCode, state::Union{AbstractVector,it.MPS};
                         block::Int=1, noise::Union{Bool,NoiseModel}=false,
                         prep_error::Real=0.0, measurement_error::Real=0.0,
                         fault=nothing, max_rounds::Int=6, max_attempts::Int=20,
                         cutoff::Real=1e-12)
    _qec_check_steane_register(code, state, block)
    (isfinite(cutoff) && cutoff >= 0) || throw(ArgumentError("cutoff must be finite and nonnegative"))
    trace = NamedTuple[]
    psi = la.normalize(state)
    state isa AbstractVector && (psi = to_MPS(psi, N_MPS(code.n); cutoff))
    for (component, basis) in ((:sender_prepare, :plus), (:receiver_prepare, :zero))
        prepared = _qec_call_with_trace(trace, (; component), fault) do callback
            steane_prepare(basis; noise, prep_error, measurement_error, max_rounds,
                           max_attempts, fault=callback)
        end
        psi = _qec_join_states(psi, to_MPS(prepared.state, N_MPS(7); cutoff=0.0))
    end

    source = (7 * (block - 1) + 1):(7 * block)
    sender = (code.n + 1):(code.n + 7)
    receiver = (code.n + 8):(code.n + 14)
    context(stage) = (component=:teleport, stage=stage, round=0, check=block, attempt=0)
    for (stage, controls, targets) in ((:bell_cnot, sender, receiver),
                                       (:teleport_cnot, source, sender))
        for (c, t) in zip(controls, targets)
            psi, _ = _qec_run_location(psi, Op("CX", c, t), context(stage), trace; noise, fault, cutoff)
        end
    end
    for q in source
        psi, _ = _qec_run_location(psi, Op("H", q), context(:readout_basis), trace; noise, fault, cutoff)
    end
    psi, x_readout = _qec_readout_block(psi, source, trace, context(:x_readout);
                                        noise, measurement_error, fault, cutoff)
    psi, z_readout = _qec_readout_block(psi, sender, trace, context(:z_readout);
                                        noise, measurement_error, fault, cutoff)

    for (readout, pauli, stage) in ((z_readout, "X", :x_correction), (x_readout, "Z", :z_correction))
        if readout.outcome == 1
            for q in receiver
                psi, _ = _qec_run_location(psi, Op(pauli, q), context(stage), trace; noise, fault, cutoff)
            end
        end
    end
    retained = vcat(setdiff(1:code.n, source), receiver)
    psi = reduce_and_relabel_qubits(psi, retained)
    if block != code.k
        psi = la.normalize(it.movesites(psi, ((code.n - 6):code.n) .=> source; cutoff))
    end
    output = state isa it.MPS ? psi : to_state(psi)
    return (state=output, x_readout=x_readout, z_readout=z_readout, trace=trace)
end
