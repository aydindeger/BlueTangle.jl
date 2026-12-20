# Noisy circuit-level QEC location runner and verified Shor syndrome extraction.

"""A heralded failure to obtain verified ancillas or a repeated syndrome within the requested bounds."""
struct QECProtocolFailure <: Exception
    message::String
end
Base.showerror(io::IO, failure::QECProtocolFailure) = print(io, failure.message)

function _qec_check_error_probabilities(prep_error::Real, measurement_error::Real)
    (isfinite(prep_error) && 0 <= prep_error <= 1 &&
     isfinite(measurement_error) && 0 <= measurement_error <= 1) ||
        throw(ArgumentError("preparation and measurement error probabilities must lie in [0,1]"))
    return nothing
end

function _qec_run_location(state, op::Op, context::NamedTuple, record::Vector;
                           kind::Symbol=:gate, noise::Union{Bool,NoiseModel}=false,
                           prep_error::Real=0.0, measurement_error::Real=0.0,
                           fault=nothing, offset::Int=0, cutoff::Union{Nothing,Real}=nothing)
    kind in (:gate, :prep, :measure) || throw(ArgumentError("unknown QEC location kind: $kind"))
    (cutoff === nothing || (isfinite(cutoff) && cutoff >= 0)) ||
        throw(ArgumentError("cutoff must be finite and nonnegative"))
    tensor_kwargs = state isa it.MPS && cutoff !== nothing ? (; cutoff=cutoff) : (;)
    location = merge(context, (index=length(record) + 1, kind=kind, op=op))

    local_op(o) = offset == 0 ? o : Op(o.name, o.mat, o.qubit - offset,
                                       o.target_qubit < 0 ? -1 : o.target_qubit - offset;
                                       noisy=o.noisy)
    function inject(psi)
        fault === nothing && return psi
        errors = fault(location)
        errors = errors isa Op ? [errors] : errors
        errors isa AbstractVector ||
            throw(ArgumentError("fault callback must return a Pauli Op or vector of them"))
        _qec_pauli_vector(errors, get_N(psi) + offset)
        operands = op.q == 1 ? (op.qubit,) : (op.qubit, op.target_qubit)
        all(e -> e.qubit in operands, errors) ||
            throw(ArgumentError("a location fault may only act on that location's operands"))
        for e in errors
            psi = apply(psi, local_op(e); tensor_kwargs...)
        end
        return psi
    end

    bit = nothing
    if kind === :gate
        state = apply(state, local_op(op); noise=noise, tensor_kwargs...)
        state = inject(state)
    elseif kind === :prep
        rand() < prep_error && (state = apply(state, Op("X", op.qubit - offset; noisy=false)))
        state = inject(state)
    else
        op.name == "MZ" || throw(ArgumentError("QEC measurement locations must use MZ"))
        rand() < measurement_error && (state = apply(state, Op("X", op.qubit - offset; noisy=false)))
        state = inject(state)
        state, measured = apply(state, local_op(op); track_measurements=true)
        bit = only(measured)
    end
    push!(record, merge(location, (outcome=bit,)))
    return state, bit
end

# Keep local wire numbers when a child gadget runs on its own register, while
# recording each location before its callback so a heralded abort retains its work.
function _qec_call_with_trace(f, trace, tags, fault)
    first = length(trace)
    function record_fault(location)
        event = merge(location, tags,
                      (index=first + location.index, local_index=location.index, outcome=nothing))
        push!(trace, event)
        return fault === nothing ? Op[] : fault(event)
    end
    result = f(record_fault)
    for (i, location) in enumerate(result.trace)
        trace[first + i] = merge(location, tags, (index=first + i, local_index=i))
    end
    return result
end

"""
    shor_syndrome_circuit(code::StabilizerCode, check::Int)

Return the physical locations `(kind, stage, op)` for one verified Shor
measurement of a Steane weight-four check using five ancilla wires `code.n+1:code.n+5`.
"""
function shor_syndrome_circuit(code::StabilizerCode, check::Int)
    steane_decoder(code)
    1 <= check <= code.m || throw(ArgumentError("check must lie between 1 and $(code.m)"))
    row = @view code.generator[check, :]
    support = Int[q for q in 1:code.n if row[q] != 0 || row[code.n + q] != 0]
    length(support) == 4 || throw(ArgumentError("Shor extraction requires a weight-four Steane check"))
    a = code.n .+ collect(1:4)
    v = code.n + 5
    circuit = NamedTuple[]
    for q in (code.n + 1):(code.n + 5)
        push!(circuit, (kind=:prep, stage=:cat_prep, op=Op("I", q; noisy=false)))
    end
    push!(circuit, (kind=:gate, stage=:cat_encode, op=Op("H", a[1])))
    for j in 2:4
        push!(circuit, (kind=:gate, stage=:cat_encode, op=Op("CX", a[1], a[j])))
    end
    push!(circuit, (kind=:gate, stage=:cat_verify, op=Op("CX", a[1], v)))
    push!(circuit, (kind=:gate, stage=:cat_verify, op=Op("CX", a[2], v)))
    push!(circuit, (kind=:measure, stage=:cat_verify, op=Op("MZ", v)))
    for (j, q) in enumerate(support)
        push!(circuit, (kind=:gate, stage=:coupling, op=Op(row[q] == 1 ? "CX" : "CZ", a[j], q)))
    end
    for q in a
        push!(circuit, (kind=:gate, stage=:cat_readout, op=Op("H", q)))
    end
    for q in a
        push!(circuit, (kind=:measure, stage=:cat_readout, op=Op("MZ", q)))
    end
    return circuit
end

_qec_join_states(data::AbstractVector, ancilla::AbstractVector) = kron(data, ancilla)
_qec_join_states(data::it.MPS, ancilla::it.MPS) = it.MPS(vcat(collect(deepcopy(data)), collect(deepcopy(ancilla))))
_qec_cat_zero(::AbstractVector) = zero_state(5)
_qec_cat_zero(::it.MPS) = zero_state(N_MPS(5))

function _qec_shor_check(code::StabilizerCode, state, circuit, round::Int, check::Int, record;
                         noise, prep_error, measurement_error, max_attempts::Int, fault)
    for attempt in 1:max_attempts
        context = (round=round, check=check, attempt=attempt)
        cat = _qec_cat_zero(state)
        verification = 1
        for entry in circuit[1:12]
            cat, bit = _qec_run_location(cat, entry.op, merge(context, (stage=entry.stage,)), record;
                                         kind=entry.kind, noise=noise, prep_error=prep_error,
                                         measurement_error=measurement_error, fault=fault, offset=code.n)
            entry.kind === :measure && (verification = bit)
        end
        verification == 1 && continue
        joint = _qec_join_states(state, cat)
        parity = 0
        for entry in circuit[13:end]
            joint, bit = _qec_run_location(joint, entry.op, merge(context, (stage=entry.stage,)), record;
                                           kind=entry.kind, noise=noise, prep_error=prep_error,
                                           measurement_error=measurement_error, fault=fault)
            if entry.kind === :measure
                parity ⊻= bit
                bit == 1 && (joint = apply(joint, Op("X", entry.op.qubit; noisy=false)))
            end
        end
        return reduce_and_relabel_qubits(joint, collect(1:code.n)), parity, attempt
    end
    throw(QECProtocolFailure("Shor cat verification failed after $max_attempts attempts (round $round, check $check)"))
end

"""
    shor_qec_round(code, state; noise=false, prep_error=0.0,
                   measurement_error=0.0, decoder=nothing, max_rounds=6,
                   max_attempts=20, fault=nothing)

Run a noisy, distance-three Shor error-correction gadget for independent Steane
blocks using verified 4-qubit cat ancillas and repeated syndrome extraction.
Return `(state, syndrome, history, attempts, trace)`.
"""
function shor_qec_round(code::StabilizerCode, state::Union{AbstractVector,it.MPS}; kwargs...)
    return _shor_qec_round(code, state, NamedTuple[]; kwargs...)
end

function _shor_qec_round(code::StabilizerCode, state::Union{AbstractVector,it.MPS}, record::Vector;
                         noise::Union{Bool,NoiseModel}=false, prep_error::Real=0.0,
                         measurement_error::Real=0.0, decoder=nothing,
                         max_rounds::Int=6, max_attempts::Int=20, fault=nothing)
    get_N(state) == code.n || throw(DimensionMismatch("Shor recovery requires $(code.n) data qubits"))
    _qec_check_error_probabilities(prep_error, measurement_error)
    max_rounds >= 2 || throw(ArgumentError("max_rounds must allow at least two syndrome rounds"))
    max_attempts >= 1 || throw(ArgumentError("max_attempts must be positive"))
    state_norm = la.norm(state)
    (isfinite(state_norm) && state_norm > 0) ||
        throw(ArgumentError("the input state must have finite positive norm"))
    state = la.normalize(state)
    default_decoder = steane_decoder(code)
    decoder = decoder === nothing ? default_decoder : decoder
    circuits = [shor_syndrome_circuit(code, check) for check in 1:code.m]
    history, attempts = Vector{Int}[], Vector{Int}[]
    for round in 1:max_rounds
        bits, counts = Int[], Int[]
        for check in 1:code.m
            state, bit, count = _qec_shor_check(code, state, circuits[check], round, check, record;
                                                noise=noise, prep_error=prep_error,
                                                measurement_error=measurement_error,
                                                max_attempts=max_attempts, fault=fault)
            push!(bits, bit)
            push!(counts, count)
        end
        push!(history, bits)
        push!(attempts, counts)
        if round >= 2 && bits == history[end - 1]
            recovery = _qec_recovery(bits, code.generator, decoder)
            recovery isa AbstractString && throw(ArgumentError(recovery))
            for op in (recovery isa Op ? [recovery] : recovery)
                op.name == "I" && continue
                physical = Op(op.name, op.qubit; noisy=true)
                context = (stage=:recovery, round=round, check=0, attempt=0)
                state, _ = _qec_run_location(state, physical, context, record;
                                             noise=noise, fault=fault)
            end
            return (state=state, syndrome=bits, history=history, attempts=attempts, trace=record)
        end
    end
    throw(QECProtocolFailure("Shor syndrome did not repeat in $max_rounds rounds"))
end
