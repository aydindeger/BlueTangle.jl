# Two-ancilla Steane extraction, using the flag placement of Chao & Reichardt
# (https://arxiv.org/abs/1705.02329, Fig. 3b). The CNOT order matters for decoding.
_steane_support(check) = findall(!iszero, @view _STEANE_H_CHECKS[mod1(check, 3), :])

"""
    steane_flag_circuit(check; flagged=true)

Operations measuring one Steane stabilizer on wires 1:7. Start syndrome wire 8
and (if flagged) flag wire 9 in |0⟩. Checks 1:3 measure X on 1234, 1256, 1357
respectively and 4:6 measure Z on the same supports. MZ returns syndrome first.
"""
function steane_flag_circuit(check::Int; flagged::Bool=true)
    1 <= check <= 6 || throw(ArgumentError("Steane check must lie in 1:6"))
    a, b, c, d = _steane_support(check)
    s, f = 8, 9
    # X extraction interchanges control and target and exchanges the X/Z
    # preparation and measurement bases of both ancillas.
    xcheck = check <= 3
    h = xcheck ? s : f
    ops = Op[]
    (xcheck || flagged) && push!(ops, Op("H", h))
    for q in (flagged ? (a, f, b, c, f, d) : (a, b, c, d))
        push!(ops, xcheck ? Op("CX", s, q) : Op("CX", q, s))
    end
    (xcheck || flagged) && push!(ops, Op("H", h))
    push!(ops, Op("MZ", s))
    flagged && push!(ops, Op("MZ", f))
    return ops
end

function _steane_flag_recovery(syndrome, flags)
    # X checks locate the Z component, and conversely.
    z = _steane_syndrome_qubit(syndrome[1:3]...)
    x = _steane_syndrome_qubit(syndrome[4:6]...)
    xs, zs = (x,), (z,)
    check = findfirst(!iszero, flags)
    if check !== nothing
        # The dangerous pair on the last two data wires has the same syndrome
        # as one error outside this row. Its complement differs by a stabilizer.
        _, _, c, d = _steane_support(check)
        pair = _STEANE_H_CHECKS[:, c] .⊻ _STEANE_H_CHECKS[:, d]
        single = _steane_syndrome_qubit(pair...)
        check <= 3 && x == single && (xs = (c, d))
        check > 3 && z == single && (zs = (c, d))
    end
    # Apply just one noisy physical gate per affected wire.
    return Op[Op(q in xs ? (q in zs ? "Y" : "X") : "Z", q)
              for q in 1:7 if q in xs || q in zs]
end

"""
    steane_flag_round(state; noise=false, prep_error=0, measurement_error=0, fault=nothing)

Perform one active error-correction round on a single seven-wire Steane block.
Measure all six checks with flags. If any syndrome or flag bit is 1, remeasure
all six without flags and decode this fresh syndrome using the first flag.
Never postselect. Return the live data `state`, `first_syndrome`, `flags`,
`repeated`, final `syndrome`, applied `recovery` operations and location `trace`.

A fault-free round corrects a single incoming Pauli. On a clean encoded input
one circuit fault leaves at most a correctable error. Multiple faults (including
multiple flags) lie outside this guarantee. Ancillas are freshly prepared per
check. Gate noise also acts on recovery gates. As in `shor_qec_round`, the
optional `fault(location)` supplies Pauli operations on a location's operands.
"""
function steane_flag_round(state::Union{AbstractVector,it.MPS};
                           noise::Union{Bool,NoiseModel}=false, prep_error::Real=0.0,
                           measurement_error::Real=0.0, fault=nothing)
    get_N(state) == 7 || throw(DimensionMismatch("flag recovery requires seven data qubits"))
    _qec_check_error_probabilities(prep_error, measurement_error)
    n = la.norm(state)
    isfinite(n) && n > 0 || throw(ArgumentError("input must have finite positive norm"))
    trace = NamedTuple[]
    ancillas = state isa it.MPS ? zero_state(N_MPS(2)) : zero_state(2)
    joint = _qec_join_states(la.normalize(state), ancillas)
    first_syndrome, flags = zeros(Int, 6), zeros(Int, 6)
    repeated = false
    syndrome = first_syndrome
    for stage in (:flagged, :repeat)
        flagged = stage == :flagged
        if !flagged
            repeated = any(!iszero, first_syndrome) || any(!iszero, flags)
            repeated || break
            syndrome = zeros(Int, 6)
        end
        for check in 1:6
            context = (; stage, check)
            for q in 8:(flagged ? 9 : 8)
                joint, _ = _qec_run_location(joint, Op("I", q; noisy=false), context, trace;
                                             kind=:prep, prep_error, fault)
            end
            for op in steane_flag_circuit(check; flagged)
                kind = op.name == "MZ" ? :measure : :gate
                joint, bit = _qec_run_location(joint, op, context, trace;
                                               kind, noise, measurement_error, fault)
                if kind == :measure
                    record = op.qubit == 8 ? syndrome : flags
                    record[check] = bit
                    # The runner models a readout flip by X before MZ. Reset
                    # the measured eigenstate before the next preparation.
                    bit == 1 && (joint = apply(joint, Op("X", op.qubit; noisy=false)))
                end
            end
        end
    end
    state = reduce_and_relabel_qubits(joint, collect(1:7))
    recovery = _steane_flag_recovery(syndrome, flags)
    for op in recovery
        state, _ = _qec_run_location(state, op, (stage=:recovery, check=0), trace; noise, fault)
    end
    return (; state, first_syndrome, flags, repeated, syndrome, recovery, trace)
end
