@testset "Steane logical Clifford circuits" begin
    @test_throws ArgumentError steane_code(0)
    code = steane_code(2)
    @test (code.n, code.k, code.d, code.m) == (14, 2, 3, 12)
    @test code.logical_indices == [7, 14]
    # A complex entangled input detects wrong S/SD conventions and block order.
    logical = normalize(ComplexF64[1, 0.3+0.2im, -0.6im, -0.4+0.1im])
    encoded = code.encode(logical)
    @test code.decode(encoded) ≈ logical
    for q in 1:2, name in ("I", "X", "Y", "Z", "H", "S", "SD")
        actual = code.decode(code.apply(encoded, name, q))
        @test actual ≈ apply(logical, Op(name, q))
    end
    for (q, t) in ((1, 2), (2, 1)), name in ("CX", "CNOT", "CZ", "SWAP")
        actual = code.decode(code.apply(encoded, name, q, t))
        @test actual ≈ apply(logical, Op(name, q, t))
        @test all(op -> div(op.qubit-1, 7) != div(op.target_qubit-1, 7), code.ops(name, q, t))
    end
    algorithm = [Op("H", 2), Op("S", 1), Op("CX", 2, 1), Op("SD", 2)]
    @test code.decode(apply(encoded, code.ops(algorithm))) ≈ apply(logical, algorithm)
    @test_throws KeyError code.ops("T", 1)
    # Logical compilation must not silently drop a control or a custom matrix.
    for invalid in (Op("X", 1; control=2), Op("H", gate.S, 1), Op("X", gate.Z, 1))
        @test_throws ArgumentError code.ops(invalid)
        @test_throws ArgumentError code.ops([invalid])
        @test_throws ArgumentError code.apply(encoded, invalid)
    end
    custom = StabilizerCode(BlueTangle._STEANE_CHECKS, Dict(("custom_H", 1) => code.ops("H", 1)))
    @test custom.decode(custom.apply(custom.encode(), Op("custom_H", gate.H, 1))) ≈ plus_state(1)

    # Density and MPS paths exercise the same logical compilation on one block.
    single = steane_code()
    psi = normalize(ComplexF64[1, 0.2+0.5im])
    gates_logical = [Op("H", 1), Op("S", 1), Op("Y", 1)]
    target = apply(psi, gates_logical)
    rho = single.encode(psi * psi')
    @test single.decode(apply(rho, single.ops(gates_logical))) ≈ target * target'
    mps = single.encode(to_MPS(psi, N_MPS(1); cutoff=0.0))
    @test to_state(single.decode(apply(mps, single.ops(gates_logical)))) ≈ target
end

@testset "Steane block decoder" begin
    code = steane_code(2)
    decoder = steane_decoder(code)
    @test isempty(decoder(zeros(Int, code.m)))
    correction = only(decoder([1.0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0]))
    @test (correction.name, correction.qubit) == ("Y", 3)
    @test_throws DimensionMismatch decoder([0])
    @test_throws ArgumentError decoder(fill(2, code.m))
    @test_throws ArgumentError steane_decoder(StabilizerCode(["Z,Z,I", "I,Z,Z"]))
    reordered = StabilizerCode(reverse(BlueTangle._STEANE_CHECKS))
    @test_throws ArgumentError steane_decoder(reordered)

    # Independently calculate check anticommutation; every combination of one
    # Pauli per block must decode to precisely those physical errors.
    for q in 1:7, t in 8:14, a in ("X", "Y", "Z"), b in ("X", "Y", "Z")
        errors = [Op(a, q), Op(b, t)]
        bits = zeros(Int, code.m)
        for (i, row) in enumerate(code.stabilizers)
            factors = split(row, ",")
            bits[i] = mod(sum(factors[e.qubit] != "I" && factors[e.qubit] != e.name for e in errors), 2)
        end
        recovery = decoder(bits)
        @test [(e.name, e.qubit) for e in recovery] == [(a, q), (b, t)]
    end
end

@testset "Flagged Steane recovery" begin
    code = steane_code()
    encoded = code.encode(normalize(ComplexF64[1, 0.2+0.7im]))
    clean = steane_flag_round(encoded)
    @test !clean.repeated && isempty(clean.recovery)
    @test clean.syndrome == clean.flags == zeros(Int, 6)
    @test abs2(dot(encoded, clean.state)) ≈ 1
    @test [e.check for e in clean.trace] == repeat(1:6; inner=12)
    @test all(e.stage == :flagged && e.index == i for (i, e) in enumerate(clean.trace))

    # One incoming error and no internal fault must give the original block.
    correctable = [encoded]
    for q in 1:7, name in ("X", "Y", "Z")
        error = Op(name, q)
        damaged = apply(encoded, error)
        push!(correctable, damaged)
        result = steane_flag_round(damaged)
        @test result.repeated && all(iszero, result.flags)
        @test result.first_syndrome == result.syndrome == pauli_syndrome(code, error)
        @test [e.check for e in result.trace if e.stage == :repeat && e.kind == :measure] == 1:6
        correction = only(e.op for e in result.trace if e.stage == :recovery)
        @test (correction.name, correction.qubit, correction.noisy) == (name, q, true)
        @test abs2(dot(encoded, result.state)) ≈ 1
    end

    # A syndrome-ancilla fault after the second data CX spreads to the last
    # two data wires. For the last Z check only the flag calls for a repeat.
    for (check, cx, name, pair) in ((1, (8, 2), "X", (3, 4)), (6, (3, 8), "Z", (5, 7)))
        hook = e -> e.stage == :flagged && e.check == check &&
                    (e.op.qubit, e.op.target_qubit) == cx ? Op(name, 8) : Op[]
        result = steane_flag_round(encoded; fault=hook)
        @test result.repeated && findall(==(1), result.flags) == [check]
        @test all(iszero, result.first_syndrome) == (check == 6)
        @test result.syndrome == pauli_syndrome(code, [Op(name, q) for q in pair])
        @test [(op.name, op.qubit) for op in result.recovery] == [(name, q) for q in pair]
        @test abs2(dot(encoded, result.state)) ≈ 1
    end

    # With clean data a single fault can only occur during the first sweep.
    # Allow one residual Pauli. An X before MZ covers a flipped readout.
    audited = 0
    for event in clean.trace
        op = event.op
        wires = op.q == 1 ? (op.qubit,) : (op.qubit, op.target_qubit)
        choices = event.kind == :measure ? ("X",) : ("I", "X", "Y", "Z")
        for names in Iterators.product(ntuple(_ -> choices, op.q)...)
            all(==("I"), names) && continue
            errors = [Op(p, q) for (p, q) in zip(names, wires) if p != "I"]
            fault = e -> e.index == event.index ? errors : Op[]
            result = steane_flag_round(encoded; fault)
            @test any(psi -> abs2(dot(psi, result.state)) ≈ 1, correctable)
            if event.kind == :measure
                @test result.repeated && all(iszero, result.syndrome) && isempty(result.recovery)
            end
            audited += 1
        end
    end
    @test audited == 624

    mps = to_MPS(apply(encoded, Op("Y", 4)), N_MPS(7); cutoff=0.0)
    repaired = steane_flag_round(mps)
    @test repaired.state isa it.MPS
    @test abs2(inner(encoded, repaired.state)) ≈ 1
    @test_throws ArgumentError steane_flag_circuit(7)
    @test_throws DimensionMismatch steane_flag_round(zero_state(3))
    @test_throws ArgumentError steane_flag_round(encoded; prep_error=-0.1)
    @test_throws ArgumentError steane_flag_round(encoded; measurement_error=NaN)
end
