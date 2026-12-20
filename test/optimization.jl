@testset "Twirling preserves operated qubits" begin
    function unitary_of(ops, N)
        U = Matrix{ComplexF64}(I, 2^N, 2^N)
        for op in ops
            U = op.expand(N) * U
        end
        return U
    end

    Random.seed!(1307)
    for name in ("CX", "CNOT", "ECR"), (q, t) in ((1, 3), (3, 1))
        op = Op(name, q, t)
        expected = Matrix(op.expand(3))
        for _ in 1:32
            twirled = apply_twirl(op)
            result = unitary_of(twirled, 3)
            phase = tr(expected' * result) / 8
            @test abs(phase) ≈ 1
            @test result ≈ phase * expected
            @test all(g -> g === op || g.qubit in (q, t), twirled)
        end
    end

    controlled = Op("CX", 1, 2; control=3)
    @test only(apply_twirl(controlled)) === controlled
    @test !BlueTangle._is_cnot_like(controlled)
    custom = Op("CX", Matrix{ComplexF64}(I, 4, 4), 1, 2)
    @test only(apply_twirl(custom)) === custom
    @test !BlueTangle._is_cnot_like(custom)

    # The common sampling path must also leave Toffoli gates intact and twirl ECR gates.
    operations = [Op("H", 1), Op("X", 2), controlled]
    expected = apply(zero_state(3), operations)
    twirled_ops = BlueTangle._execution_ops(operations, Options(twirl=true))
    @test apply(twirled_ops; backend=:density_matrix) ≈ expected * expected'
    result = measure(operations, 400; options=Options(twirl=true), backend=:density_matrix)
    @test result.expect ≈ expect(expected, "Z") atol=0.15

    ecr_circuit = [Op("H", 1), Op("ECR", 1, 2), Op("RY(0.3)", 2)]
    ecr_twirled = BlueTangle._execution_ops(ecr_circuit, Options(twirl=true))
    @test length(ecr_twirled) == length(ecr_circuit) + 4
    @test apply(ecr_twirled; backend=:density_matrix) ≈ apply(ecr_circuit; backend=:density_matrix)
end

@testset "Conservative ideal gate cancellation" begin
    # optimize_simple must not mutate caller's layer vectors
    orig_layers = get_layers([Op("X", 1), Op("X", 1), Op("H", 2)])
    snapshot = [copy(l) for l in orig_layers]
    opt_layers = optimize_simple(orig_layers)
    @test length.(orig_layers) == length.(snapshot)
    @test length(opt_layers) == 1 && only(only(opt_layers)).name == "H"
    for name in ("X", "Y", "Z", "H")
        @test isempty(get_optimized_layers([Op(name, 1), Op(name, 1)]))
    end
    for name in ("S", "SX", "XSQRT")
        @test isempty(get_optimized_layers([Op(name, 1) for _ in 1:4]))
    end
    for name in ("CX", "CNOT", "CY", "CZ", "ECR", "SWAP", "FSWAP")
        @test isempty(get_optimized_layers([Op(name, 1, 2), Op(name, 1, 2)]))
    end

    conditional = ifOp("MZ", 1)
    function_op = OpF("function", identity)
    @test only(only(get_optimized_layers([conditional]))) === conditional
    @test only(only(get_optimized_layers([function_op]))) === function_op
    @test length(get_optimized_layers([Op("I", 1), function_op])) == 2

    # Labels are user-controlled; a label alone cannot establish an identity.
    custom = [Op("X", gate.X, 1), Op("X", gate.H, 1)]
    optimized = get_optimized_layers(custom)
    @test length(optimized) == 2
    @test apply(zero_state(1), vcat(optimized...)) ≈ minus_state(1)
    @test length(get_optimized_layers([Op("X", gate.H, 1), Op("X", gate.X, 1)])) == 2
    @test length(get_optimized_layers([Op("CX", gate.CX, 1, 2), Op("CX", gate.SWAP, 1, 2)])) == 2

    parameterized = Op("X", θ -> gates("RX($θ)"), 1)
    @test length(get_optimized_layers([parameterized, parameterized])) == 2
    @test length(get_optimized_layers([Op("X", 1; noisy=false), Op("X", 1; noisy=true)])) == 2
    @test isempty(get_optimized_layers([Op("X", 1; noisy=false), Op("X", 1; noisy=false)]))
end
