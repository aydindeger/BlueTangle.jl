@testset "Register and observable bounds" begin
    for state in (one_state(1), ComplexF64[0, 1], to_rho(one_state(1)))
        @test_throws DimensionMismatch born_measure_Z(2, state, 1)
        @test_throws DimensionMismatch expect(state, "CX")
        @test_throws ArgumentError expect(state, Op("Z", 0))
        @test_throws ArgumentError expect(state, Op("CX", 1, 2))
    end
    @test_throws DimensionMismatch born_measure_Z(2, one_state(1), 1, 2)
    @test_throws ArgumentError expect(CAMPSState(1), Op("X", 2))
    @test_throws ArgumentError expect(Measurement([1], 1), 0)
    @test_throws ArgumentError correlation(Measurement([1], 1), [2])
    @test_throws ArgumentError product_state([-1, 0])
    @test_throws ArgumentError product_state([0, 2])

    # Tensor networks can represent 72 sites, but a Julia array cannot have 2^72 entries.
    @test_throws ArgumentError zero_state(72)
    @test_throws ArgumentError hilbert(72, gate.X, 1)
    @test_throws ArgumentError BlueTangle._mitigate_probabilities(BigInt[0], [1.0], 72, Noise1("bit_flip", 0.1))
end

@testset "Numerical utilities" begin
    x = 1e9 .+ collect(0.0:4.0)
    a, b, se_a, se_b = linear_fit(x, 3 .+ 2 .* x)
    @test a ≈ 3
    @test b ≈ 2
    @test se_a == se_b == 0
    @test isnan(linear_fit([0.0, 1.0], [2.0, 4.0])[3])
    @test_throws ArgumentError linear_fit([1.0, 1.0], [0.0, 1.0])
    x = 1e3 .+ collect(0.0:5.0)
    coefficients = quadratic_fit(x, 2x.^2 + 3x .+ 4)
    @test size(coefficients) == (3, 1)
    @test coefficients ≈ reshape([2, 3, 4], 3, 1) atol=1e-3
    @test same_up_to_global_phase(ComplexF64[2, 0], ComplexF64[2im, 0])[1]
    @test !same_up_to_global_phase(ComplexF64[2, 0], ComplexF64[1im, 0])[1]

    rng = MersenneTwister(19)
    for N in 1:3
        matrix = randn(rng, ComplexF64, 2^N, 2^N)
        coefficients, nonzero, names = pauli_decomposition(matrix)
        @test pauli_reconstruction(coefficients, pauli_decomposition_tensor(N)) ≈ matrix
        @test pauli_reconstruction(nonzero, names) ≈ matrix
    end
    @test pauli_reconstruction(zeros(4), pauli_decomposition_tensor(1)) == zeros(2, 2)
    for _ in 1:10
        A, B = randn(rng, ComplexF64, 2, 2), randn(rng, ComplexF64, 2, 2)
        C = kron(A, B)
        a, b = kronecker_decomposition(C)
        @test kron(a, b) ≈ C
        U = Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q)
        alpha, beta, gamma, delta = zyz_decomposition(U)
        @test exp(im * alpha) * _RZ(beta) * _RY(gamma) * _RZ(delta) ≈ U
    end
end

@testset "Relabeling preserves operation data" begin
    custom = Op("custom", _RY(0.3), 1; noisy=false)
    relabeled, mapping = relabel_swap([Op("SWAP", 1, 2), custom])
    @test mapping == [2, 1]
    @test relabeled[1].qubit == 2
    @test relabeled[1].mat == custom.mat
    @test !relabeled[1].noisy
    variable = Op("rotation", _RY, 1)
    relabeled, _ = relabel_swap([Op("SWAP", 1, 2), variable])
    @test relabeled[1].mat === variable.mat
    @test relabeled[1].expand(2, 0.2) ≈ Op("RY(0.2)", 2).expand(2)

    channel = OpQC("custom damping", [[1.0 0; 0 sqrt(0.7)], [0 sqrt(0.3); 0 0]], 1)
    conditional = ifOp("MZ", 1, Op("I", 1), Op("X", 2))
    relabeled, _ = relabel_swap(QuantumOps[Op("SWAP", 1, 2), channel, conditional])
    @test relabeled[1] isa OpQC
    @test relabeled[1].qubit == 2
    @test relabeled[1].kraus == channel.kraus
    @test relabeled[2] isa ifOp
    @test relabeled[2].qubit == 2
    @test relabeled[2].if01[2][1].qubit == 1
    opaque = OpF("opaque", identity)
    @test_throws ArgumentError relabel_swap(QuantumOps[Op("SWAP", 1, 2), opaque])
    @test_throws ArgumentError relabel_swap([Op("SWAP", 1, 2; control=3)])
    fake_swap = Op("SWAP", kron(gate.X, gate.I), 1, 2)
    @test length(first(relabel_swap([fake_swap]))) == 1

    # Moving the absorbed SWAP to the end gives the same physical evolution.
    state = normalize(ComplexF64[1, 2im, -3, 1-im])
    original = QuantumOps[Op("SWAP", 1, 2), custom, channel]
    relabeled, _ = relabel_swap(original)
    @test apply(apply(state * state', relabeled), Op("SWAP", 1, 2)) ≈ apply(state * state', original)
end

@testset "Joint two-qubit Born measurement" begin
    for bits in ([0, 0], [1, 0], [0, 1], [1, 1])
        state = product_state(bits)
        result, outcome = born_measure_Z(2, state, 1, 2)
        @test result ≈ state
        @test outcome == 1 + bits[1] + 2bits[2]
    end
end

@testset "Refactor regression checks: adjoint, cumulants, RREF, hilbert, get_N" begin
    # Unicode '†' double-adjoint round-trip
    s_op = Op("S", 1)
    s_dag = s_op'
    @test s_dag.name == "S†"
    @test s_dag.mat ≈ gate.S'
    s_dag_dag = s_dag'
    @test s_dag_dag.name == "S"
    @test s_dag_dag.mat ≈ gate.S

    # Iterative O(n^2) cumulants_from_moments matches normal distribution (κ_k = 0 for k ≥ 3)
    # Moments of N(0, 1): E[X^(2k)] = (2k-1)!!, odd moments = 0
    moments_std_normal = [isodd(k) ? 0.0 : float(prod(1:2:(k - 1))) for k in 1:12]
    kappas = BlueTangle.cumulants_from_moments(moments_std_normal)
    @test length(kappas) == 12
    @test kappas[1] ≈ 0.0 atol=1e-12
    @test kappas[2] ≈ 1.0 atol=1e-12
    @test all(k -> abs(k) < 1e-9, kappas[3:12])

    # Non-mutating reduced_row_echelon
    M_orig = [1 0 1 1; 1 1 0 1; 0 1 1 0]
    M_copy = copy(M_orig)
    rref, r, _, _ = BlueTangle.reduced_row_echelon(M_orig)
    @test M_orig == M_copy
    @test r == 2
    @test BlueTangle.rank_of_rref(rref) == 2

    # Exact power-of-two get_N validation
    @test get_N(zeros(8)) == 3
    @test get_N(zeros(8, 8)) == 3
    @test_throws DimensionMismatch get_N(zeros(6))
    @test_throws DimensionMismatch get_N(zeros(6, 6))
    @test_throws DimensionMismatch get_N(zeros(4, 8))

    # Direct CSC hilbert matches exact Kronecker / projector construction
    I2 = Matrix{ComplexF64}(I, 2, 2)
    U1 = _U3(0.3, -0.7, 1.1)
    U2 = _FSIM(0.4, 0.9)
    @test Matrix(hilbert(4, U1, 3)) ≈ kron(I2, I2, U1, I2)
    @test Matrix(hilbert(4, U1, 4; control=2)) ≈
          kron(I2, gate.P0, I2, I2) + kron(I2, gate.P1, I2, U1)
    # Nonlocal 2q gate: verify against statevector local kernel on every computational basis state
    for (q, t) in ((1, 4), (4, 1), (2, 4), (3, 1))
        Hmat = hilbert(4, U2, q, t)
        for idx in 1:16
            e = zeros(ComplexF64, 16)
            e[idx] = 1.0
            @test Hmat * e ≈ apply(e, Op("fsim", U2, q, t)) atol=1e-13
        end
    end
    # Controlled nonlocal 2q gate
    Hc = hilbert(4, U2, 4, 2; control=1)
    for idx in 1:16
        e = zeros(ComplexF64, 16)
        e[idx] = 1.0
        @test Hc * e ≈ apply(e, Op("cfsim", U2, 4, 2; control=1)) atol=1e-13
    end
end
