# Step 12 — Fault-tolerant Steane state preparation with minimal ancillas
# Hayato Goto, Scientific Reports 6, 19578 (2016), Figs. 1–5
# https://pmc.ncbi.nlm.nih.gov/articles/PMC4728394/
#
# Implements Goto's single-ancilla |0_L⟩ verification (Fig. 1c) and two-ancilla
# Bell-state |H_L⟩ magic-state preparation (Fig. 3b), contrasts them with the
# conventional circuits (Figs. 1a, 1b, 3a), demonstrates logical R_Y(π/4)
# injection (Fig. 4), audits single two-qubit faults, and reproduces the error
# scaling and qubit-resource comparisons of Figs. 2 and 5.
# Local simulation only. Run from the repository root with
#   julia --project=. examples/qec/12_goto_steane_prep.jl
# Try plotq(prep_1c; labels=labels_1c) or plotq(prep_3b; labels=labels_3b) after running it.

using BlueTangle, LinearAlgebra, Random

# Editable benchmark parameters. Goto's noise model applies uniform 15-Pauli
# two-qubit depolarizing noise (probability pe/15 per nonidentity pair) after
# each two-qubit gate; preparations, one-qubit gates and measurements are ideal.
pe_cnot_grid = (2e-4, 5e-4, 1e-3)
pe_ry_grid = (5e-4, 1e-3)
cnot_trials = 200_000  # 10-CNOT sequences per (method, pe) for Fig. 2
ry_trials = 15_000     # 16-R_Y(π/4) sequences per (method, pe) for Fig. 5
seed = 2016

# =============================================================================
# 1. Goto's Steane [[7,1,3]] code and Fig. 1 |0_L⟩ preparation circuits
# =============================================================================

# Goto (Methods) orders the seven physical wires so the check generators are
# IIIXXXX, XXIIXXI, XIXIXIX and IIIZZZZ, ZZIIZZI, ZIZIZIZ. Swapping
# (1, 2, 3) <-> (5, 6, 7) recovers BlueTangle's built-in `steane_code()`.
goto_checks = [
    "I,I,I,X,X,X,X", "X,X,I,I,X,X,I", "X,I,X,I,X,I,X",
    "I,I,I,Z,Z,Z,Z", "Z,Z,I,I,Z,Z,I", "Z,I,Z,I,Z,I,Z",
]
goto_logicals = Dict{Any,Any}(
    ("X", 1)  => [Op("X", q) for q in 1:7],
    ("Z", 1)  => [Op("Z", q) for q in 1:7],
    ("Y", 1)  => vcat([Op("SD", q) for q in 1:7], [Op("X", q) for q in 1:7], [Op("S", q) for q in 1:7]),
    ("H", 1)  => [Op("H", q) for q in 1:7],
    ("S", 1)  => [Op("SD", q) for q in 1:7],
    ("SD", 1) => [Op("S", q) for q in 1:7],
)
code = StabilizerCode(goto_checks, goto_logicals; d=3)

# Verify wire-permutation equivalence with BlueTangle's steane_code().
let perm = [5, 6, 7, 4, 1, 2, 3], bt = steane_code()
    for (row_g, row_b) in zip(goto_checks, bt.stabilizers)
        @assert split(row_g, ",")[perm] == split(row_b, ",")
    end
end

# Hamming parity masks and O(1) CSS syndrome decoder for Goto's wire ordering.
# Wire q occupies bit (q - 1). Columns of H are:
#   q=1:(0,1,1)=3, q=2:(0,1,0)=2, q=3:(0,0,1)=1, q=4:(1,0,0)=4,
#   q=5:(1,1,1)=7, q=6:(1,1,0)=6, q=7:(1,0,1)=5.
const GOTO_H_MASKS = (0b1111000, 0b0110011, 0b1010101)
const GOTO_SYN_TO_QUBIT = (0, 3, 2, 1, 4, 7, 6, 5)
const GOTO_SYN_TO_BIT = (0, 1 << 2, 1 << 1, 1 << 0, 1 << 3, 1 << 6, 1 << 5, 1 << 4)

@inline function goto_syn3(v::UInt8)
    s1 = count_ones(v & UInt8(GOTO_H_MASKS[1])) & 1
    s2 = count_ones(v & UInt8(GOTO_H_MASKS[2])) & 1
    s3 = count_ones(v & UInt8(GOTO_H_MASKS[3])) & 1
    return (s1 << 2) | (s2 << 1) | s3
end
@inline goto_decode_bit(v::UInt8) = count_ones(v ⊻ UInt8(GOTO_SYN_TO_BIT[goto_syn3(v) + 1])) & 1
const GOTO_SITE = ntuple(q -> (8 | goto_syn3(UInt8(1 << (q - 1)))), 7)

function goto_decoder(bits::AbstractVector)
    zsite = GOTO_SYN_TO_QUBIT[(Int(bits[1]) << 2) | (Int(bits[2]) << 1) | Int(bits[3]) + 1]
    xsite = GOTO_SYN_TO_QUBIT[(Int(bits[4]) << 2) | (Int(bits[5]) << 1) | Int(bits[6]) + 1]
    recovery = Op[]
    if xsite != 0 && xsite == zsite
        push!(recovery, Op("Y", xsite; noisy=false))
    else
        xsite != 0 && push!(recovery, Op("X", xsite; noisy=false))
        zsite != 0 && push!(recovery, Op("Z", zsite; noisy=false))
    end
    return recovery
end

ket0L = Vector{ComplexF64}(code.encode(zero_state(1)))
ket1L = Vector{ComplexF64}(code.encode(one_state(1)))
ketH  = Vector{ComplexF64}(apply(zero_state(1), Op("RY(pi/4)", 1)))  # cos(π/8)|0⟩ + sin(π/8)|1⟩
ketHL = Vector{ComplexF64}(code.encode(ketH))
ketHbarL = Vector{ComplexF64}(code.encode(apply(one_state(1), Op("RY(pi/4)", 1))))

@assert apply(ketHL, code.ops("H", 1)) ≈ ketHL
@assert apply(ketHbarL, code.ops("H", 1)) ≈ -ketHbarL
@assert abs2(dot(ketHL, apply(ketHbarL, [Op("Y", q) for q in 1:7]))) ≈ 1

function drop_measured(state, keep, N)
    resets = [Op("RESET", q) for q in setdiff(1:N, keep)]
    return reduce_and_relabel_qubits(apply(state, resets), collect(keep))
end

shift_op(op::Op, off::Int) = op.q == 1 ?
    (op.control > 0 ? Op(op.name, op.mat, op.qubit + off, -1; control=op.control + off) :
                      Op(op.name, op.mat, op.qubit + off, -1)) :
    Op(op.name, op.mat, op.qubit + off, op.target_qubit + off)

# Non-fault-tolerant 8-CNOT |0_L⟩ encoder (Paetznick & Reichardt; top of Fig. 1).
zero_init = [Op("H", 2), Op("H", 3), Op("H", 4)]
zero_cnots = [
    Op("CX", 2, 1), Op("CX", 4, 6),
    Op("CX", 3, 7),
    Op("CX", 2, 5),
    Op("CX", 3, 1), Op("CX", 4, 7),
    Op("CX", 2, 6),
    Op("CX", 7, 5),
]
enc_zero = [zero_init; zero_cnots]
@assert abs2(dot(ket0L, apply(zero_state(7), enc_zero))) ≈ 1

# Verify Goto's key observation (p. 3): after the first 6 CNOTs, the seven
# stabilizers make every two-qubit error from those 6 gates equivalent to a
# single-qubit error, leaving only the last 2 CNOTs to create weight-2 X errors.
mid6 = apply(zero_state(7), [zero_init; zero_cnots[1:6]])
for s in ("Z,Z,Z,I,I,I,I", "X,X,I,I,X,I,I", "X,I,X,I,I,I,X",
          "I,I,I,X,I,X,X", "I,Z,I,I,Z,I,I", "I,I,I,Z,I,Z,I", "I,I,Z,Z,I,I,Z")
    @assert isapprox(real(dot(mid6, string_to_matrix(s) * mid6)), 1; atol=1e-12)
end

# Fig. 1a: conventional verification with 4 physical ancillas (11 qubits, 21 CNOTs).
# Measures IIIZZZZ, ZIIIIZZ, IZIIZIZ, IIZIZZI.
verif_1a = [
    Op("CX", 4, 8),  Op("CX", 5, 8),  Op("CX", 6, 8),  Op("CX", 7, 8),
    Op("CX", 1, 9),  Op("CX", 6, 9),  Op("CX", 7, 9),
    Op("CX", 2, 10), Op("CX", 5, 10), Op("CX", 7, 10),
    Op("CX", 3, 11), Op("CX", 5, 11), Op("CX", 6, 11),
    Op("MZ", 8), Op("MZ", 9), Op("MZ", 10), Op("MZ", 11),
]
prep_1a = [enc_zero; verif_1a]
labels_1a = [string.(1:7); "z4567"; "z167"; "z257"; "z356"]

# Fig. 1b: conventional verification with a logical |0_L⟩ ancilla (14 qubits, 23 CNOTs).
# Accepts iff the 7 ancilla bits satisfy all four Z-stabilizer parities of |0_L⟩.
prep_1b = [enc_zero; [shift_op(op, 7) for op in enc_zero];
           [Op("CX", q, q + 7) for q in 1:7]; Op.("MZ", 8:14)]
labels_1b = [string.(1:7); ["a$q" for q in 1:7]]
pass_1b(b) = (b[4] ⊻ b[5] ⊻ b[6] ⊻ b[7]) == 0 &&
             (b[1] ⊻ b[2] ⊻ b[5] ⊻ b[6]) == 0 &&
             (b[1] ⊻ b[3] ⊻ b[5] ⊻ b[7]) == 0 && iseven(sum(b))

# Fig. 1c: Goto's proposed verification with 1 physical ancilla (8 qubits, 11 CNOTs).
# Measures only ZIIIIZZ. Correlated Z errors from wire 8 are degenerate with
# single-qubit Z errors on |0_L⟩, while dangerous weight-2 X errors flip wire 8.
prep_1c = [enc_zero; Op("CX", 1, 8); Op("CX", 6, 8); Op("CX", 7, 8); Op("MZ", 8)]
labels_1c = [string.(1:7); "verif"]

for (circuit, N, accept) in ((prep_1a, 11, all ∘ Base.Fix1(map, iszero)),
                             (prep_1b, 14, pass_1b),
                             (prep_1c, 8,  b -> b == [0]))
    st, bits = apply(zero_state(N), circuit; track_measurements=true)
    @assert accept(bits) && abs2(dot(ket0L, drop_measured(st, 1:7, N))) ≈ 1
end

# Exhaustive single two-qubit fault audit on every CNOT of Fig. 1.
# An accepted block is fault-tolerant iff independent CSS Steane decoding restores |0_L⟩.
function audit_zero_prep(circuit, N, accept_fn)
    paulis = ("I", "X", "Y", "Z")
    rejected = accepted_ok = uncorrectable = 0
    for (j, op) in enumerate(circuit)
        op.q == 2 || continue
        for p1 in paulis, p2 in paulis
            p1 == "I" && p2 == "I" && continue
            fault = Op[]
            p1 != "I" && push!(fault, Op(p1, op.qubit))
            p2 != "I" && push!(fault, Op(p2, op.target_qubit))
            st, bits = apply(zero_state(N), [circuit[1:j]; fault; circuit[j+1:end]]; track_measurements=true)
            if accept_fn(bits)
                data = N == 7 ? st : drop_measured(st, 1:7, N)
                recovered = qec_round(code, data; decoder=goto_decoder).state
                if abs2(dot(ket0L, recovered)) ≈ 1
                    accepted_ok += 1
                else
                    uncorrectable += 1
                end
            else
                rejected += 1
            end
        end
    end
    return (; rejected, accepted_ok, uncorrectable)
end

println("1. Fig. 1 — Exhaustive single two-qubit fault audit for |0_L⟩ preparation")
for (label, circuit, N, accept_fn, expect_bad) in (
        ("Bare 8-CNOT encoder", enc_zero, 7,  _ -> true,            28),
        ("Fig. 1a (4 ancillas)", prep_1a, 11, b -> all(iszero, b),   0),
        ("Fig. 1b (|0_L⟩ anc)",  prep_1b, 14, pass_1b,               0),
        ("Fig. 1c (1 anc, Goto)", prep_1c, 8, b -> all(iszero, b),   0))
    r = audit_zero_prep(circuit, N, accept_fn)
    @assert r.uncorrectable == expect_bad
    stats = get_stats(circuit)
    println("  ", rpad(label, 23), "qubits=", rpad(N, 3), "CNOTs=", rpad(stats.cx_count, 3),
            "rejected=", rpad(r.rejected, 4), "ok=", rpad(r.accepted_ok, 4),
            "uncorrectable=", r.uncorrectable)
end

# =============================================================================
# 2. Exact Pauli-class channels, density-matrix cross-check, and Fig. 2 CNOT
# =============================================================================

# Symmetric 15-Pauli two-qubit depolarizing NoiseModel (Goto, p. 3).
function goto_noise(pe::Real)
    paulis = (gate.I, gate.X, gate.Y, gate.Z)
    kraus = Matrix{ComplexF64}[sqrt(1 - pe) * kron(gate.I, gate.I)]
    for P in paulis, Q in paulis
        P === gate.I && Q === gate.I && continue
        push!(kraus, sqrt(pe / 15) * kron(P, Q))
    end
    return NoiseModel(false, custom_noise(2, "goto15", kraus))
end

# Propagate all 15 Pauli pairs on every CNOT through the remaining Clifford gates
# into compressed 8-bit data classes (4-bit X class, 4-bit Z class) plus check bits.
function exact_zero_prep_channel(circuit, n_anc::Int; logical_anc::Bool=false)
    gates = [op for op in circuit if op.name != "MZ"]
    paulis = ("I", "X", "Y", "Z")
    gate_sigs = NTuple{15,Int}[]
    for (j, op) in enumerate(gates)
        op.q == 2 || continue
        rest = @view gates[j+1:end]
        sigs = Int[]
        for p1 in paulis, p2 in paulis
            p1 == "I" && p2 == "I" && continue
            err = Op[]
            p1 != "I" && push!(err, Op(p1, op.qubit))
            p2 != "I" && push!(err, Op(p2, op.target_qubit))
            prop = propagate_pauli(err, rest; nqubits = 7 + n_anc)
            e = 0
            for f in prop
                q = f.qubit
                if q <= 7
                    bit = GOTO_SITE[q]
                    f.name != "Z" && (e ⊻= bit)
                    f.name != "X" && (e ⊻= bit << 4)
                elseif f.name != "Z"
                    e ⊻= logical_anc ? (GOTO_SITE[q - 7] << 8) : (1 << q)
                end
            end
            push!(sigs, e)
        end
        push!(gate_sigs, Tuple(sigs))
    end
    nbits = logical_anc ? 12 : 8 + n_anc
    return function (pe::Real)
        prob = zeros(1 << nbits)
        prob[1] = 1.0
        tmp = similar(prob)
        w0, w1 = 1.0 - pe, pe / 15.0
        for sigs in gate_sigs
            @inbounds for i in 0:(length(prob) - 1)
                s = w0 * prob[i + 1]
                for g in sigs
                    s += w1 * prob[(i ⊻ g) + 1]
                end
                tmp[i + 1] = s
            end
            prob, tmp = tmp, prob
        end
        raw = prob[1:256]
        accepted = sum(raw)
        return (; accepted, dist = raw ./ accepted)
    end
end

chan_1a = exact_zero_prep_channel(prep_1a, 4)
chan_1b = exact_zero_prep_channel(prep_1b, 7; logical_anc=true)
chan_1c = exact_zero_prep_channel(prep_1c, 1)

@inline wrong_class(v::Int) = ((v >= 8) ⊻ ((v & 7) != 0)) ? 1 : 0

# Cross-check exact 256-class channel against full 8-qubit density-matrix evolution
# on Fig. 1c with BlueTangle's NoiseModel (`goto_noise`).
let pe_check = 1e-3
    rho8 = apply(Matrix(to_rho(zero_state(8))), prep_1c[1:end-1]; noise=goto_noise(pe_check))
    keep0 = Op("P0", gate.P0, 8; noisy=false)
    post = apply(rho8, keep0)
    acc_dm = real(tr(post))
    data_dm = partial_trace(post, fill(2, 8), [8]) / acc_dm
    words, weights = sample_exact(data_dm)
    err_dm = sum(w * goto_decode_bit(UInt8(sum(((word >> (7 - q)) & 1) << (q - 1) for q in 1:7)))
                 for (word, w) in zip(words, weights))
    c = chan_1c(pe_check)
    err_pauli = sum(c.dist[e + 1] for e in 0:255 if wrong_class(e & 15) == 1)
    @assert isapprox(acc_dm, c.accepted; atol=1e-12)
    @assert isapprox(err_dm, err_pauli; atol=1e-12)
    println("\nCross-checked Fig. 1c density matrix vs exact Pauli channel at pe=$pe_check: ",
            "P_acc=$(round(acc_dm; digits=6)), P_Xerr=$(round(err_dm; sigdigits=4))")
end

# Fig. 2 benchmark: 10 repeated logical CNOTs on the first qubits of two error-free
# logical Bell states, with Knill error-correcting teleportation after each CNOT.
@inline function noisy_transversal_cx(rng, x1::Int, z1::Int, x2::Int, z2::Int, pe::Float64)
    x2 ⊻= x1
    z1 ⊻= z2
    for q in 1:7
        if rand(rng) < pe
            r = rand(rng, 1:15)
            p1, p2, s = r >> 2, r & 3, GOTO_SITE[q]
            (p1 == 1 || p1 == 2) && (x1 ⊻= s)
            (p1 == 2 || p1 == 3) && (z1 ⊻= s)
            (p2 == 1 || p2 == 2) && (x2 ⊻= s)
            (p2 == 2 || p2 == 3) && (z2 ⊻= s)
        end
    end
    return x1, z1, x2, z2
end

@inline function draw_class(rng, cdf::Vector{Float64})
    idx = searchsortedfirst(cdf, rand(rng)) - 1
    return idx & 15, idx >> 4
end

@inline function knill_ec_class(rng, xc::Int, zc::Int, cdf0::Vector{Float64}, pe::Float64)
    xa0, za0 = draw_class(rng, cdf0)
    xb, zb = draw_class(rng, cdf0)
    xa, za = za0, xa0  # H_L |0_L⟩ -> |+_L⟩
    xa, za, xb, zb = noisy_transversal_cx(rng, xa, za, xb, zb, pe)
    xc, zc, xa, za = noisy_transversal_cx(rng, xc, zc, xa, za, pe)
    xb ⊻= wrong_class(xa) << 3
    zb ⊻= wrong_class(zc) << 3
    return xb, zb
end

function simulate_fig2(chan, n_qubits::Int, pe::Float64, trials::Int; seed::Int=seed)
    rng = MersenneTwister(seed)
    c = chan(pe)
    cdf = cumsum(c.dist); cdf[end] = 1.0
    fails = 0
    for _ in 1:trials
        x1 = z1 = x2 = z2 = 0
        for _ in 1:10
            x1, z1, x2, z2 = noisy_transversal_cx(rng, x1, z1, x2, z2, pe)
            x1, z1 = knill_ec_class(rng, x1, z1, cdf, pe)
            x2, z2 = knill_ec_class(rng, x2, z2, cdf, pe)
        end
        (wrong_class(x1) | wrong_class(z1) | wrong_class(x2) | wrong_class(z2)) != 0 && (fails += 1)
    end
    # Exact mean physical-qubit resource: 4 verified |0_L⟩ blocks per logical CNOT.
    return (; p_cnot = (fails / trials) / 10, resource = 4 * n_qubits / c.accepted, accepted = c.accepted)
end

println("\n2. Fig. 2 — Logical CNOT error probability and qubit resource ($cnot_trials × 10 CNOTs)")
println("  pe        Method             P_CNOT       α = P/pe²   Qubits")
fig2_results = Dict{Tuple{String,Float64},NamedTuple}()
for pe in pe_cnot_grid
    for (label, chan, nq) in (("Fig. 1a (4 anc)", chan_1a, 11),
                              ("Fig. 1b (|0_L⟩)", chan_1b, 14),
                              ("Fig. 1c (Goto)",  chan_1c, 8))
        res = simulate_fig2(chan, nq, pe, cnot_trials)
        fig2_results[label, pe] = res
        println("  ", rpad(pe, 10), rpad(label, 19),
                rpad(round(res.p_cnot; sigdigits=4), 13),
                rpad(round(res.p_cnot / pe^2; sigdigits=4), 12),
                round(res.resource; digits=3))
    end
end
let pe_hi = last(pe_cnot_grid), pe_lo = first(pe_cnot_grid)
    @assert fig2_results["Fig. 1c (Goto)", pe_hi].resource < fig2_results["Fig. 1a (4 anc)", pe_hi].resource <
            fig2_results["Fig. 1b (|0_L⟩)", pe_hi].resource
    # Quadratic O(pe²) scaling check (ratio should be near (pe_hi / pe_lo)^2)
    r_hi = fig2_results["Fig. 1c (Goto)", pe_hi].p_cnot
    r_lo = fig2_results["Fig. 1c (Goto)", pe_lo].p_cnot
    @assert r_lo < r_hi && isapprox((r_hi / pe_hi^2) / (r_lo / pe_lo^2), 1.0; rtol=0.35)
end

# =============================================================================
# 3. Magic-state preparation (Fig. 3a & Fig. 3b) and R_Y(π/4) gadget (Fig. 4)
# =============================================================================

# Fig. 4: non-Clifford R_Y(π/4) from |H⟩, C(XZ), MX -> m, and Z^m H^m.
# Note that XZ = -iY and H Z = R_Y(π/2), so m=0 yields R_Y(π/4) directly and
# m=1 yields H Z R_Y(-π/4) = R_Y(π/2) R_Y(-π/4) = R_Y(π/4).
cxz_mat = kron(gate.P0, gate.I) + kron(gate.P1, gate.X * gate.Z)
ry_physical = QuantumOps[
    Op("XZ", gate.X * gate.Z, 2, -1; control=1),
    Op("MX", 1; if0=Op("I", 2), if1=[Op("Z", 2), Op("H", 2)]),
]
for psi in (zero_state(1), one_state(1), plus_state(1), normalize(ComplexF64[0.3 - 0.4im, 0.7 + 0.5im]))
    target = apply(psi, Op("RY(pi/4)", 1))
    joint = apply(kron(ketH, psi), Op("CXZ", cxz_mat, 1, 2))
    b0 = normalize(drop_measured(apply(joint, [Op("H", 1), Op("P0", gate.P0, 1)]), [2], 2))
    b1 = apply(normalize(drop_measured(apply(joint, [Op("H", 1), Op("P1", gate.P1, 1)]), [2], 2)),
               [Op("Z", 1), Op("H", 1)])
    @assert abs2(dot(target, b0)) ≈ 1 && abs2(dot(target, b1)) ≈ 1
end

# Verify encoded Fig. 4 on two Steane blocks (14 qubits) and 16-fold periodicity.
let psi = normalize(ComplexF64[0.3 - 0.4im, 0.7 + 0.5im])
    @assert apply(psi, fill(Op("RY(pi/4)", 1), 16)) ≈ psi
    targetL = code.encode(apply(psi, Op("RY(pi/4)", 1)))
    jointL = apply(kron(ketHL, code.encode(psi)), [Op("CXZ", cxz_mat, q, q + 7) for q in 1:7])
    jointL, mbits = apply(jointL, [[Op("H", q) for q in 1:7]; Op.("MZ", 1:7)]; track_measurements=true)
    outL = drop_measured(jointL, 8:14, 14)
    isodd(sum(mbits)) && (outL = apply(outL, [code.ops("Z", 1); code.ops("H", 1)]))
    @assert abs2(dot(targetL, outL)) ≈ 1
end

# Fig. 3b: non-fault-tolerant 11-CNOT magic-state encoder + 2-qubit Bell-state H_L check.
magic_cnots = [
    Op("CX", 1, 6), Op("CX", 1, 7),
    Op("CX", 2, 1), Op("CX", 4, 5),
    Op("CX", 3, 7),
    Op("CX", 2, 6),
    Op("CX", 3, 5),
    Op("CX", 4, 7),
    Op("CX", 2, 5),
    Op("CX", 3, 1), Op("CX", 4, 6),
]
magic_enc = [Op("RY(pi/4)", 1); Op("H", 2); Op("H", 3); Op("H", 4); magic_cnots]
@assert abs2(dot(ketHL, apply(zero_state(7), magic_enc))) ≈ 1

bell_h_check = [
    Op("H", 8), Op("CX", 8, 9),
    Op("H", 1; control=8), Op("H", 2; control=8), Op("H", 3; control=8), Op("H", 4; control=8),
    Op("H", 5; control=9), Op("H", 6; control=9), Op("H", 7; control=9),
    Op("CX", 8, 9),
    Op("MX", 8), Op("MZ", 9),
]
prep_3b = [magic_enc; bell_h_check]
labels_3b = [string.(1:7); "bell+"; "bell0"]
let (st, bits) = apply(zero_state(9), prep_3b; track_measurements=true)
    @assert bits == [0, 0] && abs2(dot(ketHL, drop_measured(st, 1:7, 9))) ≈ 1
end

# Exhaustive single two-qubit fault audit of Fig. 3b (20 two-qubit gates × 15 Paulis = 300 faults).
P_code = ket0L * ket0L' + ket1L * ket1L'
P_accept_3b = kron(P_code, plus_state(1) * plus_state(1)', zero_state(1) * zero_state(1)')
target9_3b = kron(ketHL, plus_state(1), zero_state(1))

function audit_magic_prep()
    paulis = ("I", "X", "Y", "Z")
    # Control: magic encoder + ideal error detection WITHOUT the Bell-state H_L check.
    bad_without_h = 0
    for (j, op) in enumerate(magic_enc)
        op.q == 2 || continue
        for p1 in paulis, p2 in paulis
            p1 == "I" && p2 == "I" && continue
            fault = Op[]
            p1 != "I" && push!(fault, Op(p1, op.qubit))
            p2 != "I" && push!(fault, Op(p2, op.target_qubit))
            post = P_code * apply(zero_state(7), [magic_enc[1:j]; fault; magic_enc[j+1:end]])
            p = real(dot(post, post))
            p > 1e-12 && abs(abs2(dot(ketHL, post / sqrt(p))) - 1) > 1e-10 && (bad_without_h += 1)
        end
    end
    # Full Fig. 3b: magic encoder + Bell-state H_L check + ideal error detection.
    unitary = prep_3b[1:end-2]
    total = rejected = accepted_exact = bad = 0
    for (j, op) in enumerate(unitary)
        is_two = (op.q == 2) || (op.q == 1 && op.control > 0)
        is_two || continue
        w1 = op.q == 2 ? op.qubit : op.control
        w2 = op.q == 2 ? op.target_qubit : op.qubit
        for p1 in paulis, p2 in paulis
            p1 == "I" && p2 == "I" && continue
            total += 1
            fault = Op[]
            p1 != "I" && push!(fault, Op(p1, w1))
            p2 != "I" && push!(fault, Op(p2, w2))
            post = P_accept_3b * apply(zero_state(9), [unitary[1:j]; fault; unitary[j+1:end]])
            p = real(dot(post, post))
            if p < 1e-12
                rejected += 1
            elseif abs(abs2(dot(target9_3b, post / sqrt(p))) - 1) < 1e-10
                accepted_exact += 1
            else
                bad += 1
            end
        end
    end
    return (; bad_without_h, total, rejected, accepted_exact, bad)
end

# Fig. 3a: verified 7-qubit cat state (wires 1..7 = cat, wire 8 = verification)
# and single-round H_L projection circuit on 15 wires.
prep_3a_cat = [
    Op("H", 4),
    Op("CX", 4, 5),
    Op("CX", 4, 3), Op("CX", 5, 6),
    Op("CX", 3, 2), Op("CX", 6, 7),
    Op("CX", 2, 1), Op("CX", 7, 8),
    Op("CX", 1, 8),
    Op("MZ", 8),
]
labels_3a_cat = [["cat$q" for q in 1:7]; "verif"]
let (st, bit) = apply(zero_state(8), prep_3a_cat; track_measurements=true)
    @assert bit == [0] && abs2(dot(normalize(zero_state(7) + one_state(7)), drop_measured(st, 1:7, 8))) ≈ 1
end

# Audit all 8×15 = 120 single two-qubit faults in Fig. 3a's 7-qubit cat preparation:
# every accepted state must have X-error weight <= 1 (up to X^{⊗7}).
function audit_cat7()
    gates = prep_3a_cat[1:end-1]
    paulis = ("I", "X", "Y", "Z")
    rejected = ok = bad = 0
    for (j, op) in enumerate(gates)
        op.q == 2 || continue
        rest = @view gates[j+1:end]
        for p1 in paulis, p2 in paulis
            p1 == "I" && p2 == "I" && continue
            err = Op[]
            p1 != "I" && push!(err, Op(p1, op.qubit))
            p2 != "I" && push!(err, Op(p2, op.target_qubit))
            prop = propagate_pauli(err, rest; nqubits=8)
            verif_flip = any(f -> f.qubit == 8 && f.name != "Z", prop)
            if verif_flip
                rejected += 1
            else
                wx = count(f -> f.qubit <= 7 && f.name != "Z", prop)
                min(wx, 7 - wx) <= 1 ? (ok += 1) : (bad += 1)
            end
        end
    end
    return (; rejected, ok, bad)
end

audit3b = audit_magic_prep()
cat_audit = audit_cat7()
@assert audit3b.bad_without_h == 13 && audit3b.total == 300 && audit3b.bad == 0
@assert cat_audit.bad == 0

println("\n3. Figs. 3 & 4 — Magic-state preparation audits and logical R_Y(π/4)")
println("  Fig. 4  Physical and encoded Steane R_Y(π/4) verified on m ∈ {0,1}; R_Y(π/4)^16 = I.")
println("  Fig. 3a Verified 7-qubit cat audit (120 faults): rejected=$(cat_audit.rejected), ",
        "weight≤1=$(cat_audit.ok), bad=$(cat_audit.bad)")
println("  Fig. 3b Magic encoder + ED WITHOUT H_L check: $(audit3b.bad_without_h) single faults yield wrong logical state")
println("  Fig. 3b Full Goto prep + ED (300 faults): rejected=$(audit3b.rejected), ",
        "exact |H_L⟩=$(audit3b.accepted_exact), bad=$(audit3b.bad)")

# Exact 14-qubit statevector verification of the error-detecting Knill
# teleportation projection identity used in Fig. 5: expanding the Bell pair as
# |Φ⁺_L⟩ = (|0_L⟩_A|0_L⟩_B + |1_L⟩_A|1_L⟩_B)/√2, teleporting |ψ⟩ through
# (E_A ⊗ E_B)|Φ⁺_L⟩ with post-CNOT Pauli errors F_D ⊗ F_A accepts with
#   P_ED = ‖P_code (Z^{z(E_A) ⊻ z(F_D)} X^{x(E_A) ⊻ x(F_A)} |ψ⟩)‖²
# and outputs E_B P_code (Z^v X^u |ψ⟩) / √P_ED.
let EA = [Op("X", 2), Op("Z", 5)], EB = [Op("Y", 3)],
    FD = [Op("X", 1), Op("Z", 4)], FA = [Op("X", 6), Op("Z", 7)]
    psi = normalize(0.7 * ketHL +
                    0.5 * apply(ketHbarL, [Op("X", 2), Op("X", 6), Op("Z", 4), Op("Z", 5)]) +
                    0.5im * apply(ket0L, Op("X", 1)))
    pre = apply(psi, [Op("X", 2), Op("X", 6), Op("Z", 4), Op("Z", 5)])
    c0, c1 = dot(ket0L, pre), dot(ket1L, pre)
    p_ed = abs2(c0) + abs2(c1)
    out_exact = apply(normalize(c0 * ket0L + c1 * ket1L), EB)

    # Evaluate the exact Bell measurement amplitude for zero-syndrome outcomes
    # b_X = 0000000 (m_X = 0) and b_Z = 1111111 (m_Z = 1) on (data, A) = 1:14.
    tele_ops = [[Op("CX", q, q + 7) for q in 1:7]; FD;
                [shift_op(op, 7) for op in FA]; [Op("H", q) for q in 1:7]]
    # Basis index for |0000000⟩_D ⊗ |1111111⟩_A is 0b0000000_1111111 + 1 = 128.
    a0 = apply(kron(psi, apply(ket0L, EA)), tele_ops)[128] / sqrt(2)
    a1 = apply(kron(psi, apply(ket1L, EA)), tele_ops)[128] / sqrt(2)
    p_branch = abs2(a0) + abs2(a1)
    @assert isapprox(256 * p_branch, p_ed; atol=1e-12)
    out_b = apply(normalize(a0 * ket0L + a1 * ket1L), [EB; [Op("X", q) for q in 1:7]])
    @assert isapprox(abs2(dot(out_exact, out_b)), 1.0; atol=1e-12)
end

# =============================================================================
# 4. Fig. 5 benchmark: 16× logical R_Y(π/4) with Fig. 3a vs. Fig. 3b
# =============================================================================

const CNOTS_1C_TUP = ((2,1), (4,6), (3,7), (2,5), (3,1), (4,7), (2,6), (7,5), (1,8), (6,8), (7,8))
const BARE_0L_TUP  = ((2,1), (4,6), (3,7), (2,5), (3,1), (4,7), (2,6), (7,5))
const CAT7_TUP     = ((4,5), (4,3), (5,6), (3,2), (6,7), (2,1), (7,8), (1,8))
const MAGIC_TUP    = ((1,6), (1,7), (2,1), (4,5), (3,7), (2,6), (3,5), (4,7), (2,5), (3,1), (4,6))
const INIT_3B_VEC  = Vector{ComplexF64}(apply(zero_state(9),
    [Op("RY(pi/4)", 1), Op("H", 2), Op("H", 3), Op("H", 4), Op("H", 8)]))

@inline function sample_clifford_frame(rng, cnots, pe::Float64)
    x = UInt16(0); z = UInt16(0)
    for (c, t) in cnots
        xc = (x >> (c - 1)) & 1; zt = (z >> (t - 1)) & 1
        x ⊻= xc << (t - 1); z ⊻= zt << (c - 1)
        if rand(rng) < pe
            r = rand(rng, 1:15)
            p1, p2 = r >> 2, r & 3
            (p1 == 1 || p1 == 2) && (x ⊻= UInt16(1) << (c - 1))
            (p1 == 2 || p1 == 3) && (z ⊻= UInt16(1) << (c - 1))
            (p2 == 1 || p2 == 2) && (x ⊻= UInt16(1) << (t - 1))
            (p2 == 2 || p2 == 3) && (z ⊻= UInt16(1) << (t - 1))
        end
    end
    return x, z
end

@inline function sample_0L_1c(rng, pe::Float64)
    qubits = 0
    while true
        qubits += 8
        x, z = sample_clifford_frame(rng, CNOTS_1C_TUP, pe)
        ((x >> 7) & 1) == 0 && return UInt8(x & 0x7f), UInt8(z & 0x7f), qubits
    end
end

@inline function sample_cat7(rng, pe::Float64)
    qubits = 0
    while true
        qubits += 8
        x, z = sample_clifford_frame(rng, CAT7_TUP, pe)
        ((x >> 7) & 1) == 0 && return UInt8(x & 0x7f), isodd(count_ones(z & 0x7f)) ? -1.0 : 1.0, qubits
    end
end

@inline function sample_ed_teleport(rng, pe::Float64)
    xa0, za0, q1 = sample_0L_1c(rng, pe)
    xb, zb, q2 = sample_0L_1c(rng, pe)
    xa, za = za0, xa0
    xb ⊻= xa; za ⊻= zb
    for q in 0:6
        if rand(rng) < pe
            r = rand(rng, 1:15); p1 = r >> 2; p2 = r & 3; b = UInt8(1 << q)
            (p1 == 1 || p1 == 2) && (xa ⊻= b); (p1 == 2 || p1 == 3) && (za ⊻= b)
            (p2 == 1 || p2 == 2) && (xb ⊻= b); (p2 == 2 || p2 == 3) && (zb ⊻= b)
        end
    end
    fax = UInt8(0); fdz = UInt8(0)
    for q in 0:6
        if rand(rng) < pe
            r = rand(rng, 1:15); p1 = r >> 2; p2 = r & 3; b = UInt8(1 << q)
            (p1 == 2 || p1 == 3) && (fdz ⊻= b)
            (p2 == 1 || p2 == 2) && (fax ⊻= b)
        end
    end
    return xa ⊻ fax, za ⊻ fdz, xb, zb, q1 + q2
end

@inline function to_bt_mask(m::UInt8)
    out = 0
    for q in 0:6
        ((m >> q) & 1) == 1 && (out |= 1 << (6 - q))
    end
    return out
end

function apply_xz_mask!(out::Vector{ComplexF64}, inp::Vector{ComplexF64}, xm::UInt8, zm::UInt8)
    bx, bz = to_bt_mask(xm), to_bt_mask(zm)
    @inbounds for i in 0:127
        sgn = isodd(count_ones(i & bz)) ? -1.0 : 1.0
        out[i + 1] = sgn * inp[(i ⊻ bx) + 1]
    end
    return out
end

@inline function apply_pauli_1q!(v::Vector{ComplexF64}, N::Int, q::Int, p::Int)
    p == 0 && return v
    bit = 1 << (N - q); step = bit << 1
    if p == 1
        @inbounds for b in 0:step:(length(v) - 1), o in 0:(bit - 1)
            i = b + o + 1; j = i + bit; v[i], v[j] = v[j], v[i]
        end
    elseif p == 3
        @inbounds for b in 0:step:(length(v) - 1), o in 0:(bit - 1)
            v[b + o + bit + 1] = -v[b + o + bit + 1]
        end
    else
        @inbounds for b in 0:step:(length(v) - 1), o in 0:(bit - 1)
            i = b + o + 1; j = i + bit; a, bv = v[i], v[j]
            v[i] = -im * bv; v[j] = im * a
        end
    end
    return v
end

@inline function apply_cx!(v::Vector{ComplexF64}, N::Int, c::Int, t::Int)
    bc = 1 << (N - c); bt = 1 << (N - t)
    @inbounds for idx in 0:(length(v) - 1)
        if (idx & bc) != 0 && (idx & bt) == 0
            i = idx + 1; j = (idx | bt) + 1; v[i], v[j] = v[j], v[i]
        end
    end
end

@inline function apply_ch!(v::Vector{ComplexF64}, N::Int, c::Int, t::Int)
    bc = 1 << (N - c); bt = 1 << (N - t); invsq2 = 1.0 / sqrt(2.0)
    @inbounds for idx in 0:(length(v) - 1)
        if (idx & bc) != 0 && (idx & bt) == 0
            i = idx + 1; j = (idx | bt) + 1; a, bv = v[i], v[j]
            v[i] = (a + bv) * invsq2; v[j] = (a - bv) * invsq2
        end
    end
end

@inline function apply_h_7q!(v::Vector{ComplexF64}, q::Int)
    bit = 1 << (7 - q); step = bit << 1; invsq2 = 1.0 / sqrt(2.0)
    @inbounds for b in 0:step:127, o in 0:(bit - 1)
        i = b + o + 1; j = i + bit; a, bv = v[i], v[j]
        v[i] = (a + bv) * invsq2; v[j] = (a - bv) * invsq2
    end
end

@inline function maybe_2q_noise!(rng, v, N, q1, q2, pe::Float64)
    if rand(rng) < pe
        r = rand(rng, 1:15)
        apply_pauli_1q!(v, N, q1, r >> 2)
        apply_pauli_1q!(v, N, q2, r & 3)
    end
end

# Exact full-statevector trajectory for Fig. 3b (9 qubits + ED Knill teleportation).
function sample_HL_3b(rng, pe::Float64, v::Vector{ComplexF64}, d7::Vector{ComplexF64},
                      buf::Vector{ComplexF64}, k0::Vector{ComplexF64}, k1::Vector{ComplexF64})
    qubits = 0
    invsq2 = 1.0 / sqrt(2.0)
    while true
        qubits += 9
        copyto!(v, INIT_3B_VEC)
        for (c, t) in MAGIC_TUP
            apply_cx!(v, 9, c, t); maybe_2q_noise!(rng, v, 9, c, t, pe)
        end
        apply_cx!(v, 9, 8, 9); maybe_2q_noise!(rng, v, 9, 8, 9, pe)
        for q in 1:4; apply_ch!(v, 9, 8, q); maybe_2q_noise!(rng, v, 9, 8, q, pe); end
        for q in 5:7; apply_ch!(v, 9, 9, q); maybe_2q_noise!(rng, v, 9, 9, q, pe); end
        apply_cx!(v, 9, 8, 9); maybe_2q_noise!(rng, v, 9, 8, 9, pe)
        p_anc = 0.0
        @inbounds for k in 0:127
            val = (v[4k + 1] + v[4k + 3]) * invsq2
            d7[k + 1] = val; p_anc += abs2(val)
        end
        rand(rng) >= p_anc && continue
        d7 ./= sqrt(p_anc)
        u, vm, xb, zb, q_ed = sample_ed_teleport(rng, pe)
        qubits += q_ed
        apply_xz_mask!(buf, d7, u, vm)
        c0, c1 = dot(k0, buf), dot(k1, buf)
        p_ed = abs2(c0) + abs2(c1)
        rand(rng) >= p_ed && continue
        invn = 1.0 / sqrt(p_ed)
        return c0 * invn, c1 * invn, xb, zb, qubits
    end
end

# Exact full-statevector trajectory for Fig. 3a (two-branch cat representation + ED).
function sample_HL_3a(rng, pe::Float64, b0::Vector{ComplexF64}, b1::Vector{ComplexF64},
                      d7::Vector{ComplexF64}, buf::Vector{ComplexF64},
                      k0::Vector{ComplexF64}, k1::Vector{ComplexF64})
    qubits = 0
    invsq2 = 1.0 / sqrt(2.0)
    while true
        qubits += 7
        x0, z0 = sample_clifford_frame(rng, BARE_0L_TUP, pe)
        apply_xz_mask!(d7, k0, UInt8(x0 & 0x7f), UInt8(z0 & 0x7f))
        m_prev = -1
        ok = true
        local c0_out::ComplexF64, c1_out::ComplexF64, xb_out::UInt8, zb_out::UInt8
        for round in 1:2
            xc, sgn, qcat = sample_cat7(rng, pe)
            qubits += qcat
            copyto!(b0, d7)
            @inbounds for i in 1:128; b1[i] = sgn * d7[i]; end
            c0_mask, c1_mask = xc, xc ⊻ UInt8(0x7f)
            for q in 1:7
                bit0 = (c0_mask >> (q - 1)) & 1
                bit1 = (c1_mask >> (q - 1)) & 1
                bit0 == 1 && apply_h_7q!(b0, q)
                bit1 == 1 && apply_h_7q!(b1, q)
                if rand(rng) < pe
                    r = rand(rng, 1:15); p_cat = r >> 2; p_data = r & 3
                    apply_pauli_1q!(b0, 7, q, p_data)
                    apply_pauli_1q!(b1, 7, q, p_data)
                    if p_cat == 2 || p_cat == 3
                        if bit0 == 1
                            @inbounds for i in 1:128; b0[i] = -b0[i]; end
                        end
                        if bit1 == 1
                            @inbounds for i in 1:128; b1[i] = -b1[i]; end
                        end
                    end
                end
            end
            p0 = 0.0
            @inbounds for i in 1:128
                p0 += abs2((b0[i] + b1[i]) * invsq2)
            end
            m = rand(rng) < p0 ? 0 : 1
            if m == 0
                invn = invsq2 / sqrt(p0)
                @inbounds for i in 1:128; d7[i] = (b0[i] + b1[i]) * invn; end
            else
                invn = invsq2 / sqrt(max(1e-30, 1.0 - p0))
                @inbounds for i in 1:128; d7[i] = (b0[i] - b1[i]) * invn; end
            end
            u, vm, xb, zb, q_ed = sample_ed_teleport(rng, pe)
            qubits += q_ed
            apply_xz_mask!(buf, d7, u, vm)
            c0, c1 = dot(k0, buf), dot(k1, buf)
            p_ed = abs2(c0) + abs2(c1)
            if rand(rng) >= p_ed
                ok = false; break
            end
            invn = 1.0 / sqrt(p_ed)
            c0 *= invn; c1 *= invn
            if round == 1
                m_prev = m
                @inbounds for i in 1:128; buf[i] = c0 * k0[i] + c1 * k1[i]; end
                apply_xz_mask!(d7, buf, xb, zb)
            else
                if m != m_prev
                    ok = false; break
                end
                c0_out, c1_out = m == 1 ? (-im * c1, im * c0) : (c0, c1)
                xb_out, zb_out = xb, zb
            end
        end
        ok && return c0_out, c1_out, xb_out, zb_out, qubits
    end
end

# One logical R_Y(π/4) (Fig. 4) on the first logical qubit of a logical Bell state.
# Since C(XZ) is Clifford (X_1 -> -Y_1 Y_2, Z_1 -> Z_1, X_2 -> Z_1 X_2, Z_2 -> Z_1 Z_2),
# physical Pauli frames propagate linearly while logical amplitudes evolve exactly.
function apply_logical_ry!(rng, psi_dr::Vector{ComplexF64}, xd::UInt8, zd::UInt8,
                           c0::ComplexF64, c1::ComplexF64, xm::UInt8, zm::UInt8, pe::Float64)
    xm_new = xm
    zm_new = zm ⊻ xm ⊻ xd ⊻ zd
    xd_new = xd ⊻ xm
    zd_new = zd ⊻ xm
    for q in 0:6
        if rand(rng) < pe
            r = rand(rng, 1:15); p1 = r >> 2; p2 = r & 3; b = UInt8(1 << q)
            (p1 == 1 || p1 == 2) && (xm_new ⊻= b); (p1 == 2 || p1 == 3) && (zm_new ⊻= b)
            (p2 == 1 || p2 == 2) && (xd_new ⊻= b); (p2 == 2 || p2 == 3) && (zd_new ⊻= b)
        end
    end
    invsq2 = 1.0 / sqrt(2.0)
    a00, a01, a10, a11 = psi_dr[1], psi_dr[2], psi_dr[3], psi_dr[4]
    b0_1 = (c0 * a00 - c1 * a10) * invsq2; b0_2 = (c0 * a01 - c1 * a11) * invsq2
    b0_3 = (c0 * a10 + c1 * a00) * invsq2; b0_4 = (c0 * a11 + c1 * a01) * invsq2
    p0 = abs2(b0_1) + abs2(b0_2) + abs2(b0_3) + abs2(b0_4)
    m_ideal = rand(rng) < p0 ? 0 : 1
    if m_ideal == 0
        invn = 1.0 / sqrt(p0)
        psi_dr[1] = b0_1 * invn; psi_dr[2] = b0_2 * invn
        psi_dr[3] = b0_3 * invn; psi_dr[4] = b0_4 * invn
    else
        invn = 1.0 / sqrt(max(1e-30, 1.0 - p0))
        psi_dr[1] = (c0 * a00 + c1 * a10) * invsq2 * invn
        psi_dr[2] = (c0 * a01 + c1 * a11) * invsq2 * invn
        psi_dr[3] = (c0 * a10 - c1 * a00) * invsq2 * invn
        psi_dr[4] = (c0 * a11 - c1 * a01) * invsq2 * invn
    end
    if (m_ideal ⊻ goto_decode_bit(zm_new)) == 1
        x00, x01, x10, x11 = psi_dr[1], psi_dr[2], -psi_dr[3], -psi_dr[4]
        psi_dr[1] = (x00 + x10) * invsq2; psi_dr[2] = (x01 + x11) * invsq2
        psi_dr[3] = (x00 - x10) * invsq2; psi_dr[4] = (x01 - x11) * invsq2
        xd_new, zd_new = zd_new, xd_new
    end
    return xd_new, zd_new
end

function simulate_fig5(mode::Symbol, pe::Float64, trials::Int,
                       k0::Vector{ComplexF64}=ket0L, k1::Vector{ComplexF64}=ket1L; seed::Int=seed)
    rng = MersenneTwister(seed)
    v = Vector{ComplexF64}(undef, 512)
    d7 = Vector{ComplexF64}(undef, 128); buf = Vector{ComplexF64}(undef, 128)
    b0 = Vector{ComplexF64}(undef, 128); b1 = Vector{ComplexF64}(undef, 128)
    psi_dr = Vector{ComplexF64}(undef, 4)
    invsq2 = 1.0 / sqrt(2.0)
    tot_qubits = 0
    tot_fail = 0.0
    for _ in 1:trials
        psi_dr[1] = invsq2; psi_dr[2] = 0.0; psi_dr[3] = 0.0; psi_dr[4] = invsq2
        xd = UInt8(0); zd = UInt8(0)
        for _ in 1:16
            c0, c1, xm, zm, q = mode === :goto ?
                sample_HL_3b(rng, pe, v, d7, buf, k0, k1) :
                sample_HL_3a(rng, pe, b0, b1, d7, buf, k0, k1)
            tot_qubits += q
            xd, zd = apply_logical_ry!(rng, psi_dr, xd, zd, c0, c1, xm, zm, pe)
        end
        if goto_decode_bit(zd) == 1
            psi_dr[3] = -psi_dr[3]; psi_dr[4] = -psi_dr[4]
        end
        if goto_decode_bit(xd) == 1
            psi_dr[1], psi_dr[3] = psi_dr[3], psi_dr[1]
            psi_dr[2], psi_dr[4] = psi_dr[4], psi_dr[2]
        end
        tot_fail += 1.0 - abs2((psi_dr[1] + psi_dr[4]) * invsq2)
    end
    return (; p_ry = (tot_fail / trials) / 16, resource = (tot_qubits / trials) / 16)
end

println("\n4. Fig. 5 — Logical R_Y(π/4) error probability and qubit resource ($ry_trials × 16 gates)")
println("  pe        Method             P_RY         α = P/pe²   Qubits")
fig5_results = Dict{Tuple{Symbol,Float64},NamedTuple}()
for pe in pe_ry_grid
    for (mode, label) in ((:conv, "Fig. 3a (conv)"), (:goto, "Fig. 3b (Goto)"))
        res = simulate_fig5(mode, pe, ry_trials)
        fig5_results[mode, pe] = res
        println("  ", rpad(pe, 10), rpad(label, 19),
                rpad(round(res.p_ry; sigdigits=4), 13),
                rpad(round(res.p_ry / pe^2; sigdigits=4), 12),
                round(res.resource; digits=3))
    end
end
let pe_hi = last(pe_ry_grid), pe_lo = first(pe_ry_grid)
    @assert 25.0 <= fig5_results[:goto, pe_hi].resource < 28.0
    @assert 55.0 <= fig5_results[:conv, pe_hi].resource < 62.0
    @assert fig5_results[:goto, pe_lo].p_ry < fig5_results[:goto, pe_hi].p_ry
end
