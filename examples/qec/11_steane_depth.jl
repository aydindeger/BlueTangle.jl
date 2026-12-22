# Step 11 — How long should a Steane block run before a flagged recovery?
# Repeat the transversal S_L from Step 10. Count the wrong decoded sign of
# +X, +Y, -X, -Y at depths 0, 1, 2, 3 mod 4, conditional on passing preparation.
# Local calculation, no sampling or hardware. Run from the repository root:
#   julia --project=. examples/qec/11_steane_depth.jl
using BlueTangle, LinearAlgebra
include("steane_flag_prep.jl")
max_depth = 300
interval = 20   # regular schedule, measured in logical gates

# A seven-bit X pattern needs only four bits here: its parity and its three
# Hamming checks. Likewise for Z. The resulting 256 Pauli classes suffice for
# the syndrome, transversal S and decoded readout. Ignore global phases.
# Each single-site error toggles parity (bit 3) and column q of B (bits 0:2).
site(q) = 8 | (8 - q)  # columns 111, 110, ..., 001 in Steane wire order
wrong_sign(v) = (v >= 8) ⊻ ((v & 7) != 0)
xpart(e) = e & 15
zpart(e) = e >> 4
syndrome6(e) = ((zpart(e) & 7) << 3) | (xpart(e) & 7)
function signature(errors)
    e = 0
    for op in errors
        q = op.qubit
        # On an ancilla only the X component flips the recorded MZ bit.
        bit = q <= 7 ? site(q) : 1 << q
        op.name != "Z" && (e ⊻= bit)
        q <= 7 && op.name != "X" && (e ⊻= bit << 4)
    end
    return e
end

# Independent Pauli faults combine by XOR. Propagate each once through the
# remaining Clifford gates. Fold in that operand's four possible outcomes.
function mix!(dest, src, x, z, p)
    for i in 0:length(src)-1
        dest[i+1] = (1-p)*src[i+1] + p/3 * (src[(i⊻x)+1] + src[(i⊻z)+1] + src[(i⊻x⊻z)+1])
    end
end

function fault_distribution(operations, p, r)
    # Give every reused ancilla a fresh wire and defer its MZ to the end.
    # Above the eight data bits, pack the six syndrome bits then the flags.
    gates = Op[]
    # For this bookkeeping only, syndrome wires count down from 13 to 8
    # (check 1 is the high bit), and flags count up from 14 to 19.
    wires = [1:7; 13; 14]
    measured = Int[]
    for op in operations
        op.name == "res" && continue
        q = wires[op.qubit]
        if op.name == "MZ"
            push!(measured, q)
            wires[op.qubit] += op.qubit == 8 ? -1 : 1
        else
            push!(gates, op.q == 1 ? Op(op.name, q) : Op(op.name, q, wires[op.target_qubit]))
        end
    end
    prob = zeros(1 << (maximum(measured; init=7) + 1))
    prob[1] = 1
    tmp = similar(prob)
    for (j, op) in enumerate(gates)
        rest = @view gates[j+1:end]
        for q in (op.q == 1 ? (op.qubit,) : (op.qubit, op.target_qubit))
            x = signature(propagate_pauli(Op("X", q), rest))
            z = signature(propagate_pauli(Op("Z", q), rest))
            mix!(tmp, prob, x, z, p)
            prob, tmp = tmp, prob
        end
    end
    for q in measured
        @inbounds for i in 0:length(prob)-1
            tmp[i+1] = (1-r)*prob[i+1] + r*prob[(i⊻(1 << q))+1]
        end
        prob, tmp = tmp, prob
    end
    @assert sum(prob) ≈ 1
    return prob
end

# Columns are inputs, rows are outputs. For an incoming error e, an ideal
# sweep preserves e and shifts the observed syndrome by syndrome6(e).
function recovery_matrix(p, r)
    sweep(flagged) = reduce(vcat, [steane_flag_circuit(i; flagged) for i in 1:6])
    first = reshape(fault_distribution(sweep(true), p, r), 256, 64, 64)
    fresh = reshape(fault_distribution(sweep(false), p, r), 256, 64)
    silent = [first[(i⊻j)+1,syndrome6(i)+1,1] for j in 0:255, i in 0:255]
    ec = copy(silent)
    for flag in 0:6
        # Group flag strings by the first flag, exactly as in steane_flag_round.
        cols = [b+1 for b in 0:63 if (b == 0 ? 0 : trailing_zeros(b)+1) == flag]
        marginal = vec(sum(first[:,:,cols]; dims=(2,3)))
        trigger = [marginal[(i⊻j)+1] for j in 0:255, i in 0:255]
        flag == 0 && (trigger .-= silent)
        repeat = zeros(256, 256)
        for bits in 0:63
            ops = BlueTangle._steane_flag_recovery(int2bin(bits, 6), (1:6) .== flag)
            correction = signature(ops)
            # Apply noise once per actual correction gate, including Y.
            branch = copy(fresh)
            for op in ops
                x = site(op.qubit)
                # XOR acts only on the eight data bits within each column.
                mix!(branch, copy(branch), x, x << 4, p)
            end
            for i in 0:255, j in 0:255
                repeat[j+1,i+1] += branch[(i⊻j⊻correction)+1,(bits⊻syndrome6(i))+1]
            end
        end
        mul!(ec, repeat, trigger, 1.0, 1.0)
    end
    @assert all(isapprox.(sum(ec; dims=1), 1)) && minimum(ec) >= -1e-14
    return ec
end

function depth_channels(preparation, logical_s, p, r)
    # Only the all-zero verification record is kept. No postselection in EC.
    initial = fault_distribution(preparation, p, r)[1:256]
    accepted = sum(initial)
    initial ./= accepted
    phase = fault_distribution(logical_s, p, r)
    # S† conjugates (X,Z) components to (X,Z ⊻ X).
    gate = [phase[(j⊻i⊻(xpart(i)<<4))+1] for j in 0:255, i in 0:255]
    ec = recovery_matrix(p, r)
    # Independent depolarization shrinks a Pauli mean by 1 - 4p/3 per gate.
    # After the physical H (X readout) or S,H (Y readout), the ideal word
    # already has the target sign. The decoder flips its parity iff Bv != 0.
    function readout(odd)
        flips = zeros(16)
        flips[1] = 1
        rate = (1 - (1-2r)*(1-4p/3)^(odd ? 2 : 1))/2
        for q in 1:7
            flips = [(1-rate)*flips[i+1] + rate*flips[(i ⊻ site(q))+1] for i in 0:15]
        end
        return [sum(flips[v+1]*wrong_sign(v ⊻ zpart(e) ⊻ (odd ? xpart(e) : 0)) for v in 0:15)
                for e in 0:255]
    end
    return (; initial, accepted, gate, ec, X=readout(false), Y=readout(true))
end

# For total depth d, compare a single round after k with rounds at k,2k,…
# strictly before readout. A final round and recovery after every gate,
# including the last, are separate controls.
function depth_scan(C, n)
    observable(d) = isodd(d) ? C.Y : C.X
    direct, final, every = zeros(n), zeros(n), zeros(n)
    one, periodic = fill(Inf, n, n), fill(Inf, n, n)
    state = always = C.initial
    for k in 1:n
        state = C.gate * state
        once = regular = C.ec * state
        always = C.ec * (C.gate * always)
        direct[k] = dot(observable(k), state)
        final[k] = dot(observable(k), once)
        every[k] = dot(observable(k), always)
        for d in k+1:n
            once = C.gate * once
            # Until the second intervention both schedules are identical.
            regular = d <= 2k ? once : C.gate * regular
            one[d,k] = dot(observable(d), once)
            periodic[d,k] = dot(observable(d), regular)
            d % k == 0 && (regular = C.ec * regular)
        end
    end
    return (; direct, final, every, one, periodic)
end

channels = depth_channels(prepare, code.ops("S", 1), gate_error, readout_error)
scan = depth_scan(channels, max_depth)
# Inf excludes k ≥ d from searches over *interior* rounds. A fixed interval
# has no effect on a circuit that ends before its first round.
best_one = minimum.(eachrow(scan.one))
best_periodic = minimum.(eachrow(scan.periodic))
fixed = [d <= interval ? scan.direct[d] : scan.periodic[d,interval] for d in 1:max_depth]

# Check the compressed Hamming rule against the decoder on every seven-bit word.
for w in 0:127
    bits = int2bin(w, 7)
    v = signature([Op("X", q) for q in 1:7 if bits[q] == 1])
    @assert wrong_sign(v) == steane_readout(bits).outcome
end
@assert scan.direct[1:2:end-1] ≈ scan.direct[2:2:end]  # Y rotation adds one noisy phase
@assert scan.final[1] ≈ scan.every[1]
@assert all(0 .<= scan.direct .<= 1) && all(0 .<= fixed .<= 1)
println("Preparation acceptance = ", channels.accepted)
println("First beneficial depth for each rule (nothing means none in this scan)")
for (label, errors) in (("One final round", scan.final), ("After every gate", scan.every),
                        ("One interior round", best_one), ("Best regular spacing", best_periodic),
                        ("Every $interval gates, omit final round", fixed))
    println(rpad(label, 43), findfirst(errors .< scan.direct))
end
println("Depth   direct (%)   final (%)   best single (%)   after gate   every $interval (%)")
for d in (2, 10, 28, 29, 30, 31, 40, 50, 100, 200, 300)
    d > max_depth && continue
    println(join((d, round(100 * scan.direct[d]; digits=5), round(100 * scan.final[d]; digits=5),
                  round(100 * best_one[d]; digits=5), argmin(scan.one[d,:]),
                  round(100 * fixed[d]; digits=5)), "\t"))
end
