# Step 9 — One-bit addition with the [[8,3,2]] colour code
# Wang et al., Science Advances 10, eado9024 (2024), Fig. 1A–D and Eq. (1)
# https://pmc.ncbi.nlm.nih.gov/articles/PMC11259164/
#
# Add all four pairs of bits in superposition. Compare the bare and encoded
# circuits, counting impossible sums only among shots that pass the checks.
# Local statevector simulation only. Run from the repository root with
#   julia --project=. examples/qec/09_one_bit_adder.jl

using BlueTangle

# Illustrative noise, independent of the H1-1 calibration. Other gates,
# initialization and resets are ideal.
shots = 10_000
cx_error = 0.002       # depolarizing probability per CNOT operand
readout_error = 0.002  # independent flip probability per recorded bit

# A. The Toffoli writes the carry before the CNOT overwrites b with a XOR b.
# Wires store (a, s₁, s₀), so the integer sum is 2s₀ + s₁.
adder = [Op("CCX", 1, 2, 3), Op("CX", 1, 2)]
println("A   a + b   (a s₁ s₀)")
for a in 0:1, b in 0:1
    bits = [a, a ⊻ b, a & b]
    @assert apply(product_state([a, b, 0]), adder) ≈ product_state(bits)
    println("    $a + $b      ", join(bits))
end

# B. With |++0⟩ as input, the first H of H₃ CCZ H₃ prepares |+⟩ on wire 3.
# When a=b=1, CCZ changes the third |+⟩ to |−⟩. The final H reads this as 1.
logical = [Op("CCZ", 1, 2, 3), Op("CX", 1, 2), Op("H", 3)]
target = apply(plus_state(3), logical)
@assert target ≈ apply([Op("H", 1), Op("H", 2), adder...])

# C. Bare Clifford+T implementation. BlueTangle spells T† as TD.
bare_gates = [
    Op("H", 1), Op("H", 2), Op("H", 3),
    Op("CX", 2, 3), Op("TD", 3), Op("CX", 1, 3), Op("T", 3),
    Op("CX", 2, 3), Op("T", 2), Op("TD", 3), Op("CX", 1, 3),
    Op("T", 3), Op("CX", 1, 2), Op("T", 1), Op("TD", 2), Op("H", 3),
]
@assert apply(bare_gates) ≈ target
bare = [bare_gates; Op.("MZ", 1:3)]

# D. Map the paper's data labels 0…7 to Julia wires 1…8. Two ancillas
# verify the preparation, then are reset and reused for the final checks.
q0, q1, q2, q3, q4, q5, q6, q7 = 1:8
u, v = 9, 10
prepare = [
    # Four Bell pairs, then six CNOTs to encode three logical |+⟩ states.
    Op("H", q0), Op("H", q1), Op("H", q2), Op("H", q6),
    Op("CX", q0, q4), Op("CX", q1, q5), Op("CX", q2, q3), Op("CX", q6, q7),
    Op("CX", q0, q1), Op("CX", q1, q2), Op("CX", q2, q0),
    Op("CX", q1, q6), Op("CX", q6, q0), Op("CX", q0, q1),
    # Interleave the Z and X checks on the same four data qubits.
    Op("H", v),
    Op("CX", q4, u), Op("CX", v, q1), Op("CX", q1, u), Op("CX", v, q4),
    Op("CX", q3, u), Op("CX", v, q6), Op("CX", v, q3), Op("CX", q6, u),
    Op("H", v),
]
transversal_ccz = [
    Op("T", q0), Op("TD", q1), Op("TD", q2), Op("T", q3),
    Op("TD", q4), Op("T", q5), Op("T", q6), Op("TD", q7),
]
readout = [
    # Read one face in X. On the opposite face u measures XXXX and v flags
    # faults on u. The four remaining data qubits are read in Z.
    Op("H", q2), Op("H", q3), Op("H", q6), Op("H", q7),
    Op("H", u), Op("CX", u, v),
    Op("CX", u, q0), Op("CX", u, q1), Op("CX", u, q4), Op("CX", u, q5),
    Op("CX", u, v), Op("H", u),
]
# The X-face wires are untouched after their H gates, so their measurements
# can be collected with the other final bits, in wire order.
compute = [transversal_ccz; readout]
encoded = [prepare; Op("MZ", u); Op("MZ", v); Op("RESET", u); Op("RESET", v);
           compute; Op.("MZ", 1:10)]

function decode_adder(bits)
    prep_z, prep_x, z0, z1, x2, x3, z4, z5, x6, x7, opposite_x, flag = bits
    carry = x2 ⊻ x3 ⊻ x6 ⊻ x7
    # The two X parities must agree, even when the carry is 1.
    if prep_z != 0 || prep_x != 0 || flag != 0 || carry != opposite_x ||
       (z0 ⊻ z1 ⊻ z4 ⊻ z5) != 0
        return nothing
    end
    # Relabel the Z parities to implement the logical CNOT without SWAPs.
    a = z0 ⊻ z1
    b = z0 ⊻ z4
    return [a, a ⊻ b, carry]
end

# In both exact checks below, the preparation ancillas are already |00⟩.
# Verify this before omitting their measurements and resets. Leave the output
# probabilities unnormalized so their sum gives the acceptance probability.
function accepted_probabilities(preparation, compute)
    state = apply(preparation)
    @assert expect(state, "Z")[9:10] ≈ [1, 1]
    words, weights = sample_exact(apply(state, compute))
    probabilities = zeros(8)
    for (word, p) in zip(words, weights)
        output = decode_adder([0; 0; int2bin(word, 10)])
        isnothing(output) && continue
        probabilities[bin2int(output) + 1] += p
    end
    return probabilities
end

probabilities = accepted_probabilities(prepare, compute)
@assert probabilities ≈ abs2.(target)
println("B–D   Each of the four outputs above has ideal probability 1/4.")

# Eq. (1). A sum is impossible if the inferred second input s - a is not a bit.
function arithmetic_error(word)
    a, low, carry = int2bin(word, 3)
    return 2 * carry + low - a ∉ (0, 1)
end

# A limit of Fig. 1D. Inject X₆Y₀ immediately after CNOT 6→0 (paper labels).
# This pair can flip both carry readings together, so agreement alone can
# miss the error. This is a separate, deterministic test of the circuit.
k = findfirst(g -> g.name == "CX" && g.qubit == q6 && g.target_qubit == q0, prepare)
faulty = [prepare[1:k]; Op("X", q6); Op("Y", q0); prepare[k+1:end]]
fault_probs = accepted_probabilities(faulty, compute)
@assert sum(fault_probs) ≈ 0.5
@assert sum(fault_probs[arithmetic_error.(0:7)]) ≈ sum(fault_probs)
println("Injected X₆Y₀ after CNOT 6→0    50% accepted, all accepted sums wrong.")

# Noisy trajectories use the original circuits. With independent depolarizing
# noise the specific pair X₆Y₀ occurs with probability (cx_error / 3)^2.
function run_adder(circuit, decode, shots, noise, readout_error)
    counts = zeros(Int, 8)
    for _ in 1:shots
        _, bits = apply(circuit; noise, track_measurements=true)
        # No gate depends on a recorded bit, so even the two preparation
        # readout errors can be sampled after the circuit.
        bits .⊻= rand(length(bits)) .< readout_error
        output = decode(bits)
        isnothing(output) && continue
        counts[bin2int(output) + 1] += 1
    end
    accepted = sum(counts)
    errors = sum(counts[word + 1] for word in 0:7 if arithmetic_error(word))
    rate = accepted == 0 ? missing : round(errors / accepted; sigdigits=4)
    return (; counts, accepted, errors, rate)
end

noise = NoiseModel(false, Noise2("depolarizing", cx_error))
for (name, circuit, decode) in (("C  Bare", bare, identity), ("D  Encoded", encoded, decode_adder))
    stats = get_stats(circuit)
    println("\n$name    $(stats.cx_count) CNOTs, $(stats.mid_measurement_count) measurements")
    result = run_adder(circuit, decode, shots, noise, readout_error)
    println("  Accepted $(result.accepted) / $shots shots")
    println("  Counts in order 000 to 111 = ", result.counts)
    println("  Arithmetic errors among accepted shots = $(result.errors), rate = $(result.rate)")
end
