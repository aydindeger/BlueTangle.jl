# Step 3: Comparing Shor, Steane, and Reed–Muller Codes & Distance Search
#
# Verifies exact and bounded code distances with `code_distance`, recovers an
# arbitrary complex logical state from a physical Y error across all three codes,
# and checks the Reed–Muller [[15,1,3]] transversal logical T gate.
#
# Run from the repository root:
#   julia --project=. examples/qec/03_codes_and_distance.jl

using BlueTangle, LinearAlgebra

codes = [
    ("Shor [[9,1,3]]", shor_code()),
    ("Steane [[7,1,3]]", steane_code()),
    ("Reed–Muller [[15,1,3]]", reed_muller_code()),
]

# Step 1: Compute exact distances (d, dX, dZ) and inspect a minimum-weight logical witness.
println("=== Step 1: Exact code distances ===")
for (name, code) in codes
    dist = code_distance(code; max_weight=7)
    @assert dist.exact && dist.distance == 3
    @assert all(iszero, pauli_syndrome(code, dist.witness))
    action = logical_pauli(code, dist.witness)
    @assert any(!iszero, action.x) || any(!iszero, action.z)
    println(name, ": d=", dist.distance, " (dX=", dist.dx, ", dZ=", dist.dz,
            "), candidates=", dist.candidates,
            ", witness=", [(op.name, op.qubit) for op in dist.witness])
end

# Step 2: Bounded search stopping at weight 2 proves d >= 3 without finding a witness.
println("\n=== Step 2: Bounded distance search (max_weight = 2) ===")
limited = code_distance(reed_muller_code(); max_weight=2)
@assert limited.distance === nothing && limited.lower_bound == 3
println("Reed–Muller search through weight 2: d >= ", limited.lower_bound,
        " (exact = ", limited.exact, ", stop_reason = ", limited.stop_reason, ")")

# Step 3: Ideal recovery of a complex logical state after a physical Y₂ error.
println("\n=== Step 3: Ideal Y₂ error recovery ===")
logical_input = normalize(ComplexF64[1, 0.3 + 0.6im])
for (name, code) in codes
    damaged = apply(code.encode(logical_input), Op("Y", 2))
    recovered = qec_round(code, damaged)
    fid = abs2(dot(logical_input, code.decode(recovered.state)))
    @assert isapprox(fid, 1; atol=1e-10)
    println(name, " recovered fidelity: ", fid)
end

# Step 4: Verify Reed–Muller's transversal logical T gate (15 physical TD gates).
println("\n=== Step 4: Reed–Muller transversal logical T ===")
rm = codes[3][2]
decoded_T = rm.decode(rm.apply(rm.encode(logical_input), "T", 1))
target_T = apply(logical_input, Op("T", 1))
T_fidelity = abs2(dot(normalize(target_T), normalize(decoded_T)))
@assert isapprox(T_fidelity, 1; atol=1e-10)
println("Reed–Muller logical T fidelity: ", T_fidelity)
