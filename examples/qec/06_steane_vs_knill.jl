# Step 6: Steane vs. Knill Error Correction on the Same Damaged Qubit
#
# Runs both recovery protocols on the same Steane block carrying a physical fault:
#   - Steane: couples two encoded ancillas and repairs the original 7 data wires in place.
#   - Knill:  performs an encoded Bell measurement and recovers on a fresh receiver block.
# See `examples/qec/06_steane_vs_knill.md` for the bit-by-bit hand calculation.
#
# Run from the repository root:
#   julia --project=. examples/qec/06_steane_vs_knill.jl

using BlueTangle, LinearAlgebra

fault_pauli = "Y"  # try "I", "X", "Z", or "Y"
fault_site = 3     # physical wire 1..7

code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
encoded = code.encode(logical)
fault = Op(fault_pauli, fault_site)
damaged = apply(encoded, fault)
println("Input fault: $fault_pauli on physical wire $fault_site")

function show_readout(label, readout)
    edit = readout.corrected_qubit == 0 ? "all checks pass" : "flip bit $(readout.corrected_qubit)"
    println(label, "  raw = ", join(readout.bits), ", syndrome = ", join(readout.syndrome),
            " -> ", edit, " -> ", join(readout.corrected_bits))
end

function show_bell_readouts(source_x, sender_z)
    for (label, bit_name, record) in (("Source X", "m_X", source_x), ("Sender Z", "m_Z", sender_z))
        show_readout(label, record)
        println("  Repaired word has ", sum(record.corrected_bits), " ones -> ", bit_name, " = ", record.outcome)
    end
    println("  m_Z = ", sender_z.outcome, " -> ", sender_z.outcome == 1 ? "apply X_L" : "skip X_L")
    println("  m_X = ", source_x.outcome, " -> ", source_x.outcome == 1 ? "apply Z_L" : "skip Z_L")
end

# Step 1: Steane extraction (ancilla Z senses X errors; ancilla X senses Z errors).
println("\n=== Step 1: Steane in-place recovery ===")
pair = steane_code(2)
plus_anc = steane_prepare(:plus).state
z_anc = steane_measure(pair, pair.apply(kron(damaged, plus_anc), "CX", 1, 2); block=2, basis=:Z)

zero_anc = steane_prepare(:zero).state
x_anc = steane_measure(pair, pair.apply(kron(z_anc.state, zero_anc), "CX", 2, 1); block=2, basis=:X)

show_readout("Steane ancilla Z (senses X)", z_anc)
show_readout("Steane ancilla X (senses Z)", x_anc)

# Decoder order: 3 X checks first, then 3 Z checks.
syndrome = vcat(x_anc.syndrome, z_anc.syndrome)
recovery = steane_decoder(code)(syndrome)
repaired = apply(x_anc.state, recovery)
rec_label = isempty(recovery) ? "identity" : join(["$(op.name)$(op.qubit)" for op in recovery], " ")
println("Physical recovery on original block: ", rec_label)

# Step 2: Replay the recorded Y₃ shot from `06_steane_vs_knill.md`.
println("\n=== Step 2: Knill walkthrough (recorded Y₃ shot) ===")
recorded_x = steane_readout([0, 1, 1, 1, 1, 0, 1])
recorded_z = steane_readout([1, 1, 1, 0, 0, 0, 1])
show_bell_readouts(recorded_x, recorded_z)
@assert recorded_x.corrected_qubit == recorded_z.corrected_qubit == 3
@assert (recorded_x.outcome, recorded_z.outcome) == (0, 1)

# Step 3: Run a fresh Knill teleportation shot on the same damaged input.
println("\n=== Step 3: Knill simulation (fresh shot with $fault_pauli$fault_site) ===")
knill = steane_teleport(code, damaged)
show_bell_readouts(knill.x_readout, knill.z_readout)

predicted = pauli_syndrome(code, fault)
@assert syndrome == predicted
@assert vcat(knill.x_readout.syndrome, knill.z_readout.syndrome) == predicted
steane_fid = abs2(dot(encoded, repaired))
knill_fid = abs2(dot(encoded, knill.state))
@assert isapprox(steane_fid, 1; atol=1e-9) && isapprox(knill_fid, 1; atol=1e-9)
println("\nSteane fidelity (original block): ", steane_fid)
println("Knill fidelity  (fresh receiver): ", knill_fid)
