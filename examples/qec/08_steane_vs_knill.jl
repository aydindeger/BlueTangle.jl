# Compare two ways to remove the same physical error from an encoded qubit.
# Steane reads two ancillas and repairs the data. Knill transfers the qubit
# to the receiver of an encoded Bell pair during correction.
# Run locally with julia --project=. examples/qec/08_steane_vs_knill.jl

using BlueTangle, LinearAlgebra

fault_pauli = "Y"                    # try "I", "X", "Z", then "Y"
fault_site = 3                       # physical wire 1 through 7
code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
encoded = code.encode(logical)
fault = Op(fault_pauli, fault_site)
damaged = apply(encoded, fault)
println("Input fault = ", fault_pauli, " on wire ", fault_site)

# 1. Steane extraction. The original data is always block 1. Each logical
# CX below consists of seven CNOTs, one between each pair of matching wires.
pair = steane_code(2)
plus_ancilla = steane_prepare(:plus).state
joint = pair.apply(kron(damaged, plus_ancilla), "CX", 1, 2)
z_ancilla = steane_measure(pair, joint; block=2, basis=:Z)
# X on the data control propagates X to the ancilla target. It flips a bit
# in this Z readout. The |+_L> target is unchanged by a logical X, so this
# interaction leaves the logical amplitudes coherent.

zero_ancilla = steane_prepare(:zero).state
joint = pair.apply(kron(z_ancilla.state, zero_ancilla), "CX", 2, 1)
x_ancilla = steane_measure(pair, joint; block=2, basis=:X)
# Z on the data target propagates Z back to the ancilla control. It flips a
# bit in this X readout. The |0_L> control leaves the logical data untouched.

function show_readout(label, readout)
    edit = readout.corrected_qubit == 0 ? "all checks pass" : "flip bit $(readout.corrected_qubit)"
    println(label, "  raw = ", join(readout.bits), ", syndrome = ", join(readout.syndrome),
            " -> ", edit, " -> ", join(readout.corrected_bits))
end
show_readout("Steane ancilla Z (senses X)", z_ancilla)
show_readout("Steane ancilla X (senses Z)", x_ancilla)

# BlueTangle orders the three X checks first, then the three Z checks.
# The decoder uses only measured parities. The inserted fault is used later
# to independently check that the simulation reported the expected syndrome.
syndrome = vcat(x_ancilla.syndrome, z_ancilla.syndrome)
recovery = steane_decoder(code)(syndrome)
repaired = apply(x_ancilla.state, recovery)
recovery_label = isempty(recovery) ? "identity" : join(["$(op.name)$(op.qubit)" for op in recovery], " ")
println("Steane physical recovery on original block = ", recovery_label)

# 2. Replay the two classical words from the Y3 shot in the walkthrough.
# Each corrected word is a logical measurement. Its seven physical
# eigenvalues multiply, so an odd number of minus signs gives logical bit 1.
function show_bell_readouts(source_x, sender_z)
    for (label, bit_name, record) in (("Source X", "m_X", source_x), ("Sender Z", "m_Z", sender_z))
        show_readout(label, record)
        println("  Repaired word has ", sum(record.corrected_bits), " ones -> ",
                bit_name, " = ", record.outcome)
    end
    println("Sender m_Z = ", sender_z.outcome, " -> ",
            sender_z.outcome == 1 ? "apply X_L to swap the receiver's logical basis states" : "skip X_L")
    println("Source m_X = ", source_x.outcome, " -> ",
            source_x.outcome == 1 ? "apply Z_L to reverse the relative sign" : "skip Z_L")
end

println("\nKnill walkthrough (recorded Y3 shot)")
recorded_x = steane_readout([0, 1, 1, 1, 1, 0, 1])
recorded_z = steane_readout([1, 1, 1, 0, 0, 0, 1])
show_bell_readouts(recorded_x, recorded_z)
@assert recorded_x.corrected_qubit == recorded_z.corrected_qubit == 3
@assert (recorded_x.outcome, recorded_z.outcome) == (0, 1)

# 3. In a fresh shot, steane_teleport prepares the encoded Bell pair,
# measures source X and sender Z, and applies both conditional corrections.
# The selected input fault determines the syndromes. The Bell bits are random.
println("\nKnill simulation (fresh shot with ", fault_pauli, " on wire ", fault_site, ")")
knill = steane_teleport(code, damaged)
show_bell_readouts(knill.x_readout, knill.z_readout)

# Both trajectories should have the predicted syndrome and recover the full
# encoded state, including its relative phase. Raw words and Bell bits vary.
predicted = pauli_syndrome(code, fault)
@assert syndrome == predicted
@assert vcat(knill.x_readout.syndrome, knill.z_readout.syndrome) == predicted
steane_fidelity = abs2(dot(encoded, repaired))
knill_fidelity = abs2(dot(encoded, knill.state))
@assert isapprox(steane_fidelity, 1; atol=1e-9)
@assert isapprox(knill_fidelity, 1; atol=1e-9)
println("Steane fidelity on original block = ", steane_fidelity)
println("Knill fidelity on fresh receiver = ", knill_fidelity)
