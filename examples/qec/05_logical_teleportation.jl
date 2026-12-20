# Step 5: Fault-Tolerant Logical Teleportation (Knill Recovery)
#
# Transfers an encoded Steane qubit carrying a physical Y fault onto a fresh
# 7-qubit receiver block via `steane_teleport`. Both the source X and sender Z
# Hamming readouts pinpoint the damaged wire while preserving logical amplitudes.
#
# Run from the repository root:
#   julia --project=. examples/qec/05_logical_teleportation.jl

using BlueTangle, LinearAlgebra

code = steane_code()
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
fault_site = 3  # try any physical wire 1..7

# Step 1: Prepare a complex encoded state and inject physical Y on `fault_site`.
damaged = apply(code.encode(logical), Op("Y", fault_site))

# Step 2: Run logical teleportation.
# The Z component of Y flips one bit in the source X readout; the X component
# propagates through the Bell CNOT and flips one bit in the sender Z readout.
result = steane_teleport(code, damaged)
for (basis, readout) in (("Source X", result.x_readout), ("Sender Z", result.z_readout))
    println(basis, ": raw = ", join(readout.bits),
            ", repaired wire = ", readout.corrected_qubit,
            ", logical Bell bit = ", readout.outcome)
    @assert readout.corrected_qubit == fault_site
end

# Step 3: Verify the 7-qubit receiver holds the exact logical state.
fid = abs2(dot(logical, code.decode(result.state)))
@assert get_N(result.state) == 7 && isapprox(fid, 1; atol=1e-9)
println("Teleported logical-state fidelity = ", fid)
