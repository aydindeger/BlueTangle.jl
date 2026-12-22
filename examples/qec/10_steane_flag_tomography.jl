# Step 10 — Flagged Steane preparation, one logical S gate and state tomography
#
# Each shot starts from |0⟩^9. Verify |+_L⟩, apply S_L and destructively
# measure one logical Pauli. The three ensembles reconstruct a 2×2 state.
# Compare direct readout with a live flagged correction round after S_L.
# Local simulation only. Run from the repository root with
#   julia --project=. examples/qec/10_steane_flag_tomography.jl
# Try plotq(ec_circuits.Y; labels=wire_labels, fold=110) after running it.

using BlueTangle, LinearAlgebra

shots = 1_000          # fresh preparation attempts per basis
include("steane_flag_prep.jl")
noise = NoiseModel("depolarizing", gate_error)

prepared, checks = apply(prepare; track_measurements=true)
@assert all(iszero, checks)
@assert prepared ≈ kron(code.encode(plus_state(1)), zero_state(2))
println("Prepared |+_L⟩. Ideal record (X_L, z1, f1, z2, f2, z3, f3) = ", checks)

# 3. Split the experiment immediately after S_L = (S†)^⊗7. Both branches
# use the same basis rotations and destructive Hamming-decoded measurement.
logical_s = code.ops("S", 1)
rotations = (X=code.ops("H", 1),
             Y=[code.ops("SD", 1); code.ops("H", 1)],
             Z=Op[])
readouts = map(rotation -> [rotation; Op.("MZ", 1:7)], rotations)

# Plot a concrete path through this adaptive circuit. By default skip EC.
# Pass a round to show its actual checks and any conditional recovery.
wire_labels = [string.(1:7); "syndrome"; "flag"]
function tomography_circuits(prep_stages, logical_s, readouts, ec=nothing; fault=nothing)
    stages = [prep_stages..., logical_s]
    if ec !== nothing
        # A preparation location in the trace means reset to |0⟩ on reuse.
        for event in ec.trace
            op = event.kind == :prep ? Op("RESET", event.op.qubit) : event.op
            push!(stages, [op])
            if fault !== nothing
                error = fault(event)
                error isa Op && push!(stages, [error])
            end
        end
    end
    return map(readouts) do readout
        reduce(vcat, get_layers.((stages..., readout)))
    end
end
circuits = tomography_circuits(prep_stages, logical_s, readouts)
output = apply(prepared, logical_s)
target = ComplexF64[1, im] / sqrt(2)
@assert output ≈ kron(code.encode(target), zero_state(2))

# Decode each seven-bit word before averaging. A corrected parity of 0
# means eigenvalue +1, and parity 1 means −1. Ignore the two ancilla wires.
function exact_mean(state)
    words, probabilities = sample_exact(state)
    return sum(p * (-1)^steane_readout(int2bin(w, 9)[1:7]).outcome
               for (w, p) in zip(words, probabilities))
end
ideal = [exact_mean(apply(output, rotation)) for rotation in rotations]
@assert ideal ≈ [0, 1, 0]
println("Ideal ⟨X_L, Y_L, Z_L⟩ = ", round.(ideal; digits=6))

# One fault after the second data CNOT in Z₁Z₃Z₅Z₇ spreads to Z₅Z₇.
# All syndrome bits stay zero. Ignoring the last flag gives the wrong Y_L.
faulty_z3 = [z3[1:4]; Op("Z", s); z3[5:end]]
damaged, record = apply(vcat(prep_stages[1:end-1]..., faulty_z3); track_measurements=true)
@assert record == [0, 0, 0, 0, 0, 0, 1]
@assert exact_mean(apply(damaged, [logical_s; rotations.Y])) ≈ -1
println("Injected Z on wire 8. Record = $record. Ignoring the flag gives Y_L = −1.")

# In a live round the same fault in the final Z check can be repaired.
# The repeat syndrome 010 would ordinarily suggest Z6. Flag 6 selects Z5 Z7.
encoded = code.encode(target)
clean = steane_flag_round(encoded)
@assert !clean.repeated && abs2(dot(encoded, clean.state)) ≈ 1
hook(loc) = loc.stage == :flagged && loc.check == 6 && loc.op.name == "CX" &&
            loc.op.qubit == 3 ? Op("Z", 8) : Op[]
repaired = steane_flag_round(encoded; fault=hook)
@assert repaired.first_syndrome == zeros(Int, 6) && repaired.flags == [0,0,0,0,0,1]
@assert repaired.syndrome == [0,1,0,0,0,0]
@assert abs2(dot(encoded, repaired.state)) ≈ 1
println("Live recovery for flag 6 and syndrome 010 000: ",
        join((op.name * string(op.qubit) for op in repaired.recovery), " "))
ec_circuits = tomography_circuits(prep_stages, logical_s, readouts, clean)
hook_circuits = tomography_circuits(prep_stages, logical_s, readouts, repaired; fault=hook)

# 4. Simulate both choices on the same accepted input to the round. These
# are two simulations, not a way of copying an unknown state on hardware.
function tomography(prepare, reset_pair, logical_s, readouts, shots, noise, readout_error)
    means = zeros(2, length(readouts))
    for (j, (basis, readout)) in enumerate(pairs(readouts))
        kept = repeats = flags = recoveries = 0
        minus, corrected = zeros(Int, 2), zeros(Int, 2)
        for _ in 1:shots
            state, checks = apply(prepare; noise, track_measurements=true)
            checks .⊻= rand(length(checks)) .< readout_error
            all(iszero, checks) || continue
            kept += 1
            # A reported zero can hide a measured one. Reset before removing
            # the two preparation ancillas. Resets and initialization are ideal.
            data = reduce_and_relabel_qubits(apply(state, reset_pair), collect(1:7))
            direct = apply(data, logical_s; noise)
            ec = steane_flag_round(direct; noise, measurement_error=readout_error)
            repeats += ec.repeated
            flags += any(!iszero, ec.flags)
            recoveries += !isempty(ec.recovery)
            for (i, block) in enumerate((direct, ec.state))
                _, bits = apply(block, readout; noise, track_measurements=true)
                bits .⊻= rand(7) .< readout_error
                result = steane_readout(bits)
                corrected[i] += result.corrected_qubit != 0
                minus[i] += result.outcome
            end
        end
        kept > 0 || error("No accepted preparations for $basis")
        means[:, j] = 1 .- 2 .* minus ./ kept
        println("$basis   kept $kept/$shots   EC repeats $repeats   flags $flags   recoveries $recoveries")
        for (i, label) in enumerate(("direct", "with EC"))
            println("  $label   readout corrections $(corrected[i])   (+, −) = ",
                    (kept - minus[i], minus[i]), "   minus fraction ", round(minus[i]/kept; digits=6))
        end
    end
    return means
end

means = tomography(prepare, reset_pair, logical_s, readouts, shots, noise, readout_error)
for (label, bloch) in zip(("Direct", "With EC"), eachrow(means))
    println(label, " ⟨X_L, Y_L, Z_L⟩ = ", round.(bloch; digits=4))
    # Project finite-shot means back to the Bloch ball only when necessary.
    x, y, z = bloch / max(1, norm(bloch))
    rho = (gate.I + x * gate.X + y * gate.Y + z * gate.Z) / 2
    display(round.(rho; digits=4))
    println("Fidelity to |+i_L⟩ = ", round(real(dot(target, rho * target)); digits=6))
end

# 5. Check the preparation guarantee separately from the random shots.
# With one Pauli fault the check bits are deterministic. For every accepted
# case, test overlap with the ideal block and its 21 one-qubit Pauli images.
function audit_preparation(prepare, prepared)
    paulis = ("X", "Y", "Z")
    correctable = [prepared, (apply(prepared, Op(p, q)) for p in paulis for q in 1:7)...]
    circuit = [Op.("I", 1:9); prepare]  # mark the nine initial |0⟩ preparations
    rejected = accepted = 0
    for (j, op) in enumerate(circuit)
        # A readout flip is X just before MZ. Insert all other faults just
        # after the operation, including all 15 nonidentity pairs after CX.
        k = op.name == "MZ" ? j - 1 : j
        wires = op.q == 1 ? (op.qubit,) : (op.qubit, op.target_qubit)
        choices = op.name == "MZ" ? ("X",) : ("I", paulis...)
        for names in Iterators.product(ntuple(_ -> choices, op.q)...)
            all(==("I"), names) && continue
            fault = [Op(p, q) for (p, q) in zip(names, wires) if p != "I"]
            state, bits = apply([circuit[1:k]; fault; circuit[k+1:end]]; track_measurements=true)
            if all(iszero, bits)
                @assert any(psi -> abs2(dot(psi, state)) ≈ 1, correctable) (j, names, wires)
                accepted += 1
            else
                rejected += 1
            end
        end
    end
    println("Single preparation faults   $rejected rejected   $accepted accepted and correctable")
end
audit_preparation(prepare, prepared)

# The gate and all basis changes are transversal. Try a Pauli after each
# physical gate and a bit flip just before each final Z measurement.
for (rotation, expected) in zip(rotations, ideal)
    gates = [logical_s; rotation]
    for (j, op) in enumerate(gates), p in ("X", "Y", "Z")
        faulty = [gates[1:j]; Op(p, op.qubit); gates[j+1:end]]
        @assert isapprox(exact_mean(apply(prepared, faulty)), expected; atol=1e-12)
    end
    rotated = apply(output, rotation)
    for q in 1:7
        @assert isapprox(exact_mean(apply(rotated, Op("X", q))), expected; atol=1e-12)
    end
end
println("All tested single faults in the logical gate and readout preserved the decoded means.")

# 6. Direct readout only, without sampling error. Since the target
# is the +1 eigenstate of Y, its overlap from tomography is (1 + ⟨Y⟩)/2.
# Thus the end-to-end infidelity is P(Y = −1 | accepted), including readout.
function y_error(preparation, y_gates, noise, r)
    N, n = get_N(preparation), get_N(y_gates)
    # After MZ, weight the true 0 and 1 branches by the probabilities of
    # recording 0. Acting on both sides of ρ squares these amplitudes.
    keep = Diagonal(sqrt.([1-r, r]))
    ops = QuantumOps[]
    for op in preparation
        push!(ops, op)
        op.name == "MZ" && push!(ops, Op("keep", keep, op.qubit; noisy=false))
    end
    state = apply(Matrix(to_rho(zero_state(N))), ops; noise)
    accepted = real(tr(state))
    data = partial_trace(state, fill(2, N), collect(n+1:N)) / accepted

    # A classical readout flip is equivalent to X just before measuring Z.
    flip = Noise1("bit_flip", r)
    measured = apply(data, [y_gates; [Op(flip, q) for q in 1:n]]; noise)
    words, weights = sample_exact(measured)
    @assert sum(weights) ≈ 1
    bit(w) = n == 1 ? w : steane_readout(int2bin(w, 7)).outcome
    error = sum(p * bit(w) for (w, p) in zip(words, weights))
    return (; accepted, error)
end

# The bare qubit uses S, then S† and H for Y readout. Retain both phase
# gates in every circuit because they have separate noise locations.
bare_y = [Op("S", 1), Op("SD", 1), Op("H", 1)]
steane_y = [logical_s; rotations.Y]
unflagged = filter(op -> op.qubit != f && op.target_qubit != f, prepare)
cases = (("Bare qubit", [Op("H", 1)], bare_y),
         ("Steane encoder only", encoder, steane_y),
         ("Checks without flags", unflagged, steane_y),
         ("Flagged Steane", prepare, steane_y))
println("\nExact direct readout with gate error $gate_error and readout error $readout_error")
for (name, prep, y_gates) in cases
    result = y_error(prep, y_gates, noise, readout_error)
    println(rpad(name, 23), "kept ", round(100 * result.accepted; digits=3),
            "%   P(Y = −1 | kept) = ", round(100 * result.error; digits=5), "%")
end
