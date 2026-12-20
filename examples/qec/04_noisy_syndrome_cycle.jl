# Step 4: Noisy Shor Syndrome Extraction & Complete Clifford Cycle
#
# Demonstrates verified cat-state syndrome extraction (`shor_qec_round`):
#   Step 1: Physically prepare |+_L⟩, inject Y₃, and recover with Shor extraction.
#   Step 2: Inject a single cat-readout flip to see the repeated-syndrome rule wait
#           until two consecutive complete syndromes agree.
#   Step 3: Run a full stochastic noisy cycle:
#           `steane_prepare(:zero)` -> logical H -> `shor_qec_round` -> `steane_measure(:X)`.
#
# Run from the repository root:
#   julia --project=. examples/qec/04_noisy_syndrome_cycle.jl

using BlueTangle, LinearAlgebra

# Editable noise rates for Step 3 (Steps 1–2 turn stochastic noise off to isolate faults).
gate_error = 5e-4
prep_error = 5e-4
measurement_error = 5e-4
noise = NoiseModel("depolarizing", gate_error)
code = steane_code()

# Step 1: Physical |+_L⟩ preparation + Shor recovery from an incoming Y₃ error.
println("=== Step 1: Physical preparation & Shor recovery of Y₃ ===")
prepared = steane_prepare(:plus)
incoming_fault = Op("Y", 3)
repaired = shor_qec_round(code, apply(prepared.state, incoming_fault))

expected_syndrome = pauli_syndrome(code, incoming_fault)
@assert repaired.syndrome == expected_syndrome
@assert length(repaired.history) == 2
@assert get_N(repaired.state) == 7
fid = abs2(dot(plus_state(1), code.decode(repaired.state)))
@assert isapprox(fid, 1; atol=1e-10)

println("Preparation locations: ", length(prepared.trace))
println("Predicted Y₃ syndrome: ", expected_syndrome)
println("Measured history:      ", repaired.history)
println("Recovery gates:        ", [(e.op.name, e.op.qubit) for e in repaired.trace if e.stage == :recovery])
println("Recovered fidelity:    ", fid)

# Step 2: Flip one cat-readout bit in round 1, check 1.
# Round 1 reports a false syndrome [1,0,0,0,0,0]; rounds 2 & 3 agree on [0,0,0,0,0,0].
println("\n=== Step 2: Single cat-readout fault (repeated-syndrome stopping rule) ===")
readout_fault = loc -> (
    loc.round == 1 && loc.check == 1 &&
    loc.kind == :measure && loc.stage == :cat_readout &&
    loc.op.qubit == code.n + 1
) ? Op("X", code.n + 1; noisy=false) : Op[]

repeated = shor_qec_round(code, repaired.state; fault=readout_fault)
false_syndrome = [1; zeros(Int, code.m - 1)]
@assert repeated.history == [false_syndrome, zeros(Int, code.m), zeros(Int, code.m)]
@assert isapprox(abs2(dot(plus_state(1), code.decode(repeated.state))), 1; atol=1e-10)
println("Measured history:      ", repeated.history)
println("Cat attempts / round:  ", repeated.attempts)

# Step 3: Complete stochastic noisy cycle: |0_L⟩ -> H_L -> Shor QEC -> X_L readout (ideal = 0).
println("\n=== Step 3: Full stochastic noisy Clifford cycle (p = $gate_error) ===")
try
    st0 = steane_prepare(:zero; noise, prep_error, measurement_error)
    after_H = code.apply(st0.state, "H", 1; noise)
    corrected = shor_qec_round(code, after_H; noise, prep_error, measurement_error)
    readout = steane_measure(code, corrected.state; basis=:X, noise, measurement_error)
    println("Preparation history:   ", st0.history)
    println("Recovery history:      ", corrected.history)
    println("Physical X bits:       ", readout.bits, " -> corrected: ", readout.corrected_bits)
    println("Logical X outcome:     ", readout.outcome, " (ideal: 0)")
    println("Locations simulated:   ", (prep=length(st0.trace), qec=length(corrected.trace), readout=length(readout.trace)))
catch err
    err isa QECProtocolFailure || rethrow()
    println("Noisy trajectory heralded abort: ", sprint(showerror, err))
end
