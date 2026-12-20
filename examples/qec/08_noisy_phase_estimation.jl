# Step 8: Full Noisy Encoded Factory & Ramsey Phase Estimation
#
# Combines every fault-tolerant gadget into one complete physical simulation:
#   1. Run the encoded 15-to-1 factory (`steane_distill15`, 42-wire entangled MPS,
#      47-wire physical peak) to produce a fresh magic state per trial.
#   2. Prepare computational |+_L⟩ (`steane_prepare`), consume the magic state
#      to apply logical T (`steane_t`), and run noisy Shor QEC (`shor_qec_round`).
#   3. Measure logical X and Y (`steane_measure`) to estimate the π/4 phase of T|+⟩
#      and report accepted shots, aborted trials, Wilson 95% intervals, and raw-state cost.
#
# Run from the repository root:
#   julia --project=. examples/qec/08_noisy_phase_estimation.jl

using BlueTangle, LinearAlgebra

# Editable experiment parameters (increase `shots` for tighter phase statistics).
shots = 2                 # independent trials per basis (each runs a fresh factory)
gate_error = 1e-4         # depolarizing probability per operand
prep_error = 1e-4         # X error after physical |0⟩ preparation
measurement_error = 1e-4  # bit-flip probability on physical readout
raw_error = 0.01          # extra Z error after each raw physical T
factory_max_attempts = 5
cutoff = 1e-12            # MPS singular-value truncation threshold

noise = NoiseModel("depolarizing", gate_error)
code = steane_code()

# Step 1: Print Reed–Muller distance and ideal-Clifford distillation reference.
rm_dist = code_distance(reed_muller_code(); max_weight=7)
@assert (rm_dist.distance, rm_dist.dx, rm_dist.dz) == (3, 7, 3)
println("Step 1 — Reference parameters:")
println("  Reed–Muller distance:      d = $(rm_dist.distance) (dX = $(rm_dist.dx), dZ = $(rm_dist.dz))")
println("  Ideal-Clifford reference:  ", distillation15_statistics(raw_error))

# Step 2: Define one end-to-end noisy Ramsey trial (factory first -> 47q peak).
function phase_trial(code, basis; noise, prep_error, measurement_error,
                     raw_error, factory_max_attempts, cutoff, count_factory)
    factory = steane_distill15(; noise, prep_error, measurement_error, raw_error,
                               max_attempts=factory_max_attempts, cutoff, fault=count_factory)
    prepared  = steane_prepare(:plus; noise, prep_error, measurement_error)
    injected  = steane_t(code, prepared.state, factory.state; noise, measurement_error)
    corrected = shor_qec_round(code, injected.state; noise, prep_error, measurement_error)
    # Apply transversal S† before X readout to measure the Y quadrature.
    state    = basis == :Y ? code.apply(corrected.state, "SD", 1; noise) : corrected.state
    measured = steane_measure(code, state; basis=:X, noise, measurement_error)
    return (bit=measured.outcome, factory_attempts=factory.attempts,
            raw_states=factory.raw_states, factory_history=factory.history)
end

function wilson95(p_hat, n)
    n == 0 && return (NaN, NaN)
    z = 1.959963984540054
    denom = 1 + z^2 / n
    center = (p_hat + z^2 / (2n)) / denom
    radius = z * sqrt(p_hat * (1 - p_hat) / n + z^2 / (4n^2)) / denom
    return (max(0.0, center - radius), min(1.0, center + radius))
end

# Step 3: Run X and Y trials and track all completed, rejected, and aborted work.
println("\nStep 2 — Running noisy factory-to-readout trials ($shots per basis):")
results = Dict{Symbol,Any}()
for basis in (:X, :Y)
    bits = Int[]
    aborted = total_attempts = total_raw = 0
    for shot in 1:shots
        attempt_count, raw_count = Ref(0), Ref(0)
        count_factory = loc -> begin
            attempt_count[] = max(attempt_count[], loc.factory_attempt)
            if loc.component == :raw && loc.stage == :raw_prep && loc.op.qubit == 1
                raw_count[] += 1
            end
            Op[]
        end
        println("  Basis $basis, trial $shot/$shots...")
        flush(stdout)
        try
            res = phase_trial(code, basis; noise, prep_error, measurement_error,
                              raw_error, factory_max_attempts, cutoff, count_factory)
            @assert res.raw_states == raw_count[] && res.factory_attempts == attempt_count[]
            push!(bits, res.bit)
            println("    logical bit = $(res.bit), attempts = $(res.factory_attempts), raw states = $(res.raw_states)")
        catch err
            err isa QECProtocolFailure || rethrow()
            aborted += 1
            println("    heralded abort: ", sprint(showerror, err))
        end
        total_attempts += attempt_count[]
        total_raw += raw_count[]
    end
    completed = length(bits)
    p_zero = completed == 0 ? NaN : count(iszero, bits) / completed
    results[basis] = (; p_zero, wilson_interval95=wilson95(p_zero, completed),
                       completed, aborted, factory_attempts=total_attempts, raw_states=total_raw)
    println("  Summary ($basis): ", results[basis])
end

# Step 4: Reconstruct the estimated phase from the X and Y quadratures.
cos_phi = 2 * results[:X].p_zero - 1
sin_phi = 2 * results[:Y].p_zero - 1
phase_est = (cos_phi == 0 && sin_phi == 0) ? NaN : atan(sin_phi, cos_phi)
println("\nStep 3 — Phase estimate:")
println("  Estimated φ: ", phase_est, " rad  (ideal: ", pi / 4, " rad)")
println("  Ideal P(0):  ", (1 + inv(sqrt(2))) / 2)
