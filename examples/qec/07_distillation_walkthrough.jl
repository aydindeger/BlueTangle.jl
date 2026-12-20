# Step 7: 15-to-1 Magic-State Distillation Walkthrough (6-Wire Reference)
#
# Uses the unencoded 6-wire Reed–Muller reference circuit (`distill15`) to show:
#   Step 1: Physical preparation of a noisy raw magic state |A⟩ = T|+⟩.
#   Step 2: Clean 15-input distillation passing all four X checks (`0000`).
#   Step 3: One raw Z defect triggering rejection and retry (2 attempts, 30 inputs).
#   Step 4: Three aligned Z defects (columns 1, 2, 3: 0001 ⊕ 0010 ⊕ 0011 = 0000)
#           passing all checks while flipping the output to Z|A⟩.
#   Step 5: Exact ideal-Clifford acceptance and `35p³` error scaling table.
#
# For the fault-tolerant encoded factory (`steane_distill15`), see Step 8
# (`examples/qec/08_noisy_phase_estimation.jl`).
#
# Run from the repository root:
#   julia --project=. examples/qec/07_distillation_walkthrough.jl

using BlueTangle, LinearAlgebra, Printf

gate_error = 0.001
prep_error = 0.001
raw_phase_error = 0.02
reference_probabilities = [1e-4, 1e-3, 1e-2, 0.05]
noise = NoiseModel("depolarizing", gate_error)
A  = ComplexF64[1,  exp(im * pi / 4)] / sqrt(2)  # target magic state T|+⟩
ZA = ComplexF64[1, -exp(im * pi / 4)] / sqrt(2)  # phase-flipped state Z|A⟩

# Step 1: Noisy physical raw magic-state preparation.
raw = raw_magic_state(; noise, prep_error, phase_error=raw_phase_error)
@assert isapprox(norm(raw.state), 1; atol=1e-12)
@assert [loc.stage for loc in raw.trace] == [:raw_prep, :raw_h, :raw_t]
println("Step 1 — Noisy raw |A⟩ overlap: ", abs2(dot(A, raw.state)),
        " (extra Z sampled: ", raw.trace[end].phase_error_applied, ")")

# Step 2: Clean 15-to-1 distillation run.
ideal = distill15(; max_attempts=1)
@assert ideal.attempts == 1 && ideal.raw_states == 15 && ideal.syndromes == [zeros(Int, 4)]
@assert isapprox(abs2(dot(A, ideal.state)), 1; atol=1e-12)
println("Step 2 — Ideal run:             ", ideal.raw_states, " raw states, checks = ", ideal.syndromes)

# Step 3: Single raw Z defect on column 1 of attempt 1 -> rejected, second attempt passes.
one_bad = loc -> (loc.stage == :raw_t && loc.attempt == 1 && loc.check == 1) ?
    [Op("Z", loc.op.qubit; noisy=false)] : Op[]
retried = distill15(; fault=one_bad, max_attempts=2)
@assert retried.attempts == 2 && retried.raw_states == 30
@assert retried.syndromes == [[0, 0, 0, 1], zeros(Int, 4)]
@assert isapprox(abs2(dot(A, retried.state)), 1; atol=1e-12)
println("Step 3 — One raw Z defect:      checks = ", retried.syndromes,
        ", attempts = ", retried.attempts, ", raw states = ", retried.raw_states)

# Step 4: Three aligned defects (columns 1, 2, 3) cancel in the checks -> undetected Z|A⟩.
three_bad = loc -> (loc.stage == :raw_t && loc.check in (1, 2, 3)) ?
    [Op("Z", loc.op.qubit; noisy=false)] : Op[]
undetected = distill15(; fault=three_bad, max_attempts=1)
@assert undetected.syndromes == [zeros(Int, 4)]
@assert isapprox(abs2(dot(ZA, undetected.state)), 1; atol=1e-12)
println("Step 4 — Three aligned Zs:      checks = ", undetected.syndromes, " -> accepted Z|A⟩ (logical error!)")

# Step 5: Exact ideal-Clifford reference table vs. leading 35p³ approximation.
println("\nStep 5 — Ideal-Clifford reference statistics (independent raw Z probability p):")
@printf("%9s %12s %14s %14s %12s\n", "p", "P(accept)", "P(error|acc)", "35*p^3", "mean raw")
for p in reference_probabilities
    ref = distillation15_statistics(p)
    @assert 0 < ref.output_error < p && ref.mean_raw_states >= 15
    @printf("%9.1e %12.8f %14.6e %14.6e %12.5f\n",
            p, ref.acceptance, ref.output_error, 35p^3, ref.mean_raw_states)
end
p0 = first(reference_probabilities)
@assert isapprox(distillation15_statistics(p0).output_error / (35p0^3), 1; rtol=0.01)
