# Unified backend dispatch, sampling, measurement summaries, readout mitigation,
# classical shadows, magnetization moments, and entanglement entropy.

# =============================================================================
# Backend selection & generic multi-op `apply`
# =============================================================================

function _require_phasepoly()
    isempty(methods(phasepoly)) &&
        throw(ArgumentError("backend :phasepoly requires the optional PhasePoly package; install it and run `import PhasePoly` first"))
end

function _split_phasepoly_kwargs(kwargs)
    sim_d = Dict{Symbol,Any}()
    sv_d = Dict{Symbol,Any}()
    for (k, v) in pairs(kwargs)
        if k === :max_nonzeros
            sv_d[k] = v
        else
            sim_d[k] = v
        end
    end
    return (; sim_d...), (; sv_d...)
end

function _backend_keywords(backend_name::String)
    if backend_name == "tensor"
        return (:cutoff, :maxdim)
    elseif backend_name == "camps"
        return (:cutoff, :maxdim, :disentangle, :nsweeps)
    elseif backend_name == "phasepoly"
        return (:max_h, :max_cccz, :max_ccs, :max_nonzeros)
    end
    return ()
end

function _resolve_backend(backend::Union{Symbol,AbstractString})
    b = lowercase(String(backend))
    if b in ("statevector", "state_vector", "state", "sv")
        return "statevector"
    elseif b in ("density_matrix", "density", "dm", "rho")
        return "density_matrix"
    elseif b in ("tensor", "tensor_network", "tn", "mps")
        return "tensor"
    elseif b in ("camps", "clifford_mps", "clifford-mps")
        return "camps"
    elseif b in ("phasepoly", "phase_poly", "phase-poly")
        return "phasepoly"
    end
    throw(ArgumentError("Unsupported backend `$backend`. Use `:statevector`, `:tensor`, `:camps`, `:density_matrix`, or `:phasepoly`."))
end

function _state_from_backend(backend, sv_fn, mps_fn, camps_fn)
    backend_name = _resolve_backend(backend)
    if backend_name == "statevector"
        return sv_fn()
    elseif backend_name == "density_matrix"
        s = sv_fn()
        return s * s'
    elseif backend_name == "tensor"
        return mps_fn()
    elseif backend_name == "camps"
        return camps_fn()
    elseif backend_name == "phasepoly"
        throw(ArgumentError("PhasePoly represents circuits directly; use `apply(ops; backend=:phasepoly)` or `phasepoly(ops)`"))
    end
end

function _initial_backend_state(backend_name::String, N::Int)
    if backend_name == "tensor"
        return zero_state(N_MPS(N))
    elseif backend_name == "camps"
        return CAMPSState(N)
    elseif backend_name == "density_matrix"
        s = zero_state(N)
        return s * s'
    end
    return zero_state(N)
end

# Generic `apply` overloads for single tuple and operation lists on non-statevector backends.
apply(psi::Union{AbstractVector{<:Number},AbstractMatrix,it.MPS}, op::Tuple; kwargs...) =
    apply(psi, Op(op...); kwargs...)

function apply(
    psi::it.MPS,
    vector_of_ops::Union{_OpList,AbstractVector{Any}};
    noise::Union{NoiseModel,Bool}=false,
    track_measurements::Bool=false,
    kwargs...
)
    mid_measurements = Int[]
    for item in vector_of_ops
        op = _as_op(item)
        if track_measurements
            psi, new_vals = apply(psi, op; noise=noise, track_measurements=true, kwargs...)
            append!(mid_measurements, new_vals)
        else
            psi = apply(psi, op; noise=noise, kwargs...)
        end
    end
    return track_measurements ? (psi, mid_measurements) : psi
end

"""
    apply(state, ops; noise=false, track_measurements=false, kwargs...)
    apply(ops; N=get_N(ops), backend=:statevector, noise=false,
          track_measurements=false, layout=nothing, kwargs...)

Apply operations in their listed order to an existing state (`:statevector`,
`:density_matrix`, `:tensor`/`:mps`, or `CAMPSState`), or starting from `|0…0⟩`
in the requested `backend` (`:statevector`, `:density_matrix`, `:tensor`,
`:camps`, or `:phasepoly`). `ops` may be a single `QuantumOps` or tuple
shorthand (e.g. `("H", 1)`), or a vector of `QuantumOps`, tuple shorthands
(e.g. `[("H", 1), ("CX", 1, 2)]`), or a mix of both.

By default, density matrices sum measurement and noise branches, while
statevectors, MPS, and CAMPS follow one sampled trajectory. Pass
`track_measurements=true` to return `(final_state, bits)`, conditioning density
matrices on the sampled measurement outcomes and recording each explicit
mid-circuit measurement bit (`MX`, `MY`, `MZ`, `MR`, `ifOp`) in operation
order. No routing or scheduling is performed unless `layout` is supplied.
"""
function apply(ops::Union{QuantumOps,Tuple,_OpList,AbstractVector{Any}};
               N::Int=-1,
               backend::Union{Symbol,AbstractString}=:statevector,
               noise::Union{NoiseModel,Bool}=false,
               track_measurements::Bool=false,
               layout::Union{Nothing,Layout}=nothing,
               kwargs...)
    op_list = ops isa _OpInput ? QuantumOps[_as_op(ops)] : _as_ops(ops)
    inferred_N = get_N(op_list)
    N = N == -1 ? inferred_N : N
    N > 0 || throw(ArgumentError("N must be positive; supply N explicitly for an empty operation list"))
    N >= inferred_N || throw(ArgumentError("N must include every operated qubit"))
    op_list = isnothing(layout) ? op_list : route(op_list, layout)
    N = max(N, get_N(op_list))
    backend_name = _resolve_backend(backend)
    _unsupported_keyword_check(kwargs, (_backend_keywords(backend_name)..., :pars))

    if backend_name == "phasepoly"
        _require_phasepoly()
        noise === false || throw(ArgumentError("backend :phasepoly supports only noiseless circuits"))
        haskey(kwargs, :pars) && throw(ArgumentError("backend :phasepoly accepts only bound unitary operations"))
        sim_kw, _ = _split_phasepoly_kwargs(kwargs)
        pp_state = phasepoly(op_list; nqubits=N, sim_kw...)
        return track_measurements ? (pp_state, Int[]) : pp_state
    end

    initial = _initial_backend_state(backend_name, N)
    return apply(initial, op_list; noise=noise, track_measurements=track_measurements, kwargs...)
end

function apply(qasm_or_path::AbstractString;
               backend::Union{Symbol,AbstractString}=:statevector,
               noise::Union{NoiseModel,Bool}=false,
               track_measurements::Bool=false,
               layout::Union{Nothing,Layout}=nothing,
               is_file::Union{Nothing,Bool}=nothing,
               kwargs...)
    qasm = _qasm_to_source(qasm_or_path; is_file=is_file)
    ops = from_qasm(qasm)
    return apply(ops; backend=backend, noise=noise, track_measurements=track_measurements,
                 layout=layout, kwargs...)
end

# =============================================================================
# Sample aggregation, expectations, magnetization moments, and entropy
# =============================================================================

"""
    get_probs_from_sample(sample::Vector, N::Int) -> (Vector, Vector)

Count integer outcomes sampled from an `N`-qubit register. Return
`(outcomes, frequencies)`, with the observed outcomes sorted in ascending order
and each frequency equal to its count divided by the number of samples.
"""
function get_probs_from_sample(sample::Vector, N::Int)
    T = N < 8sizeof(Int) ? Int : BigInt
    counts = Dict{T,Int}()
    for outcome in sample
        oi = T(outcome)
        counts[oi] = get(counts, oi, 0) + 1
    end
    total_samples = length(sample)
    outcomes = sort!(collect(keys(counts)))
    probs = Float64[counts[o] / total_samples for o in outcomes]
    return outcomes, probs
end

sample_state(state::Union{AbstractVector,AbstractMatrix}, shots::Int) =
    get_probs_from_sample(sample(state, shots), get_N(state))
sample_state(psi::it.MPS, shots::Int) =
    get_probs_from_sample(sample(psi, shots), get_N(psi))

function _sample_to_expectation(bprob::Tuple, qubits::Vector)
    focks, probs = bprob
    probsum = 0.0
    @inbounds for (f, p) in zip(focks, probs)
        parity = false
        for q in qubits
            parity = xor(parity, isodd(f[q]))
        end
        probsum += parity ? -p : p
    end
    return probsum
end

function _bitstr_expectation(bitstr, probs, N::Int, qubits)
    all(q -> q isa Integer && 1 <= q <= N, qubits) ||
        throw(ArgumentError("qubit indices must lie in 1:$N"))
    acc = 0.0
    @inbounds for i in eachindex(bitstr, probs)
        b = bitstr[i]
        parity = false
        for q in qubits
            parity = xor(parity, !iszero((b >> (N - q)) & 1))
        end
        acc += parity ? -probs[i] : probs[i]
    end
    return acc
end

"""
    expect(m::Measurement, qubit::Int)

Return the expectation value on one qubit from the outcome weights. Use
`m.expect` for the vector of expectations on all qubits, in the measurement's
recorded basis.
"""
expect(m::Measurement, qubit::Int) = _bitstr_expectation(m.bitstr, m.sample, m.number_of_qubits, (qubit,))

"""
    correlation(m::Measurement, qubits::Vector)

Return the expectation of the product of measured eigenvalues on `qubits`.
Each recorded bit contributes `(-1)^bit`; for Z-basis data, `[1, 3]` therefore
gives ⟨Z₁Z₃⟩. The calculation uses the probabilities or signed weights in `m`.
"""
correlation(m::Measurement, qubits::Vector) = _bitstr_expectation(m.bitstr, m.sample, m.number_of_qubits, qubits)

"""
    mag_moments(rho::AbstractMatrix, op_str::String, moment_order::Int)
    mag_moments(rho::AbstractMatrix, op_str::String; max_moment=12)

Return `tr(rho * M^moment_order)` (or orders `1:max_moment`), where `M` is the
sum of the single-qubit operator `op_str` over all qubits.
"""
function mag_moments(rho::AbstractMatrix, op_str::String, moment_order::Int)
    moment_order >= 0 || throw(ArgumentError("moment order must be nonnegative"))
    N = get_N(rho)
    moment_order == 0 && return real(la.tr(rho))
    N == 0 && return zero(real(la.tr(rho)))
    mag_op = sum(hilbert(N, gates(op_str), i) for i in 1:N)
    return real(la.tr(mag_op^moment_order * rho))
end

function mag_moments(rho::AbstractMatrix, op_str::String; max_moment::Int=12)
    max_moment >= 0 || throw(ArgumentError("max_moment must be nonnegative"))
    max_moment == 0 && return Float64[]
    N = get_N(rho)
    N == 0 && return zeros(Float64, max_moment)
    mag_op = sum(hilbert(N, gates(op_str), i) for i in 1:N)
    moments = Vector{Float64}(undef, max_moment)
    current = rho
    for ord in 1:max_moment
        current = mag_op * current
        moments[ord] = real(la.tr(current))
    end
    return moments
end

function mag_cumulants(rho::AbstractMatrix, op_str::String, cumulant_order::Int; max_moment::Int=12)
    return cumulants_from_moments(mag_moments(rho, op_str; max_moment=max_moment), cumulant_order)
end

function mag_cumulants(rho::AbstractMatrix, op_str::String; max_moment::Int=12)
    return cumulants_from_moments(mag_moments(rho, op_str; max_moment=max_moment))
end

"""
    mag_moments(m::Measurement, moment_order::Int)
    mag_moments(m::Measurement; max_moment=12)

Compute moments of the total measured magnetization `N - 2*number_of_ones`
using the outcome weights in `m`. The keyword form returns orders 1 through
`max_moment`, in the basis recorded by the measurement.
"""
mag_moments(m::Measurement, moment_order::Int) =
    mag_moments(m.number_of_qubits, m.bitstr, m.sample, moment_order)

function mag_moments(m::Measurement; max_moment::Int=12)
    return _mag_moments_all(m.number_of_qubits, m.bitstr, m.sample, max_moment)
end

function _low_bit_ones(b::Integer, N::Int)
    if b isa Int && N < 8sizeof(Int)
        mask = (1 << N) - 1
        return count_ones(b & mask)
    end
    ones = 0
    for shift in 0:(N - 1)
        ones += Int((b >> shift) & 1)
    end
    return ones
end

function mag_moments(number_of_qubits::Int, bitstr::Union{UnitRange,Vector},
                     sample::Union{sa.SparseVector,Vector}, moment_order::Int)
    moment = 0.0
    @inbounds for i in eachindex(bitstr, sample)
        mag = float(number_of_qubits - 2 * _low_bit_ones(bitstr[i], number_of_qubits))
        moment += mag^moment_order * sample[i]
    end
    return moment
end

function _mag_moments_all(N::Int, bitstr, sample, max_moment::Int)
    moments = zeros(Float64, max_moment)
    max_moment == 0 && return moments
    @inbounds for i in eachindex(bitstr, sample)
        p = float(sample[i])
        mag = float(N - 2 * _low_bit_ones(bitstr[i], N))
        val = p * mag
        moments[1] += val
        for ord in 2:max_moment
            val *= mag
            moments[ord] += val
        end
    end
    return moments
end

function mag_cumulants(m::Measurement, cumulant_order::Int; max_moment::Int=12)
    return cumulants_from_moments(mag_moments(m; max_moment=max_moment), cumulant_order)
end

function calculate_high_moments(psi::it.MPS, sites::Vector, direction::String="Z", max_moment_order::Int=10)
    N = length(psi)
    os = it.OpSum()
    for j in 1:N
        os += direction, j
    end
    W0 = it.MPO(os, sites)
    moments_MPO = Float64[]
    W = deepcopy(W0)
    for _ in 1:max_moment_order
        push!(moments_MPO, real(it.inner(psi', W, psi)))
        W = it.apply(W, W0)
    end
    return moments_MPO
end

"""
    entanglement_entropy(psi::AbstractVector; spectrum_bool=nothing)

Compute the entropy across the cut separating the last `floor(N/2)` qubits
from the rest of a normalized pure state, using natural logarithms.

Return `(entropy, spectrum)` by default. Set `spectrum_bool=false` to return
only the entropy, or `true` for the tuple. The spectrum contains `-log(p)`
for the nonzero Schmidt probabilities `p`.
"""
function entanglement_entropy(psi::AbstractVector; spectrum_bool::Union{Nothing,Bool}=nothing)
    N = get_N(psi)
    partA = N ÷ 2
    amplitudes = Matrix{ComplexF64}(reshape(psi, (1 << partA, 1 << (N - partA))))
    probabilities = filter(>(0.0), la.svdvals(amplitudes) .^ 2)
    entropy = -sum(p -> p * log(p), probabilities)
    return spectrum_bool === false ? entropy : (entropy, -log.(probabilities))
end

"""
    entanglement_entropy(rho::AbstractMatrix; spectrum_bool=nothing)

Return `(entropy, spectrum)` for the reduced density matrix of the last
`floor(N/2)` qubits, using natural logarithms. Set `spectrum_bool=false` for
just the entropy, or `true` for the tuple.
"""
function entanglement_entropy(rho::AbstractMatrix; spectrum_bool::Union{Nothing,Bool}=nothing)
    N = get_N(rho)
    reduced = partial_trace(rho, fill(2, N), collect(1:(N - N ÷ 2)))
    probabilities = la.eigvals(la.Hermitian(Matrix(reduced)))
    minimum(probabilities) >= -1e-12 ||
        throw(ArgumentError("density matrix must be positive semidefinite"))
    probabilities = sort!(filter(>(0.0), probabilities); rev=true)
    entropy = -sum(p -> p * log(p), probabilities)
    return spectrum_bool === false ? entropy : (entropy, -log.(probabilities))
end

# =============================================================================
# Readout mitigation & `Measurement` construction
# =============================================================================

function _readout_response_inverse(readout_noise::QuantumChannel)
    readout_noise.q == 1 || throw(ArgumentError("readout noise must be a single-qubit channel"))
    response = zeros(Float64, 2, 2)
    for (outcome, projector) in enumerate((gate.P0, gate.P1))
        effect = sum(K' * projector * K for K in readout_noise.kraus)
        isapprox(effect, la.Diagonal(la.diag(effect)); atol=1e-12, rtol=1e-12) ||
            throw(ArgumentError("readout mitigation requires measured populations to be independent of input coherences"))
        response[outcome, :] = real.(la.diag(effect))
    end
    la.rank(response) == 2 ||
        throw(ArgumentError("readout mitigation requires an invertible classical response matrix"))
    return inv(response)
end

function _measurement_mitigate_inv_matrix(N::Int, readout_noise::QuantumChannel)
    inverse = _readout_response_inverse(readout_noise)
    return foldl(kron, (inverse for _ in 1:N); init=ones(1, 1))
end

function _mitigate_probabilities(bitstr, probabilities, N::Int, readout_noise::QuantumChannel)
    inverse = _readout_response_inverse(readout_noise)
    corrected = zeros(Float64, _statevector_dim(N))
    for (b, p) in zip(bitstr, probabilities)
        corrected[b + 1] = p
    end
    i11, i12, i21, i22 = inverse[1, 1], inverse[1, 2], inverse[2, 1], inverse[2, 2]
    # Fast Walsh-like 2×2 butterfly: O(N * 2^N) without building a 4^N matrix.
    @inbounds for shift in 0:(N - 1)
        stride = 1 << shift
        step = stride << 1
        for block in 0:step:(length(corrected) - 1), offset in 1:stride
            i = block + offset
            j = i + stride
            a, b = corrected[i], corrected[j]
            corrected[i] = i11 * a + i12 * b
            corrected[j] = i21 * a + i22 * b
        end
    end
    corrected ./= sum(corrected)
    return collect(0:(length(corrected) - 1)), corrected
end

# Single-pass, allocation-free calculation of per-qubit expectations and 12 magnetization moments.
function _measurement_from_probs(bitstr, probabilities, N::Int, shots::Int,
                                 basis::String, label::String,
                                 mid_measurements::Vector{Vector{Int}}=Vector{Int}[])
    expectations = zeros(Float64, N)
    moments = zeros(Float64, 12)
    @inbounds for i in eachindex(bitstr, probabilities)
        b = bitstr[i]
        p = float(probabilities[i])
        ones = 0
        for q in 1:N
            bit = Int((b >> (N - q)) & 1)
            ones += bit
            expectations[q] += bit == 0 ? p : -p
        end
        mag = float(N - 2 * ones)
        val = p * mag
        moments[1] += val
        for ord in 2:12
            val *= mag
            moments[ord] += val
        end
    end
    return Measurement(bitstr, probabilities, expectations, moments, basis, shots, label, N, mid_measurements)
end

"""
    Measurement(samples::Vector{<:Integer}, N::Int; label="sample to measurement")

Summarize existing integer outcomes from an `N`-qubit register. Outcomes must
lie in `0:2^N-1`.
"""
function Measurement(samples::Vector{<:Integer}, N::Int; label::String="sample to measurement")
    N >= 0 || throw(ArgumentError("N must be nonnegative"))
    isempty(samples) && throw(ArgumentError("at least one sample is required"))
    limit = big(1) << N
    all(outcome -> 0 <= outcome < limit, samples) ||
        throw(ArgumentError("samples must be integer outcomes in 0:2^N-1"))
    bitstr, probabilities = get_probs_from_sample(samples, N)
    return _measurement_from_probs(bitstr, probabilities, N, length(samples), "0", label)
end

# =============================================================================
# High-level `measure`, `sample`, and `shadow`
# =============================================================================

function _samples_to_measurement(samples::Vector{<:Integer}, N::Int, options::Options;
                                 mid_measurements::Vector{Vector{Int}}=Vector{Int}[])
    bitstr, probabilities = get_probs_from_sample(samples, N)
    if options.measurement_mitigate && options.readout_noise isa QuantumChannel
        bitstr, probabilities = _mitigate_probabilities(bitstr, probabilities, N, options.readout_noise)
    end
    return _measurement_from_probs(bitstr, probabilities, N, length(samples),
                                   options.measurement_basis, options.circuit_name, mid_measurements)
end

function _execution_ops(ops::Vector{<:QuantumOps}, options::Options)
    options.twirl || return ops
    operations = QuantumOps[]
    for op in ops
        if _is_twirlable(op)
            append!(operations, apply_twirl(op))
        else
            push!(operations, op)
        end
    end
    return operations
end

function _final_measurement(state, options::Options; kwargs...)
    basis = options.measurement_basis
    basis in ("X", "Y", "Z", "R") || throw(ArgumentError("measurement_basis must be X, Y, Z, or R"))
    for qubit in 1:get_N(state)
        name = basis == "R" ? rand(("H", "HSP", "I")) : basis == "X" ? "H" : basis == "Y" ? "HSP" : "I"
        name != "I" && (state = apply(state, Op(name, qubit); kwargs...))
        if options.readout_noise isa QuantumChannel
            channel = options.readout_noise
            channel.q == 1 || throw(ArgumentError("readout noise must be a single-qubit channel"))
            state = apply(state, OpQC(channel.name, channel.kraus, qubit); kwargs...)
        end
    end
    return state
end

_has_state_callback(op::QuantumOps) = false
_has_state_callback(op::OpF) = op.data isa Function ||
    (op.data isa Vector{<:QuantumOps} && any(_has_state_callback, op.data))

_has_explicit_measurement(op::QuantumOps) = op isa ifOp || op.type == "🔬"
_has_explicit_measurement(op::OpF) =
    op.data isa Vector{<:QuantumOps} && any(_has_explicit_measurement, op.data)

function _sample_circuit(ops::Vector{<:QuantumOps}, number_of_experiment::Int;
                         options::Options, N::Int, layout::Union{Nothing,Layout},
                         backend::Union{Symbol,AbstractString}, kwargs...)
    number_of_experiment >= 0 || throw(ArgumentError("shots must be nonnegative"))
    N > 0 || throw(ArgumentError("N must be positive; supply N explicitly for an empty operation list"))
    N >= get_N(ops) || throw(ArgumentError("N must include every operated qubit"))
    ops = isnothing(layout) ? ops : route(ops, layout)
    N = max(N, get_N(ops))
    backend_name = _resolve_backend(backend)
    _unsupported_keyword_check(kwargs, _backend_keywords(backend_name))
    T = N < 8sizeof(Int) ? Int : BigInt
    all_sample = T[]
    mid_measurements = Vector{Int}[]

    if backend_name == "phasepoly"
        _require_phasepoly()
        options.noise === false || throw(ArgumentError("backend :phasepoly supports only noiseless circuits"))
        options.readout_noise === false || throw(ArgumentError("backend :phasepoly does not support readout noise"))
        basis = options.measurement_basis
        basis in ("X", "Y", "Z", "R") || throw(ArgumentError("measurement_basis must be X, Y, Z, or R"))
        sim_kw, sv_kw = _split_phasepoly_kwargs(kwargs)
        reuse_state = !options.twirl && basis != "R"
        repetitions = reuse_state ? min(1, number_of_experiment) : number_of_experiment
        for _ in 1:repetitions
            exec_ops = QuantumOps[_execution_ops(ops, options)...]
            for qubit in 1:N
                name = basis == "R" ? rand(("H", "HSP", "I")) : basis == "X" ? "H" : basis == "Y" ? "HSP" : "I"
                name != "I" && push!(exec_ops, Op(name, qubit))
            end
            pp_state = phasepoly(exec_ops; nqubits=N, sim_kw...)
            vec = to_state(pp_state; sv_kw...)
            append!(all_sample, sample(vec, reuse_state ? number_of_experiment : 1))
        end
        return (samples=all_sample, N=N, mid_measurements=mid_measurements)
    end

    has_mid = any(_has_explicit_measurement, ops)
    stochastic = options.noise != false || options.readout_noise != false ||
                 has_mid || any(op -> op isa OpQC || op isa OpF, ops)
    reuse_state = ((backend_name == "density_matrix" && !has_mid) || !stochastic) &&
                  !any(_has_state_callback, ops) && !options.twirl && options.measurement_basis != "R"
    repetitions = reuse_state ? min(1, number_of_experiment) : number_of_experiment
    for _ in 1:repetitions
        initial = _initial_backend_state(backend_name, N)
        if has_mid
            state, bits = apply(initial, _execution_ops(ops, options);
                                noise=options.noise, track_measurements=true, kwargs...)
            push!(mid_measurements, bits)
        else
            state = apply(initial, _execution_ops(ops, options); noise=options.noise, kwargs...)
        end
        state = _final_measurement(state, options; kwargs...)
        append!(all_sample, sample(state, reuse_state ? number_of_experiment : 1))
    end
    return (samples=all_sample, N=N, mid_measurements=mid_measurements)
end

"""
    measure(state; label="state to measurement")
    measure(state, shots; label="state to measurement")
    measure(ops, shots; options=Options(), N=get_N(ops), layout=nothing, backend=:statevector, kwargs...)
    measure(qasm_or_path::AbstractString, shots::Int=1; ...)

Return device-like measurement statistics (`Measurement`) for a state or circuit.
Omitting `shots` on a state uses exact probabilities (MPS/CAMPS limited to 16 qubits).
"""
function measure(state::Union{AbstractVector{<:Number},AbstractMatrix,it.MPS},
                 number_of_experiment::Int=-1; label::String="state to measurement")
    number_of_experiment == -1 || number_of_experiment > 0 ||
        throw(ArgumentError("shots must be positive, or -1 for exact probabilities"))
    N = get_N(state)
    bitstr, probabilities = number_of_experiment == -1 ? sample_exact(state) : sample_state(state, number_of_experiment)
    return _measurement_from_probs(bitstr, probabilities, N, number_of_experiment, "0", label)
end

function measure(ops::Vector{<:QuantumOps}, number_of_experiment::Int;
                 options::Options=Options(), N::Int=get_N(ops),
                 layout::Union{Nothing,Layout}=nothing,
                 backend::Union{Symbol,AbstractString}=:statevector, kwargs...)
    number_of_experiment > 0 || throw(ArgumentError("shots must be positive"))
    result = _sample_circuit(ops, number_of_experiment; options, N, layout, backend, kwargs...)
    return _samples_to_measurement(result.samples, result.N, options; mid_measurements=result.mid_measurements)
end

measure(ops::_OpList, number_of_experiment::Int; kwargs...) =
    measure(_as_ops(ops), number_of_experiment; kwargs...)

function measure(v::AbstractVector{Any}, number_of_experiment::Int; kwargs...)
    if !isempty(v) && all(x -> x isa Number, v)
        return measure(Number[x for x in v], number_of_experiment; kwargs...)
    end
    return measure(_as_ops(v), number_of_experiment; kwargs...)
end

function measure(qasm_or_path::AbstractString, number_of_experiment::Int=1;
                 options::Options=Options(), layout::Union{Nothing,Layout}=nothing,
                 backend::Union{Symbol,AbstractString}=:statevector,
                 is_file::Union{Nothing,Bool}=nothing, kwargs...)
    ops = from_qasm(_qasm_to_source(qasm_or_path; is_file=is_file))
    return measure(ops, number_of_experiment; options=options, layout=layout, backend=backend, kwargs...)
end

"""
    sample(ops, shots; options=Options(), N=get_N(ops), layout=nothing, backend=:statevector, kwargs...)
    sample(qasm_or_path::AbstractString, shots::Int=1; ...)

Return raw computational-basis outcomes as integers, starting each shot in `|0…0⟩`.
"""
function sample(ops::Vector{<:QuantumOps}, shots::Int;
                options::Options=Options(), N::Int=get_N(ops),
                layout::Union{Nothing,Layout}=nothing,
                backend::Union{Symbol,AbstractString}=:statevector, kwargs...)
    options.measurement_mitigate &&
        throw(ArgumentError("raw samples cannot contain readout-mitigated weights; use measure(ops, shots; options=...)"))
    return _sample_circuit(ops, shots; options, N, layout, backend, kwargs...).samples
end

sample(ops::_OpList, shots::Int; kwargs...) = sample(_as_ops(ops), shots; kwargs...)

function sample(v::AbstractVector{Any}, shots::Int; kwargs...)
    if !isempty(v) && all(x -> x isa Number, v)
        isempty(kwargs) || throw(ArgumentError("unexpected keyword arguments for statevector sampling"))
        return sample(Number[x for x in v], shots)
    end
    return sample(_as_ops(v), shots; kwargs...)
end

function sample(qasm_or_path::AbstractString, shots::Int=1;
                options::Options=Options(), layout::Union{Nothing,Layout}=nothing,
                backend::Union{Symbol,AbstractString}=:statevector,
                is_file::Union{Nothing,Bool}=nothing, kwargs...)
    ops = from_qasm(_qasm_to_source(qasm_or_path; is_file=is_file))
    return sample(ops, shots; options=options, layout=layout, backend=backend, kwargs...)
end

# Accumulate a tensor product of `k` 2×2 local shadow estimators into a dense 2^k × 2^k matrix.
function _accumulate_shadow_snapshot!(acc::Matrix{ComplexF64},
                                      local_estimators::Matrix{Matrix{ComplexF64}},
                                      measurement_basis::Vector{Int},
                                      bits::Vector{Int},
                                      keep::Vector{Int})
    k = length(keep)
    if k == 0
        acc[1, 1] += 1.0
        return acc
    elseif k == 1
        q = keep[1]
        M = local_estimators[measurement_basis[q], bits[q] + 1]
        @inbounds for j in 1:2, i in 1:2
            acc[i, j] += M[i, j]
        end
        return acc
    elseif k == 2
        q1, q2 = keep[1], keep[2]
        M1 = local_estimators[measurement_basis[q1], bits[q1] + 1]
        M2 = local_estimators[measurement_basis[q2], bits[q2] + 1]
        @inbounds for j1 in 1:2, j2 in 1:2, i1 in 1:2, i2 in 1:2
            acc[(i1 - 1) * 2 + i2, (j1 - 1) * 2 + j2] += M1[i1, j1] * M2[i2, j2]
        end
        return acc
    end
    snap = local_estimators[measurement_basis[keep[1]], bits[keep[1]] + 1]
    for idx in 2:k
        q = keep[idx]
        snap = kron(snap, local_estimators[measurement_basis[q], bits[q] + 1])
    end
    acc .+= snap
    return acc
end

"""
    shadow(ops, number_of_experiment::Int; options=Options(), N=get_N(ops),
           layout=nothing, qubits=nothing, backend=:statevector, kwargs...)

Estimate a reduced density matrix using uniformly random local X, Y, Z
measurements. `qubits` selects the retained qubits (ascending qubit order);
omitting `qubits` estimates the full register. Supports `:statevector`,
`:tensor` (`:mps`), `:camps`, and optional `:phasepoly`.
"""
function shadow(ops::Vector{<:QuantumOps}, number_of_experiment::Int;
                options::Options=Options(), N::Int=get_N(ops),
                layout::Union{Nothing,Layout}=nothing, qubits=nothing,
                backend::Union{Symbol,AbstractString}=:statevector, kwargs...)
    number_of_experiment > 0 || throw(ArgumentError("shots must be positive"))
    N > 0 || throw(ArgumentError("N must be positive; supply N explicitly for an empty operation list"))
    N >= get_N(ops) || throw(ArgumentError("N must include every operated qubit"))
    ops = isnothing(layout) ? ops : route(ops, layout)
    N = max(N, get_N(ops))
    backend_name = _resolve_backend(backend)
    backend_name in ("statevector", "tensor", "camps", "phasepoly") ||
        throw(ArgumentError("shadow supports :statevector, :tensor (:mps), :camps, or :phasepoly backends"))
    _unsupported_keyword_check(kwargs, _backend_keywords(backend_name))
    if backend_name == "phasepoly"
        _require_phasepoly()
        options.noise === false ||
            throw(ArgumentError("backend :phasepoly supports only noiseless circuits"))
    end
    keep = isnothing(qubits) ? collect(1:N) : qubits isa Integer ? [qubits] : collect(qubits)
    all(q -> q isa Integer && 1 <= q <= N, keep) && allunique(keep) ||
        throw(ArgumentError("qubits must contain distinct integer indices between 1 and $N"))
    keep = sort!(Int.(keep))
    options.readout_noise === false && !options.measurement_mitigate ||
        throw(ArgumentError("shadow requires ideal readout; readout_noise and measurement_mitigate are not supported"))

    local_estimators = Matrix{ComplexF64}[
        Matrix{ComplexF64}((gate.I + 3 * (1 - 2 * b) * P) / 2)
        for P in (gate.X, gate.Y, gate.Z), b in 0:1
    ]
    rho_acc = zeros(ComplexF64, 1 << length(keep), 1 << length(keep))
    measurement_basis = Vector{Int}(undef, N)
    sim_kw, sv_kw = backend_name == "phasepoly" ? _split_phasepoly_kwargs(kwargs) : (NamedTuple(), NamedTuple())

    # Pre-build the local basis rotation ops once outside the shot loop.
    basis_ops = [(Op("Xbasis", gate.H, q), Op("Ybasis", gate.HSP, q), Op("Zbasis", gate.I, q)) for q in 1:N]

    # When preparation is purely deterministic (no noise, no channels, no mid-circuit
    # measurements, no twirl, no opaque callbacks), prepare the base state once and
    # copy it before rotating each shot — exact same RNG stream and statistics.
    has_mid = any(_has_explicit_measurement, ops)
    stochastic = options.noise != false || has_mid || any(op -> op isa OpQC || op isa OpF, ops)
    can_reuse_prep = backend_name != "phasepoly" && !stochastic && !options.twirl && !any(_has_state_callback, ops)
    base_state = if can_reuse_prep
        st = apply(_initial_backend_state(backend_name, N), ops; kwargs...)
        backend_name == "statevector" && N <= 14 ? Vector{ComplexF64}(st) : st
    else
        nothing
    end
    rot_buf = (can_reuse_prep && backend_name == "statevector" && base_state isa Vector) ? similar(base_state) : nothing

    for _ in 1:number_of_experiment
        if backend_name == "phasepoly"
            shot_ops = QuantumOps[_execution_ops(ops, options)...]
            for qubit in 1:N
                basis = rand(1:3)
                measurement_basis[qubit] = basis
                basis == 1 && push!(shot_ops, Op("H", qubit))
                basis == 2 && push!(shot_ops, Op("HSP", qubit))
            end
            pp_state = phasepoly(shot_ops; nqubits=N, sim_kw...)
            bits = only(sample_bit(pp_state, 1; sv_kw...))
        elseif rot_buf !== nothing
            copyto!(rot_buf, base_state)
            for qubit in 1:N
                basis = rand(1:3)
                measurement_basis[qubit] = basis
                basis == 1 && _apply_local_gate!(rot_buf, gate.H, qubit, -1, -2)
                basis == 2 && _apply_local_gate!(rot_buf, gate.HSP, qubit, -1, -2)
            end
            bits = only(sample_bit(rot_buf, 1))
        else
            state = if can_reuse_prep
                copy(base_state)
            else
                apply(_initial_backend_state(backend_name, N), _execution_ops(ops, options);
                      noise=options.noise, kwargs...)
            end
            for qubit in 1:N
                basis = rand(1:3)
                measurement_basis[qubit] = basis
                state = apply(state, basis_ops[qubit][basis]; kwargs...)
            end
            bits = only(sample_bit(state, 1))
        end

        _accumulate_shadow_snapshot!(rho_acc, local_estimators, measurement_basis, bits, keep)
    end
    return sa.sparse(rho_acc ./ number_of_experiment)
end

shadow(ops::Union{_OpList,AbstractVector{Any}}, number_of_experiment::Int; kwargs...) =
    shadow(_as_ops(ops), number_of_experiment; kwargs...)
