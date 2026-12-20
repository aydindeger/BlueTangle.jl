# Execution options, measurement summaries, and data serialization.

"""
    Options(; circuit_name="circuit", measurement_basis="Z", noise=false,
              twirl=false, readout_noise=false, measurement_mitigate=false)

Configure circuit execution and final measurement. `noise` accepts a `NoiseModel`;
`readout_noise` accepts a single-qubit channel applied before final readout.
`measurement_mitigate` inverts that channel's classical readout response, retaining
signed estimates at finite shot counts. It requires an invertible response whose
output populations do not depend on input coherences; other channels are rejected.
These weights sum to one but may be negative; observable estimates can exceed
their physical range due to sampling error.

`twirl=true` enables Pauli twirling of supported two-qubit gates. Routing swap
noise is configured separately through `Layout(...; noisy_swap=true)`.
"""
mutable struct Options
    circuit_name::String
    measurement_basis::String
    noise::Union{NoiseModel, Bool}
    twirl::Bool
    readout_noise::AbstractQuantumChannel
    measurement_mitigate::Bool

    Options(;
        circuit_name::String="circuit",
        measurement_basis::String="Z",
        noise=false,
        twirl::Bool=false,
        readout_noise=false,
        measurement_mitigate::Bool=false,
    ) = new(circuit_name, uppercase(measurement_basis), noise, twirl, readout_noise, measurement_mitigate)
end

"""
    Measurement

Device-like measurement outcomes returned by `measure` or constructed from
existing integer draws with `Measurement(draws, N)`.

- `bitstr`: Integer labels of computational-basis outcomes.
- `sample`: Probabilities, sampled frequencies, or signed weights after readout mitigation.
- `expect`: One eigenvalue expectation per qubit.
- `mag_moments`: Moments of the total measured magnetization, for orders 1 through 12.
- `measurement_basis`: Readout basis; `"0"` denotes direct state or sample summaries.
- `number_of_experiment`: Shot count, or `-1` for exact probabilities.
- `circuit_name`: Label supplied by the caller.
- `number_of_qubits`: Register size.
- `mid_measurements`: Per-shot vectors of explicit mid-circuit measurement bits
  (`MX`, `MY`, `MZ`, `MR`, `ifOp`) recorded in operation order; empty when the
  circuit contains no explicit mid-circuit measurements or when summarizing a
  state/draw vector directly.
"""
struct Measurement
    bitstr::Union{Vector{Int}, Vector{BigInt}, UnitRange{Int}}
    sample::Vector{Float64}
    expect::Vector{Float64}
    mag_moments::Vector{Float64}
    measurement_basis::String
    number_of_experiment::Int
    circuit_name::String
    number_of_qubits::Int
    mid_measurements::Vector{Vector{Int}}
end

function Measurement(bitstr::Union{AbstractVector,UnitRange},
                     sample::AbstractVector,
                     expect::AbstractVector,
                     mag_moments::AbstractVector,
                     measurement_basis::String,
                     number_of_experiment::Int,
                     circuit_name::String,
                     number_of_qubits::Int,
                     mid_measurements::Vector{Vector{Int}}=Vector{Int}[])
    b = bitstr isa Union{Vector{Int},Vector{BigInt},UnitRange{Int}} ? bitstr :
        (eltype(bitstr) <: BigInt ? Vector{BigInt}(bitstr) : Vector{Int}(bitstr))
    return Measurement(b, Vector{Float64}(sample), Vector{Float64}(expect), Vector{Float64}(mag_moments),
                       measurement_basis, number_of_experiment, circuit_name,
                       number_of_qubits, mid_measurements)
end

"""
    Data

Container for serialized quantum experiment records (`ops`, `options`, `measurement`, `other`).
"""
struct Data
    ops::Vector{<:QuantumOps}
    options::Options
    measurement::Measurement
    other::Vector
end

"""
    save_data(ops, measurement::Measurement, other::Vector=[]; options=Options(), path=...)
    load_data(name::AbstractString) -> Data

Serialize and deserialize `Data` objects using Julia's `Serialization` stdlib.
Pass the same operations and options used for measurement.
"""
function save_data(ops::Vector{<:QuantumOps}, measurement::Measurement, other::Vector=[];
                   options::Options=Options(),
                   path::AbstractString="$(options.circuit_name)$(rand(1:1000)).ser")
    Serialization.serialize(path, Data(ops, options, measurement, other))
    return path
end

save_data(ops::Union{_OpList, AbstractVector{Any}}, measurement::Measurement, other::Vector=[]; kwargs...) =
    save_data(_as_ops(ops), measurement, other; kwargs...)

load_data(name::AbstractString) =
    Serialization.deserialize(isfile(name) ? name : "$(name).ser")
