# Functions

API reference organized by module. Specialized guides provide full walkthroughs alongside their dedicated API blocks:
- **CAMPS** (`CAMPSState`, `CliffordTableau`, `camps`, `clifford_ops`): [Backends → CAMPS API reference](backends.md#CAMPS-API-reference)
- **Quantum Machine Learning** (`variational_apply`, `train`, `EfficientSU2`, `generate_ansatz_circuit`): [QML → API reference](qml.md#API-reference)
- **Quantum Error Correction**: [QEC](qec.md#Reference), [Noisy gadgets](fault_tolerance.md), [Codes & factories](magic_factory.md)
- **OpenQASM** (`from_qasm`, `to_qasm`): [OpenQASM → Reference](qasm.md#Reference)

## Core types

```@docs
QuantumOps
Op
ifOp
OpQC
OpF
QuantumChannel
NoiseModel
Options
Layout
Measurement
```

## State preparation & conversions

```@docs
zero_state
one_state
plus_state
minus_state
product_state
neel_state01
neel_state10
random_product_state
random_state
to_state
to_rho
to_MPS
```

## Gates, operators & circuit analysis

```@docs
gate
hilbert
expand_multi_op
string_to_matrix
get_N
get_stats
get_layers
random_ops
random_clifford
route
```

## Execution, sampling & measurements

```@docs
apply
sample
measure
born_measure_Z
get_probs_from_sample
expect
correlation
```

## Noise & error mitigation

```@docs
is_valid_quantum_channel
Noise1
Noise2
custom_noise
apply_noise
apply_twirl
cnot_amplifier!
op_amplifier!
linear_fit
quadratic_fit
error_mitigate_data
```

## Entanglement, shadows & utilities

```@docs
partial_trace
entanglement_entropy
shadow
mag_moments
fock_basis_create
```

## Hamiltonian evolution

```@docs
hamiltonian
hamiltonian_exp
evolve
```

## Plotting & optional backends

```@docs
plotq
plotqt
savefigure
phasepoly
```

## Index

```@index
```
