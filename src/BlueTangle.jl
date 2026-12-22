module BlueTangle

import SparseArrays as sa
import LinearAlgebra as la
import ITensors as its
import ITensorMPS as it
import StatsBase as sb
import Serialization
import PRIMA as pr
using ForwardDiff, Optimisers, OptimKit

import Base: *

# =============================================================================
# Optional extension stubs
# =============================================================================

"""Simulate supported circuits with the optional PhasePoly backend. Load `PhasePoly` first."""
function phasepoly end

"""Save a graphical figure with `savefigure(fig, path)`, or the current figure with `savefigure(path)`. Requires `PyPlot`."""
function savefigure end

# =============================================================================
# Package source tree (ordered by dependency)
# =============================================================================

# Utilities & Linear Algebra
include("utils/bits.jl")
include("utils/linalg.jl")
include("utils/decompose.jl")

# Core domain types, gates, noise, operations, circuits, layout, and options
include("core/gates.jl")
include("core/noise.jl")
include("core/operations.jl")
include("core/circuit.jl")
include("core/layout.jl")
include("core/options.jl")

# Simulation backends
include("backends/statevector.jl")
include("backends/density_matrix.jl")
include("backends/tensor.jl")
include("backends/dispatch.jl")
include("backends/tableau.jl")
include("backends/camps.jl")

# Physics & Variational algorithms
include("physics/hamiltonian.jl")
include("physics/vqa.jl")

# Quantum Error Correction
include("qec/stabilizer.jl")
include("qec/codes.jl")
include("qec/round.jl")
include("qec/faults.jl")
include("qec/distance.jl")
include("qec/shor.jl")
include("qec/flag.jl")
include("qec/steane_gadgets.jl")
include("qec/distillation.jl")
include("qec/factory.jl")

# I/O & Visualization
include("io/qasm.jl")
include("io/plotting.jl")

# =============================================================================
# Public API Exports
# =============================================================================

# Core operation & configuration types
export QuantumOps, Op, ifOp, OpF, OpQC
export QuantumChannel, NoiseModel, Layout, Options, Measurement

# Gates & random circuits
export gate, gates, U1, U2, U3
export _P, _RX, _RY, _RZ, _U1, _U2, _U3, _CP, _GIVENS, _FSIM, _SWAPA, _RXX, _RYY, _RZZ, _RXY
export random_ops, random_ops_len, random_clifford

# Noise channels, twirling, and noise amplification / extrapolation
export noise_model1, noise_model2, Noise1, Noise2, custom_noise, is_valid_quantum_channel
export apply_noise, apply_twirl, cnot_amplifier!, op_amplifier!
export linear_fit, quadratic_fit, error_mitigate_data

# State preparation & conversions
export N_MPS, zero_state, one_state, plus_state, minus_state, product_state
export neel_state01, neel_state10, neel_state_s, Z3, Z3_s
export random_product_state, random_state
export to_state, to_rho, to_MPS

# Execution, sampling, measurements, and observables
export apply, route, sample, sample_bit, sample_state, sample_exact, measure, prob
export born_measure_Z, _born_measure, get_probs_from_sample
export expect, correlation, mag_moments, shadow, entanglement_entropy
export inner, amplitude, fidelity, maxlinkdim

# Circuit inspection, Hilbert-space embedding, and transformations
export get_N, get_stats, get_layers, get_optimized_layers, optimize_simple, relabel_swap
export hilbert, expand_multi_op, get_operator, string_to_matrix

# CAMPS & optional PhasePoly backends
export CliffordTableau, CAMPSState, camps, clifford_ops, phasepoly

# Linear algebra, decompositions, and bit utilities
export ⊗, isunitary, same_up_to_global_phase, partial_trace, stinespring_dilation
export reduced_row_echelon, rank_of_rref
export pauli_decomposition, pauli_reconstruction, pauli_decomposition_names, pauli_decomposition_tensor
export zyz_decomposition, kronecker_decomposition
export fock_basis, fock_basis_create, int2bin, bin2int, hamming_distance, sparsevector
export fields, ro3, ro10, @docVSC

# Hamiltonians, Trotter evolution, and variational algorithms
export hamiltonian, hamiltonian_exp, evolve
export EfficientSU2, generate_ansatz_circuit, variational_apply, train

# Quantum Error Correction
export StabilizerCode, QECState, QECProtocolFailure
export stabilizers_to_generator, get_standard_form, get_XZ_logicals, get_XZ_logicals!
export encoding_circuit_from_generator, physical_ops, qec_state_prep, reduce_and_relabel_qubits
export steane_code, steane_decoder, shor_code, reed_muller_code, code_distance
export qec_round, pauli_syndrome, propagate_pauli, logical_pauli
export shor_syndrome_circuit, shor_qec_round
export steane_flag_circuit, steane_flag_round
export steane_prepare, steane_readout, steane_measure, steane_t, steane_teleport
export raw_magic_state, distill15, distillation15_supports, distillation15_statistics
export steane_raw_magic, steane_distill15

# I/O, plotting, and convenience package aliases
export to_qasm, from_qasm, plotq, plotqt, savefigure, save_data, load_data
export it, its, sa, la, sb, pr

end
