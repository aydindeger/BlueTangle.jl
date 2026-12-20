# Step 1: Encoded Bell Pair & Transversal Fault Propagation
#
# Encodes two logical qubits in two [[7,1,3]] Steane blocks (14 data qubits),
# injects an X fault before a transversal CNOT, verifies it spreads to at most
# one wire per block (X₂X₉), and recovers with ideal blockwise `qec_round`.
#
# Run from the repository root:
#   julia --project=. examples/qec/01_logical_bell.jl

using BlueTangle, LinearAlgebra

code = steane_code(2)          # 2 logical blocks × 7 physical wires = 14 wires
decoder = steane_decoder(code) # decodes each 7-qubit block independently
logical_circuit = [Op("H", 1), Op("CX", 1, 2)]
fault = Op("X", 2)             # physical X on wire 2 (inside logical block 1)

# Step 1: Establish the ideal logical Bell state and its encoded counterpart.
logical_input = zero_state(2)
expected = apply(logical_input, logical_circuit)
encoded_input = code.encode(logical_input)
ideal_encoded = apply(encoded_input, code.ops(logical_circuit))
@assert isapprox(abs2(dot(expected, code.decode(ideal_encoded))), 1; atol=1e-12)

# Step 2: Inject X₂ before transversal CX₁₂.
# Under CNOT, control X spreads to both operands: X₂ -> X₂ X₉.
# Total weight is 2, but each 7-qubit block still has weight 1 (correctable).
after_H = apply(encoded_input, code.ops("H", 1))
damaged = apply(apply(after_H, fault), code.ops("CX", 1, 2))
output_fault = propagate_pauli(fault, code.ops("CX", 1, 2); nqubits=code.n)
@assert [(op.name, op.qubit) for op in output_fault] == [("X", 2), ("X", 9)]
println("Propagated physical fault: ", [(op.name, op.qubit) for op in output_fault])

# Step 3: Recover both blocks with an ideal `qec_round` (keeps only the 14 data wires).
first_round = qec_round(code, damaged; decoder=decoder)
bell_fidelity = abs2(dot(expected, code.decode(first_round.state)))
@assert get_N(first_round.state) == 14
@assert isapprox(bell_fidelity, 1; atol=1e-12)
println("First syndrome:            ", first_round.syndrome)
println("Recovered Bell fidelity:   ", bell_fidelity)

# Step 4: Continue with logical S₁ and H₂, inject Z₁₀, and recover again.
# (In Steane's convention, logical S is implemented by transversal physical SD.)
next_gates = [Op("S", 1), Op("H", 2)]
expected_next = apply(expected, next_gates)
continued = apply(first_round.state, code.ops(next_gates))
continued = apply(continued, Op("Z", 10))
second_round = qec_round(code, continued; decoder=decoder)
continued_fidelity = abs2(dot(expected_next, code.decode(second_round.state)))
@assert get_N(second_round.state) == 14
@assert isapprox(continued_fidelity, 1; atol=1e-12)
println("Second syndrome:           ", second_round.syndrome)
println("Continued-circuit fidelity:", continued_fidelity)
println("Data wires retained:       ", get_N(second_round.state))
