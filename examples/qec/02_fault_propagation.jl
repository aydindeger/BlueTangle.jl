# Step 2: Pauli Fault Propagation & Bare-Ancilla Hook Errors
#
# Uses fast binary Pauli propagation (no statevector needed) to show:
#   1. All 147 single-gate Pauli faults in transversal H₁, S₂, CX₁₂ remain
#      weight ≤ 1 per block and cause zero logical errors after recovery.
#   2. A single X fault on a bare syndrome ancilla hooks onto two data wires
#      (X₃X₄) and turns into an undetected logical X error after recovery.
#
# Run from the repository root:
#   julia --project=. examples/qec/02_fault_propagation.jl

using BlueTangle

code = steane_code(2)
decoder = steane_decoder(code)
logical_circuit = [Op("H", 1), Op("S", 2), Op("CX", 1, 2)]
physical_circuit = code.ops(logical_circuit)
paulis = ("I", "X", "Y", "Z")

# Step 1: Audit every single-gate Pauli fault in the transversal Clifford circuit.
# (3 nonidentity Paulis after each 1q gate; 15 after each 2q gate -> 147 total.)
fault_results = NamedTuple[]
for (loc, gate_op) in enumerate(physical_circuit)
    targets = gate_op.q == 1 ? [gate_op.qubit] : [gate_op.qubit, gate_op.target_qubit]
    remaining = physical_circuit[(loc + 1):end]
    for names in Iterators.product(ntuple(_ -> paulis, length(targets))...)
        all(==("I"), names) && continue
        fault = [Op(name, q; noisy=false) for (name, q) in zip(names, targets) if name != "I"]
        propagated = propagate_pauli(fault, remaining; nqubits=code.n)

        # Verify fault containment: at most one physical error per 7-qubit block.
        block_weights = [count(op -> 7(b - 1) < op.qubit <= 7b, propagated) for b in 1:code.k]
        @assert all(<=(1), block_weights)

        # Zero syndrome alone is not enough—verify the residual logical Pauli is trivial.
        syndrome = pauli_syndrome(code, propagated)
        residual = vcat(propagated, decoder(syndrome))
        logical = logical_pauli(code, residual)
        success = all(iszero, logical.x) && all(iszero, logical.z)
        push!(fault_results, (; loc, gate=gate_op.name, fault=Tuple(names), block_weights, logical, success))
    end
end

failures = filter(r -> !r.success, fault_results)
@assert length(fault_results) == 147 && isempty(failures)
println("Step 1 — Transversal single-fault audit:")
println("  Faults checked:   ", length(fault_results))
println("  Logical failures: ", length(failures))

# Step 2: Contrast with a bare-ancilla syndrome circuit (`ops_syndrome`).
# The first check is XXXXIII measured via one ancilla controlling 4 CNOTs.
# One X on that ancilla after the 2nd CNOT spreads to data wires 3 and 4;
# the decoder applies X₇, leaving X₃X₄X₇ = logical X with zero syndrome.
single = steane_code()
unitary_extraction = single.ops_syndrome[1:(end - single.m)]
ancilla = single.n + 1
loc = findfirst(op -> op.name == "CX" && op.qubit == ancilla && op.target_qubit == 2, unitary_extraction)
@assert loc !== nothing

hook = propagate_pauli(Op("X", ancilla), unitary_extraction[(loc + 1):end]; nqubits=single.n + single.m)
data_hook = filter(op -> op.qubit <= single.n, hook)
hook_syndrome = pauli_syndrome(single, data_hook)
hook_logical = logical_pauli(single, vcat(data_hook, steane_decoder(single)(hook_syndrome)))

@assert [(op.name, op.qubit) for op in data_hook] == [("X", 3), ("X", 4)]
@assert hook_logical == (x=[1], z=[0])
println("\nStep 2 — Bare-ancilla hook error:")
println("  Data error produced:    ", [(op.name, op.qubit) for op in data_hook])
println("  Syndrome:               ", hook_syndrome)
println("  Residual logical Pauli: ", hook_logical, "  (undetected logical X!)")
