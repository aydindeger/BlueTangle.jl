# Quantum Error Correction

A stabilizer code stores logical qubits in the simultaneous `+1` eigenspace of commuting Pauli generators. Physical errors flip generator eigenvalues without collapsing the encoded state; measuring the resulting **syndrome** identifies a recovery operation.

BlueTangle organizes QEC into three progressive guides (plus an 8-step [runnable QEC learning path](https://github.com/aydindeger/BlueTangle.jl/blob/main/examples/qec/README.md) in `examples/qec/01`–`08`):

1. **Overview & encoded algorithms** (this page): stabilizer codes, transversal logical gates, ideal `qec_round`, and multi-backend QEC.
2. **[Noisy fault-tolerant gadgets](fault_tolerance.md):** verified Shor cat extraction, Steane vs. Knill recovery, logical teleportation, and logical `T` consumption.
3. **[Codes, distances, and magic-state factories](magic_factory.md):** Shor/Steane/Reed–Muller distance searches, noisy raw resources, and the encoded 15-to-1 factory.

---

## Step 1 — Run an encoded logical circuit (Steane `[[7,1,3]]`)

`steane_code(blocks)` builds `blocks` independent 7-qubit Steane blocks (`steane_code(2)` = 14 physical qubits, 2 logical qubits). Transversal logical Cliffords (`H, S, SD, X, Y, Z, CX, CZ, SWAP`) act independently across matching wire positions—so a single physical fault cannot spread to multiple wires within one block.

> **Convention:** On Steane's code, logical `S` uses transversal physical `SD` on all 7 wires (and logical `SD` uses physical `S`).

```@example qec_ft
using BlueTangle, LinearAlgebra

code = steane_code(2)
decoder = steane_decoder(code)

# Compile a logical Bell circuit into physical transversal gates
logical_ops = [Op("H", 1), Op("CX", 1, 2)]
physical_gates = code.ops(logical_ops)

expected = apply(zero_state(2), logical_ops)
encoded  = apply(code.encode(), physical_gates)
@assert isapprox(abs2(dot(expected, code.decode(encoded))), 1; atol=1e-12)
(logical_qubits=code.k, physical_qubits=code.n, physical_gates=length(physical_gates))
```

---

## Step 2 — Compose ideal correction rounds (`qec_round`)

`qec_round(code, state; decoder=...)` applies ideal stabilizer projectors directly in the data space (retaining only the `code.n` data wires) so correction rounds can be interleaved between logical gates:

```@example qec_ft
# X₂ before transversal CX₁₂ spreads to X₂X₉ (weight 1 in each block)
damaged = apply(encoded, [Op("X", 2), Op("X", 9)])

round1 = qec_round(code, damaged; decoder=decoder)
round2 = qec_round(code, round1.state; decoder=decoder)

@assert get_N(round2.state) == code.n && all(iszero, round2.syndrome)
@assert isapprox(abs2(dot(expected, code.decode(round2.state))), 1; atol=1e-12)
(first_syndrome=round1.syndrome, second_syndrome=round2.syndrome)
```

- Pass `decoder=steane_decoder(code)` for multi-block Steane registers (decodes X and Z independently per block; the generic default searches for one single-qubit error across the entire register).
- On statevectors, MPS, and CAMPS, `qec_round` samples a syndrome and returns `(state, syndrome)`. On density matrices, it sums all recovered sectors deterministically and returns `syndrome=nothing`.
- `qec_round` is an **ideal reference** (no extraction faults). For physical noisy extraction, use `shor_qec_round` ([Noisy gadgets](fault_tolerance.md)).

### Runnable Steps 1–2 (`examples/qec/`)
```sh
julia --project=. examples/qec/01_logical_bell.jl       # Encoded Bell pair & repeated qec_round
julia --project=. examples/qec/02_fault_propagation.jl  # 147-fault transversal audit vs. bare-ancilla hook error
```

---

## Step 3 — Define any custom `StabilizerCode`

Pass commuting Pauli generator strings (comma-separated per qubit) to `StabilizerCode`. Below is the 5-qubit `[[5,1,3]]` perfect code:

```@example qec
using BlueTangle, LinearAlgebra

stabilizers = [
    "X,Z,Z,X,I",
    "I,X,Z,Z,X",
    "X,I,X,Z,Z",
    "Z,X,I,X,Z",
]
code = StabilizerCode(stabilizers; d=3)

# 1. Encode an arbitrary complex logical state
logical = normalize(ComplexF64[1, 0.2 + 0.7im])
encoded = code.encode(logical)
@assert code.decode(encoded) ≈ logical

# 2. Inject a physical Y₂ error and extract its syndrome (appends m = 4 reset ancillas)
damaged = apply(encoded, Op("Y", 2))
measured, bits, candidate = code.syndrome(damaged)
@assert candidate isa Op

# 3. Apply recovery and verify logical fidelity
corrected = code.correct(measured, bits)
recovered = code.decode(corrected)
@assert isapprox(abs2(dot(logical, recovered)), 1; atol=1e-12)

# Or run the full syndrome+recovery cycle directly without inspecting intermediate bits:
recovered_directly = code.decode(code.correct(damaged))
@assert isapprox(abs2(dot(logical, recovered_directly)), 1; atol=1e-12)

# 4. Apply a logical gate (qubit index is logical, not physical)
@assert code.decode(code.apply(encoded, "X", 1)) ≈ gate.X * logical

(syndrome=bits, correction=(candidate.name, candidate.qubit), qubits_with_ancillas=get_N(measured))
```

```@example qec
plotq(QuantumOps[Op("Y", 2), candidate]; nqubits=5)
nothing # hide
```

---

## Step 4 — Run QEC on density matrices, MPS, and CAMPS

### Mixed-state ensemble recovery (density matrix)
`code.correct(rho)` sums all projected syndrome sectors deterministically, while `code.syndrome(rho)` samples and conditions on one outcome:

```@example qec_density
using BlueTangle, LinearAlgebra

code = StabilizerCode(["X,Z,Z,X,I", "I,X,Z,Z,X", "X,I,X,Z,Z", "Z,X,I,X,Z"]; d=3)
logical_rho = ComplexF64[0.6 0.2 + 0.1im; 0.2 - 0.1im 0.4]
encoded_rho = code.encode(logical_rho)
noisy_rho = 0.55encoded_rho + 0.25apply(encoded_rho, Op("X", 1)) + 0.20apply(encoded_rho, Op("Y", 4))

recovered_rho = code.decode(code.correct(noisy_rho))
@assert recovered_rho ≈ logical_rho

# Sampling one conditional syndrome branch on a density matrix:
conditional_rho, cond_bits, cond_candidate = code.syndrome(noisy_rho)
recovered_branch = code.decode(code.correct(conditional_rho, cond_bits))
@assert recovered_branch ≈ logical_rho && isapprox(real(tr(conditional_rho)), 1; atol=1e-12)

(trace=real(tr(recovered_rho)), error=norm(recovered_rho - logical_rho), sampled_syndrome=cond_bits)
```

### Native MPS (and CAMPS) encoding and recovery
`code.encode`, `code.apply`, `code.correct`, `code.decode`, and `qec_round` work directly on `MPS` and `CAMPSState` inputs (for large multi-block Clifford QEC, `:camps` stays at bond dimension 1—see [Backends → CAMPS](@ref backend-camps)):

```@example qec_mps
using BlueTangle

code = StabilizerCode(["X,Z,Z,X,I", "I,X,Z,Z,X", "X,I,X,Z,Z", "Z,X,I,X,Z"]; d=3)
logical_mps = plus_state(1; backend=:mps)
recovered_mps = code.decode(code.correct(apply(code.encode(logical_mps), Op("Y", 2))))
@assert recovered_mps isa BlueTangle.it.MPS && isapprox(abs2(inner(logical_mps, recovered_mps)), 1; atol=1e-10)
get_N(recovered_mps)
```

---

## Reference

```@docs
StabilizerCode
steane_code
steane_decoder
qec_round
pauli_syndrome
propagate_pauli
logical_pauli
qec_state_prep
```
