# OpenQASM Import and Export

`from_qasm` parses an OpenQASM 2 program into a `Vector{QuantumOps}` that runs on any BlueTangle backend; `to_qasm` exports operations back to an OpenQASM 2 string or file.

---

## Step 1 — Import a string and round-trip a file

OpenQASM uses **0-based** qubit indices; BlueTangle automatically converts to **1-based** indices (with qubit 1 as the most significant bit).

```@example qasm
using BlueTangle

source = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[2];
h q[0];
cx q[0], q[1];
"""
ops = from_qasm(source; is_file=false)
state = apply(ops)
@assert correlation(state, "X,X", [1, 2]) ≈ 1 && correlation(state, "Z,Z", [1, 2]) ≈ 1

# Export to a file and re-import
restored = mktempdir() do dir
    path = joinpath(dir, "bell.qasm")
    to_qasm(ops, path)
    from_qasm(path; is_file=true)
end
@assert apply(restored) ≈ state
println(to_qasm(restored))
```

> Without `is_file`, an existing file path is read from disk and program text is parsed directly; pass `is_file=true` or `is_file=false` to force one behavior.

---

## Step 2 — Multiple registers and whole-register broadcasts

Multiple `qreg` declarations concatenate in order, preserving idle wires. Whole-register operations expand elementwise across matching registers:

```@example qasm_registers
using BlueTangle

ops = from_qasm("""
OPENQASM 2.0;
qreg data[2];
qreg anc[2];
h data;
cx data, anc;
""")
state = apply(ops)
@assert get_N(ops) == 4
@assert correlation(state, "Z,Z", [1, 3]) ≈ 1 && correlation(state, "Z,Z", [2, 4]) ≈ 1
(data_qubits=1:2, anc_qubits=3:4)
```

---

## Step 3 — Measurements, resets, and direct `measure(source, shots)`

Imported `measure` instructions become explicit mid-circuit `MZ` operations recorded in operation order; `measure` and `sample` also accept OpenQASM strings or file paths directly:

```@example qasm_measurements
using BlueTangle

source = """
OPENQASM 2.0;
qreg q[2];
creg c[2];
x q[1];
measure q -> c;
reset q;
"""
final_state, bits = apply(zero_state(2), from_qasm(source); track_measurements=true)
@assert bits == [0, 1] && final_state ≈ zero_state(2)

m = measure(source, 3) # accepts OpenQASM text or file paths directly
@assert m.mid_measurements == fill([0, 1], 3) && m.bitstr == [0]
m.mid_measurements
```

---

## Step 4 — Safe numeric expressions and diagnostics

Gate parameters support real arithmetic, `pi`/`π`, implicit multiplication, and math functions (`sin`, `cos`, `sqrt`, `exp`, `ln`) without evaluating arbitrary Julia code. Parse errors report the exact source, line, and statement:

```@example qasm_parameters
using BlueTangle

ops = from_qasm("qreg q[1]; ry(sin(pi/4) + 2^-2) q[0];")
@assert only(ops).mat ≈ _RY(sin(pi / 4) + 0.25)

try
    from_qasm("OPENQASM 2.0;\nqreg q[2];\nx q[2];")
catch err
    println(sprint(showerror, err))
end
```

---

## Supported subset

Supports `OPENQASM 2.0`, `include "qelib1.inc"`, `qreg`/`creg`, `barrier`, `reset`, and `measure` with these gates:

| Family | Names |
|:--|:--|
| One qubit | `id`, `x`, `y`, `z`, `h`, `s`, `sdg`, `t`, `tdg`, `sx`, `sxdg` |
| Parameterized 1q | `rx`, `ry`, `rz`, `p`, `u1`, `u2`, `u3`, `U` |
| Controlled | `cx`/`cnot`, `cy`, `cz`, `ch`, `crx`, `cry`, `crz`, `cp`/`cu1`, `cu2`, `cu3` |
| Two qubits | `swap`, `iswap`, `fswap`, `syc`, `ecr`, `rxx`, `ryy`, `rzz`, `rxy`, `givens`, `fsim`, `swapa` |
| Three qubits | `ccx`, `ccy`, `ccz`, `cswap` |

**Interoperability limits:** Custom `gate` definitions, classical `if` statements (use `ifOp` in Julia instead), register slices, and OpenQASM 3 are unsupported. Nonstandard gates are exported as `opaque`; note BlueTangle's full-angle convention `RXX(θ) = exp(-i θ X⊗X)` (and similarly `RYY`) when exchanging circuits with other tools.

## Reference

```@docs
from_qasm
to_qasm
```
