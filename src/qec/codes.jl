# Built-in stabilizer code families: Steane [[7,1,3]], Shor [[9,1,3]], and
# punctured Reed-Muller [[15,1,3]].

# The row order is part of the Steane decoder convention: three X checks, then
# three Z checks, independently for each contiguous seven-qubit block.
const _STEANE_CHECKS = [
    "X,X,X,X,I,I,I", "X,X,I,I,X,X,I", "X,I,X,I,X,I,X",
    "Z,Z,Z,Z,I,I,I", "Z,Z,I,I,Z,Z,I", "Z,I,Z,I,Z,I,Z",
]

const _STEANE_H_CHECKS = [
    1 1 1 1 0 0 0;
    1 1 0 0 1 1 0;
    1 0 1 0 1 0 1
]

# O(1) lookup from 3-bit syndrome index `4*s1 + 2*s2 + s3 + 1` to Steane qubit (0 = no error).
# Columns of _STEANE_H_CHECKS:
#   q=1: (1,1,1)=7, q=2: (1,1,0)=6, q=3: (1,0,1)=5, q=4: (1,0,0)=4,
#   q=5: (0,1,1)=3, q=6: (0,1,0)=2, q=7: (0,0,1)=1.
const _STEANE_SYNDROME_TO_QUBIT = (0, 7, 6, 5, 4, 3, 2, 1)

@inline _steane_syndrome_qubit(s1, s2, s3) =
    @inbounds _STEANE_SYNDROME_TO_QUBIT[(Int(s1) << 2) | (Int(s2) << 1) | Int(s3) + 1]

function _steane_checks(blocks::Int)
    return String[join(vcat(fill("I", 7 * (b - 1)), split(row, ","),
                            fill("I", 7 * (blocks - b))), ",")
                  for b in 1:blocks for row in _STEANE_CHECKS]
end

"""
    steane_code(blocks::Int=1)

Construct `blocks` independent [[7,1,3]] Steane code blocks. Logical qubit `b`
occupies physical wires `7(b-1)+1:7b`; their product forms a [[7blocks, blocks, 3]] code.
Supports transversal logical I, X, Y, Z, H, S, SD, CX/CNOT, CZ, and SWAP.
"""
function steane_code(blocks::Int=1)
    blocks > 0 || throw(ArgumentError("the number of Steane blocks must be positive"))
    logicals = Dict{Any,Any}()
    for b in 1:blocks
        wires = (7 * (b - 1) + 1):(7 * b)
        for name in ("I", "X", "Z", "H", "S", "SD")
            physical = name == "S" ? "SD" : name == "SD" ? "S" : name
            logicals[name, b] = name == "I" ? Op[] : Op[Op(physical, q) for q in wires]
        end
        # Seven physical Ys implement -Y; preserve the exact logical phase via SD, X, S.
        logicals["Y", b] = vcat(logicals["SD", b], logicals["X", b], logicals["S", b])
    end
    for b in 1:blocks, c in 1:blocks
        b == c && continue
        for name in ("CX", "CNOT", "CZ", "SWAP")
            logicals[name, b, c] = Op[Op(name, 7 * (b - 1) + q, 7 * (c - 1) + q) for q in 1:7]
        end
    end
    return StabilizerCode(_steane_checks(blocks), logicals; d=3)
end

"""
    steane_decoder(code::StabilizerCode)

Return a syndrome-to-Pauli callback for the check order used by `steane_code`.
Corrects up to one arbitrary Pauli error independently in each seven-qubit block.
"""
function steane_decoder(code::StabilizerCode)
    blocks = code.k
    (code.n == 7 * blocks && code.m == 6 * blocks && blocks > 0) ||
        throw(ArgumentError("steane_decoder requires independent seven-qubit Steane blocks"))
    expected = stabilizers_to_generator(_steane_checks(blocks))
    code.generator == expected ||
        throw(ArgumentError("the checks must have the order and wire layout of steane_code"))

    function decode_syndrome(bits::AbstractVector)
        length(bits) == code.m || throw(DimensionMismatch("expected $(code.m) syndrome bits"))
        all(b -> b == 0 || b == 1, bits) || throw(ArgumentError("syndrome bits must be zero or one"))
        recovery = Op[]
        @inbounds for block in 1:blocks
            off = 6 * (block - 1)
            zsite = _steane_syndrome_qubit(bits[off + 1], bits[off + 2], bits[off + 3])
            xsite = _steane_syndrome_qubit(bits[off + 4], bits[off + 5], bits[off + 6])
            w_off = 7 * (block - 1)
            if xsite != 0 && xsite == zsite
                push!(recovery, Op("Y", w_off + xsite; noisy=false))
            else
                if xsite != 0 && (zsite == 0 || xsite < zsite)
                    push!(recovery, Op("X", w_off + xsite; noisy=false))
                    zsite != 0 && push!(recovery, Op("Z", w_off + zsite; noisy=false))
                else
                    zsite != 0 && push!(recovery, Op("Z", w_off + zsite; noisy=false))
                    xsite != 0 && push!(recovery, Op("X", w_off + xsite; noisy=false))
                end
            end
        end
        return recovery
    end
    return decode_syndrome
end

"""
    shor_code()

Construct Shor's [[9,1,3]] stabilizer code: three repetition blocks detect bit
flips, and two X checks compare the phases of adjacent triples.
"""
function shor_code()
    return StabilizerCode([
        "Z,Z,I,I,I,I,I,I,I", "I,Z,Z,I,I,I,I,I,I",
        "I,I,I,Z,Z,I,I,I,I", "I,I,I,I,Z,Z,I,I,I",
        "I,I,I,I,I,I,Z,Z,I", "I,I,I,I,I,I,I,Z,Z",
        "X,X,X,X,X,X,I,I,I", "I,I,I,X,X,X,X,X,X",
    ]; d=3)
end

"""
    reed_muller_code()

Construct the [[15,1,3]] punctured quantum Reed–Muller CSS code used by the
15-to-1 magic-state protocol. Physical `T⊗15` implements logical T†, so
`code.ops("T", 1)` uses physical TD and `code.ops("TD", 1)` uses physical T.
"""
function reed_muller_code()
    coordinates = [Int((column >> (4 - row)) & 1) for row in 1:4, column in 1:15]
    G = vcat(ones(Int, 1, 15), coordinates)
    standard, rank, _, permutation = reduced_row_echelon(G)
    kernel = permutation * vcat(standard[:, (rank + 1):end], Matrix{Int}(la.I, 15 - rank, 15 - rank))
    zchecks = permutedims(mod.(kernel, 2))
    rows = String[join([bit == 1 ? "X" : "I" for bit in row], ",") for row in eachrow(coordinates)]
    append!(rows, String[join([bit == 1 ? "Z" : "I" for bit in row], ",") for row in eachrow(zchecks)])
    logicals = Dict{Any,Any}(
        ("T", 1) => Op[Op("TD", q) for q in 1:15],
        ("TD", 1) => Op[Op("T", q) for q in 1:15],
    )
    return StabilizerCode(rows, logicals; d=3)
end
