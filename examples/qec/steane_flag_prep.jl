# Shared physical preparation and noise parameters for examples 10 and 11.
using BlueTangle

gate_error = 0.002     # depolarizing probability per gate operand
readout_error = 0.002  # flip probability per recorded bit, including ancillas

# 1. Encode |+_L⟩. The four H gates superpose 16 inputs. Wires 4, 6, 7
# store the parities that make each of the three Steane Z checks even.
code = steane_code()
s, f = 8, 9            # syndrome and flag
encoder = [
    Op("H", 1), Op("H", 2), Op("H", 3), Op("H", 5),
    Op("CX", 1, 4), Op("CX", 2, 4), Op("CX", 3, 4),
    Op("CX", 1, 6), Op("CX", 2, 6), Op("CX", 5, 6),
    Op("CX", 1, 7), Op("CX", 3, 7), Op("CX", 5, 7),
]

# 2. Verify before using the block. X₂X₃X₅ represents X_L and should be +1.
# For example, Z₄ after CX(2,4) spreads to Z₃Z₄ and reverses this sign.
# The subsequent Z checks also catch bit errors from the X_L measurement.
check_x = [
    Op("H", s), Op("CX", s, 2), Op("CX", s, 3), Op("CX", s, 5),
    Op("H", s), Op("MZ", s),
]

# Chao & Reichardt flag circuit, https://arxiv.org/abs/1705.02329
# A Z on s between the two f→s gates propagates back to f. The final H
# converts that phase into a 1, warning us that s may have damaged the data.
z1, z2, z3 = steane_flag_circuit.(4:6)
reset_pair = [Op("RESET", s), Op("RESET", f)]
prep_stages = (encoder, [check_x; Op("RESET", s)], [z1; reset_pair], [z2; reset_pair], z3)
prepare = vcat(prep_stages...)
