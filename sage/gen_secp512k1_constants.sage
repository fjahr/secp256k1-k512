""" Prints the constants that the C code uses for secp512k1.

Compare the output with the values in the source files that are named in it.
"""

load("secp512k1_params.sage")

def words(v, n=16, per_line=4, indent="    "):
    """v as n 32-bit words in C syntax, most significant word first."""
    w = ["0x%08xul" % ((int(v) >> (32 * i)) & 0xffffffff) for i in reversed(range(n))]
    return "\n".join(indent + ", ".join(w[i:i + per_line]) + ("," if i + per_line < n else "") for i in range(0, n, per_line))

FOLD = 2^512 - P
E = (P + 1) // 4
ones = len(E.binary()) - len(E.binary().lstrip('1'))

print("Field prime, used in src/field_10x52_impl.h and src/field_10x52_int128_impl.h:")
print("  2^512 - p                = 0x%X" % FOLD)
print("  2^512 - p - 1            = 0x%X" % (FOLD - 1))
print("  (2^512 - p) << 8         = 0x%X" % (FOLD << 8))
print("  lowest 52 bits of p      = 0x%X" % (P % 2^52))
print("  p^-1 mod 2^62            = 0x%X" % inverse_mod(P, 2^62))
print("  2^512 / 2^(8*62)         = %d" % (2^512 // 2^496))
print()
print("Square root exponent, used in src/field_k512_impl.h:")
print("  (p+1)/4 mod 4 = %d, %d leading ones, then %s" % (E % 4, ones, E.binary()[ones:]))
print()
print("Field constants, used in src/field_k512.h:")
print("  lowest 32 bits of p      = 0x%x" % (P % 2^32))
print("  beta =")
print(words(BETA))
