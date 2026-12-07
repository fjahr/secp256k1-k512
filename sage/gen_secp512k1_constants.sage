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

def limbs64(v, n):
    """v as n 64-bit limbs, least significant limb first."""
    return ", ".join("0x%016X" % ((int(v) >> (64 * i)) & (2^64 - 1)) for i in range(n))

print()
print("Group order, used in src/scalar_8x64_impl.h (64-bit limbs, least significant first):")
print("  n          = " + limbs64(N, 8))
print("  2^512 - n  = " + limbs64(2^512 - N, 5))
print("  n >> 1     = " + limbs64(N >> 1, 8))

def signed62(v):
    """v as nine signed 62-bit limbs, least significant first.

    A run of limbs with all bits set below the top limb is written as zeros,
    with the carry added to the top limb and 2^62 subtracted from the limb
    below the run. This is the form the moduli have in the C code.
    """
    d = [(int(v) >> (62 * i)) & (2^62 - 1) for i in range(9)]
    i = 7
    while i > 0 and d[i] == 2^62 - 1:
        i -= 1
    if i < 7:
        d[i] -= 2^62
        for j in range(i + 1, 8):
            d[j] = 0
        d[8] += 1
    assert sum(d[i] * 2^(62 * i) for i in range(9)) == v
    return ", ".join(("-0x%X" % -x) if x < 0 else ("0x%X" % x) for x in d)

print()
print("Moduli for the modular inversion (signed 62-bit limbs, least significant first):")
print("  p, in src/field_10x52_impl.h  = " + signed62(P))
print("  n, in src/scalar_8x64_impl.h = " + signed62(N))
print("  n^-1 mod 2^62                = 0x%X" % inverse_mod(N, 2^62))

# Constants of secp256k1_scalar_split_lambda, derived from the trace of Frobenius as in
# find_split_constants_explicit_tof in gen_split_lambda_constants.sage.
t = C.trace_of_frobenius()
c = Integer(sqrt((4*P - t**2)/3))
A1 = Integer((t - c)/2 - 1)
B1 = -c
A2 = Integer((t + c)/2 - 1)
B2 = -Integer(1 - (t - c)/2)
assert Z(A1 + LAMBDA*B1) == 0
assert Z(A2 + LAMBDA*B2) == 0
assert A1*B2 - B1*A2 == N
assert B1 < 0 < B2
G1 = round((2^768)*B2/N)
G2 = round((2^768)*(-B1)/N)

# The proof in src/scalar_k512_impl.h needs these inequalities, here with the exact error terms.
EPS1 = 2^512 * abs(QQ(G1)/2^768 - QQ(B2)/N)
EPS2 = 2^512 * abs(QQ(G2)/2^768 - QQ(-B1)/N)
assert (A1 + A2) % 2 == 1 and (-B1 + B2) % 2 == 1
K1_BOUND = (A1 + A2 + 3)//2
K2_BOUND = (-B1 + B2 + 3)//2
assert A1*EPS1 + A2*EPS2 < 1 and (-B1)*EPS1 + B2*EPS2 < 1
assert A1*(1/2 + EPS1) + A2*(1/2 + EPS2) < (A1 + A2)/2 + 1 < K1_BOUND < 2^256
assert (-B1)*(1/2 + EPS1) + B2*(1/2 + EPS2) < (-B1 + B2)/2 + 1 < K2_BOUND < 2^256

print()
print("Lambda split, used in src/scalar_k512_impl.h:")
print("  lambda =")
print(words(LAMBDA))
print("  a1  = 0x%x" % A1)
print("  -b1 = 0x%x" % -B1)
print("  a2  = 0x%x" % A2)
print("  b2  = 0x%x" % B2)
print("  minus_b1 =")
print(words(-B1))
print("  minus_b2 =")
print(words(Z(-B2)))
print("  g1 =")
print(words(G1))
print("  g2 =")
print(words(G2))
print("  (a1 + a2 + 3)/2  = 0x%x" % K1_BOUND)
print("  (-b1 + b2 + 3)/2 = 0x%x" % K2_BOUND)

print()
print("Generator, used in src/group_k512_impl.h:")
print("  x =")
print(words(G[0]))
print("  y =")
print(words(G[1]))

print()
print("Offset K for ECMULT_CONST_BITS = 260, used in src/ecmult_const_impl.h:")
print(words(Z(2^260 - 2^257 - 1) * (1 + LAMBDA)))

print()
print("Constants of the ECDSA verification, used in src/ecdsa_impl.h:")
assert 2*N > P
print("  n =")
print(words(N))
print("  p - n =")
print(words(P - N))
