#!/usr/bin/env python3
# Distributed under the MIT software license, see the accompanying
# file COPYING or https://www.opensource.org/licenses/mit-license.php.
"""Generate the constants that the unit tests use for the 512-bit curve.

They take the place of the secp256k1 constants in src/tests.c. All values are
computed with Python integers and hashlib, so they do not depend on the C
code in any way. The output is deterministic.

Usage: tests_vectors_k512_generate.py > src/tests_vectors_k512.h
"""

import hashlib
import hmac
import textwrap

from tests_arith_generate import CURVES, Rng, pt_add, pt_mul

CURVE = CURVES[512]
P, N, LAM, BETA, G = (CURVE[k] for k in ("p", "n", "lambda", "beta", "g"))
NBYTES = 64
B = 7

assert P % 4 == 3 and P % 3 == 1


def b64(v):
    return v.to_bytes(NBYTES, "big")


def neg(pt):
    return pt[0], -pt[1] % P


def lift_x(x):
    """The point with the given x and an even y, or None."""
    rhs = (x**3 + B) % P
    y = pow(rhs, (P + 1) // 4, P)
    if y * y % P != rhs:
        return None
    return (x, y) if y % 2 == 0 else (x, P - y)


def cube_roots(a):
    """All cube roots of a."""
    a %= P
    if pow(a, (P - 1) // 3, P) != 1:
        return []
    # P - 1 = 3^s * t, where 3 does not divide t. With e = 1/3 mod t the cube of a^e
    # is a times an element of the subgroup of order 3^s. That subgroup is small
    # enough to try all of its elements as the correction.
    s, t = 0, P - 1
    while t % 3 == 0:
        s, t = s + 1, t // 3
    g = next(pow(c, t, P) for c in range(2, 100) if pow(c, (P - 1) // 3, P) != 1)
    r0 = pow(a, pow(3, -1, t), P)
    r = next(r0 * pow(g, j, P) % P for j in range(3**s) if pow(r0 * pow(g, j, P), 3, P) == a)
    return sorted([r, r * BETA % P, r * BETA * BETA % P])


def mul(k, pt):
    return pt_mul(P, k % N, pt)


def compressed(pt):
    return bytes([2 + (pt[1] & 1)]) + b64(pt[0])


def uncompressed(pt):
    return b"\x04" + b64(pt[0]) + b64(pt[1])


class FixedBase:
    """x*G with a table of j * 16^i * G, to make the hashes below cheap."""

    def __init__(self):
        self.table = []
        base = G
        for _ in range(4 * NBYTES // 2):
            row = [None]
            for _ in range(15):
                row.append(pt_add(P, row[-1], base))
            self.table.append(row)
            base = pt_add(P, row[15], base)

    def __call__(self, k):
        acc = None
        i = 0
        while k:
            acc = pt_add(P, acc, self.table[i][k & 15])
            k >>= 4
            i += 1
        return acc


MUL_G = FixedBase()
MUSIG_G = MUL_G


def accumulate(h, pt):
    """Mirror of test_ecmult_accumulate in src/tests.c."""
    h.update(b"\x00" if pt is None else uncompressed(pt))


def ecmult_hash_sha(prefix, iters):
    """Mirror of test_ecmult_constants_sha, with SHA-512 deriving the scalars."""
    h = hashlib.sha256()
    for k in (0, 1, N - 1):
        accumulate(h, MUL_G(k))
    for i in range(iters):
        key = hashlib.sha512(prefix.to_bytes(4, "little") + i.to_bytes(2, "little")).digest()
        accumulate(h, MUL_G(int.from_bytes(key, "big") % N))
    return h.digest()


def ecmult_hash_2bit():
    """Mirror of test_ecmult_constants_2bit."""
    h = hashlib.sha256()
    for i in range(37):
        accumulate(h, MUL_G(i))
        accumulate(h, MUL_G(-i % N))
    pts = [MUL_G(j) for j in range(1, 256, 2)]
    for _ in range(8 * NBYTES):
        for pt in pts:
            accumulate(h, pt)
        pts = [pt_add(P, pt, pt) for pt in pts]
    return h.digest()


def rfc6979_nonce(key, msg, counter):
    """Mirror of nonce_function_rfc6979 without extra data, with HMAC-SHA-512."""
    def mac(k, data):
        return hmac.new(k, data, "sha512").digest()
    seed = key + msg
    v, k = b"\x01" * NBYTES, b"\x00" * NBYTES
    k = mac(k, v + b"\x00" + seed)
    v = mac(k, v)
    k = mac(k, v + b"\x01" + seed)
    v = mac(k, v)
    for i in range(counter + 1):
        if i > 0:
            k = mac(k, v + b"\x00")
            v = mac(k, v)
        v = mac(k, v)
    return v


def ecdsa_sign(seckey, msg):
    """Mirror of secp256k1_ecdsa_sign with the default nonce function."""
    d = int.from_bytes(seckey, "big")
    m = int.from_bytes(msg, "big") % N
    assert 0 < d < N
    counter = 0
    while True:
        k = int.from_bytes(rfc6979_nonce(seckey, b64(m), counter), "big")
        counter += 1
        if not 0 < k < N:
            continue
        r = MUL_G(k)[0] % N
        s = pow(k, -1, N) * (m + r * d) % N
        if r == 0 or s == 0:
            continue
        return b64(r) + b64(min(s, N - s))


def tagged_hash(tag, *parts):
    t = hashlib.sha512(tag).digest()
    return hashlib.sha512(t + t + b"".join(parts)).digest()


def schnorr_challenge(rx, px, msg):
    return int.from_bytes(tagged_hash(b"secp512k1/challenge", b64(rx), b64(px), msg), "big") % N


def schnorr_sign(seckey, msg, aux):
    """BIP-340 signing with SHA-512, 64-byte values and the secp512k1 tags.

    Returns the signature and whether the public key and the nonce point had an odd y.
    """
    d = int.from_bytes(seckey, "big")
    pub = MUL_G(d)
    if pub[1] & 1:
        d = N - d
    mask = tagged_hash(b"secp512k1/aux", aux if aux is not None else bytes(NBYTES))
    t = bytes(x ^ y for x, y in zip(b64(d), mask))
    k = int.from_bytes(tagged_hash(b"secp512k1/nonce", t, b64(pub[0]), msg), "big") % N
    assert k != 0
    big_r = MUL_G(k)
    if big_r[1] & 1:
        k = N - k
    e = schnorr_challenge(big_r[0], pub[0], msg)
    return b64(big_r[0]) + b64((k + e * d) % N), pub[1] & 1, big_r[1] & 1


def schnorr_verify(px, msg, sig):
    pub = lift_x(px) if px < P else None
    r, s = int.from_bytes(sig[:NBYTES], "big"), int.from_bytes(sig[NBYTES:], "big")
    if pub is None or r >= P or s >= N:
        return False
    e = schnorr_challenge(r, px, msg)
    big_r = pt_add(P, MUL_G(s), mul(N - e, pub))
    return big_r is not None and big_r[1] % 2 == 0 and big_r[0] == r


def compressed_ext(pt):
    return bytes(NBYTES + 1) if pt is None else compressed(pt)


def musig_sign(seckeys, secrands, msg):
    """BIP-327 for two or more signers, with SHA-512, 64-byte values and the
    Schnorr challenge of the 512-bit scheme. No tweaks and no extra input.

    Returns the aggregate public key, the public nonces, the aggregate nonce,
    the partial signatures and the final signature.
    """
    def hash_scalar(tag, *parts):
        return int.from_bytes(tagged_hash(tag, *parts), "big") % N

    pubs = [MUSIG_G(int.from_bytes(sk, "big")) for sk in seckeys]
    pks = [compressed(pt) for pt in pubs]
    list_hash = tagged_hash(b"KeyAgg list", *pks)
    second = next((pk for pk in pks if pk != pks[0]), None)
    coefs = [1 if pk == second else hash_scalar(b"KeyAgg coefficient", list_hash, pk) for pk in pks]
    agg = None
    for a, pt in zip(coefs, pubs):
        agg = pt_add(P, agg, mul(a, pt))
    agg_x = b64(agg[0])

    secnonces, pubnonces = [], []
    for sk, pk, rand in zip(seckeys, pks, secrands):
        mask = tagged_hash(b"MuSig/aux", rand)
        seed = bytes(x ^ y for x, y in zip(sk, mask))
        common = (seed + bytes([len(pk)]) + pk + bytes([len(agg_x)]) + agg_x +
                  b"\x01" + len(msg).to_bytes(8, "big") + msg + (0).to_bytes(4, "big"))
        ks = [hash_scalar(b"MuSig/nonce", common, bytes([i])) for i in (0, 1)]
        assert all(ks)
        secnonces.append(ks)
        pubnonces.append(compressed(MUSIG_G(ks[0])) + compressed(MUSIG_G(ks[1])))
    r1 = r2 = None
    for ks in secnonces:
        r1, r2 = pt_add(P, r1, MUSIG_G(ks[0])), pt_add(P, r2, MUSIG_G(ks[1]))
    aggnonce = compressed_ext(r1) + compressed_ext(r2)
    b = hash_scalar(b"MuSig/noncecoef", aggnonce, agg_x, msg)
    big_r = pt_add(P, r1, mul(b, r2))
    assert big_r is not None
    e = schnorr_challenge(big_r[0], agg[0], msg)
    partials = []
    for sk, a, ks in zip(seckeys, coefs, secnonces):
        k1, k2 = ks if big_r[1] % 2 == 0 else (N - ks[0], N - ks[1])
        d = int.from_bytes(sk, "big")
        if agg[1] & 1:
            d = N - d
        partials.append((k1 + b * k2 + e * a * d) % N)
    sig = b64(big_r[0]) + b64(sum(partials) % N)
    assert schnorr_verify(agg[0], msg, sig)
    return agg_x, pubnonces, aggnonce, [b64(s) for s in partials], sig, agg[1] & 1, big_r[1] & 1


# sqrt(-3), chosen so that (-ELLSWIFT_C0 - 1)/2 is beta. See src/modules/ellswift/main_k512_impl.h.
ELLSWIFT_C0 = (-2 * BETA - 1) % P
assert ELLSWIFT_C0 * ELLSWIFT_C0 % P == P - 3


def fe_sqrt(a):
    r = pow(a, (P + 1) // 4, P)
    return r if r * r % P == a % P else None


def xswiftec(u, t):
    """The ElligatorSwift map of BIP-324 over the field of the 512-bit curve.

    Returns x and which of the three candidates it is.
    """
    if u == 0:
        u = 1
    if t == 0:
        t = 1
    if (u**3 + t**2 + B) % P == 0:
        t = 2 * t % P
    x_ = (u**3 + B - t**2) * pow(2 * t, -1, P) % P
    y_ = (x_ + t) * pow(ELLSWIFT_C0 * u, -1, P) % P
    candidates = ((u + 4 * y_**2) % P, (-x_ * pow(y_, -1, P) - u) * pow(2, -1, P) % P,
                  (x_ * pow(y_, -1, P) - u) * pow(2, -1, P) % P)
    for i, x in enumerate(candidates):
        if lift_x(x) is not None:
            return x, i
    raise AssertionError


def xswiftec_inv(x, u, case):
    """The inverse of xswiftec from BIP-324. Returns t or None."""
    if case & 2 == 0:
        if lift_x((-x - u) % P) is not None:
            return None
        v = x
        s = -(u**3 + B) * pow(u**2 + u * v + v**2, -1, P) % P
    else:
        s = (x - u) % P
        if s == 0:
            return None
        r = fe_sqrt(-s * (4 * (u**3 + B) + 3 * s * u**2) % P)
        if r is None:
            return None
        if case & 1 and r == 0:
            return None
        v = (-u + r * pow(s, -1, P)) * pow(2, -1, P) % P
    w = fe_sqrt(s)
    if w is None:
        return None
    half = pow(2, -1, P)
    if case & 5 == 0:
        return -w * (u * (1 - ELLSWIFT_C0) * half + v) % P
    if case & 5 == 1:
        return w * (u * (1 + ELLSWIFT_C0) * half + v) % P
    if case & 5 == 4:
        return w * (u * (1 - ELLSWIFT_C0) * half + v) % P
    return -w * (u * (1 + ELLSWIFT_C0) * half + v) % P


# Output helpers.

def words(v):
    w = ["0x%08xUL" % ((v >> (32 * i)) & 0xFFFFFFFF) for i in range(15, -1, -1)]
    return [", ".join(w[i:i + 4]) for i in (0, 4, 8, 12)]


def const(macro, *values):
    rows = [row for v in values for row in words(v)]
    return [macro + "("] + ["    " + row + ("," if i + 1 < len(rows) else "") for i, row in enumerate(rows)] + [")"]


def fe(v):
    return const("SECP256K1_FE_CONST16", v)


def scalar(v):
    return const("SECP256K1_SCALAR_CONST16", v)


def ge(pt):
    return const("SECP256K1_GE_CONST16", pt[0], pt[1])


def gej(pt):
    return const("SECP256K1_GEJ_CONST16", pt[0], pt[1])


def byte_rows(data, indent="    "):
    rows = [", ".join("0x%02x" % c for c in data[i:i + 16]) for i in range(0, len(data), 16)]
    return [indent + row + ("," if i + 1 < len(rows) else "") for i, row in enumerate(rows)]


def byte_array(data):
    return ["{"] + byte_rows(data) + ["}"]


def byte_table(entries):
    out = ["{"]
    for i, data in enumerate(entries):
        out += ["    {"] + byte_rows(data, "        ") + ["    }" + ("," if i + 1 < len(entries) else "")]
    return out + ["}"]


def define(name, lines, comment=None):
    print()
    if comment:
        print("/* " + "\n * ".join(textwrap.wrap(comment, 76)) + " */")
    print("#define SECP256K1_TESTS_K512_" + name + " " + " \\\n".join(lines))


def main():
    rng = Rng("secp256k1/tests/512")

    def rand_scalar():
        return 1 + rng.below(N - 1)

    def rand_point():
        return mul(rand_scalar(), G)

    def on_curve(pt):
        return (pt[1] * pt[1] - pt[0]**3 - B) % P == 0

    assert on_curve(G) and mul(N, G) is None and MUL_G(LAM) == (BETA * G[0] % P, G[1])

    print("/* Generated by tools/tests_vectors_k512_generate.py. Do not edit. */")
    print("#ifndef SECP256K1_TESTS_VECTORS_K512_H")
    print("#define SECP256K1_TESTS_VECTORS_K512_H")

    # Scalar and field tests.
    define("ORDER_MINUS_1", scalar(N - 1), "The group order n and its neighbors, without reduction.")
    define("ORDER", const("SECP256K1_SCALAR_CONST16", N))
    define("ORDER_PLUS_1", scalar(N + 1))
    define("SCALAR_MAX", scalar(2**512 - 1), "2^512 - 1")
    define("FIELD_PRIME_MINUS_1", fe(P - 1), "p - 1")
    pattern = bytes(0x11 * r + c for r in range(NBYTES // 8) for c in range(8))
    define("CONVERT_BYTES", byte_array(pattern), "A byte pattern and the same value as field element.")
    define("CONVERT_FE", fe(int.from_bytes(pattern, "big")))
    define("CONVERT_FE_STORAGE", const("SECP256K1_FE_STORAGE_CONST16", int.from_bytes(pattern, "big")))
    define("FIELD_PRIME_BYTES", byte_array(b64(P)), "p, p + 1, 1, 2^512 - 1 and (2^512 - 1) mod p")
    define("FIELD_PRIME_PLUS_1_BYTES", byte_array(b64(P + 1)))
    define("ONE_BYTES", byte_array(b64(1)))
    define("ALL_ONES_BYTES", byte_array(b64(2**512 - 1)))
    define("ALL_ONES_REDUCED_BYTES", byte_array(b64((2**512 - 1) % P)))
    define("ALL_ONES_REDUCED_FE", fe((2**512 - 1) % P))

    # Group tests.
    pt = rand_point()
    q = neg((BETA * pt[0] % P, pt[1]))
    assert q == mul(-LAM, pt) and q[0] != pt[0] and (q[1] + pt[1]) % P == 0
    define("BAD_PAIR_P", gej(pt), "A random point P, Q = -lambda*P and P + Q. P and Q have opposite y and different x.")
    define("BAD_PAIR_Q", gej(q))
    define("BAD_PAIR_SUM", gej(pt_add(P, pt, q)))

    # Ecmult tests.
    a, xn, gn = rand_point(), rand_scalar(), rand_scalar()
    define("CHAIN_A", gej(a), "A random point A, random scalars xn and gn, and the value of X in run_ecmult_chain "
           "after 20000 rounds of X = xn*X + gn*G, xn *= 0x1337, gn *= 0x7113.")
    define("CHAIN_XN", scalar(xn))
    define("CHAIN_GN", scalar(gn))
    ae, ge_ = 1, 0
    for _ in range(20000):
        ae, ge_ = ae * xn % N, (ge_ * xn + gn) % N
        xn, gn = xn * 0x1337 % N, gn * 0x7113 % N
    define("CHAIN_RESULT", gej(pt_add(P, mul(ae, a), mul(ge_, G))))
    define("TWO_POW_2_POW_500", fe(pow(2, 2**500, P)), "2^(2^500) mod p")
    a, xn = rand_point(), rand_scalar()
    define("CONST_MULT_A", ge(a), "A random point A, a random scalar xn and xn*A.")
    define("CONST_MULT_XN", scalar(xn))
    define("CONST_MULT_B", ge(mul(xn, a)))
    s = rand_scalar()
    define("CONST_CHAIN_SCALAR", scalar(s), "A random scalar s and s^100 * G.")
    define("CONST_CHAIN_POINT", gej(mul(pow(s, 100, N), G)))
    define("ECMULT_HASH_1024", byte_array(ecmult_hash_sha(4808378, 1024)),
           "The hashes that the ecmult constants tests expect. The scalars come from SHA-512 in place of SHA-256.")
    define("ECMULT_HASH_2048", byte_array(ecmult_hash_sha(1607366309, 2048)))
    define("ECMULT_HASH_2BIT", byte_array(ecmult_hash_2bit()))

    # Public key parsing. The entries follow the order of the secp256k1 tables.
    def xy(pt):
        return b64(pt[0]) + b64(pt[1])

    while True:
        x = rng.bits(8 * NBYTES - 16) << 8
        pt = lift_x(x)
        if pt and any(y >> (8 * NBYTES - 8) == 0 and y & 0xFF == 0 for y in (pt[1], P - pt[1])):
            if not (pt[1] >> (8 * NBYTES - 8) == 0 and pt[1] & 0xFF == 0):
                pt = neg(pt)
            break
    valid = [("leading and trailing zeros in x and y", pt)]
    # 8 is not a square in this field, so no point has a third root of unity as x.
    assert lift_x(BETA) is None and lift_x(2 * BETA % P) is not None
    valid.append(("x equal to twice a third root of unity", lift_x(2 * BETA % P)))
    x = P - 1
    while lift_x(x) is None:
        x -= 1
    valid += [("largest x, %d below p (1/2)" % (P - x), lift_x(x)), ("largest x (2/2)", neg(lift_x(x)))]
    x = 0
    while lift_x(x) is None:
        x += 1
    valid += [("smallest x, which is %d (1/2)" % x, lift_x(x)), ("smallest x (2/2)", neg(lift_x(x)))]
    y = P - 1
    while not cube_roots(y * y - B):
        y -= 1
    valid += [("largest y, %d below p (%d/3)" % (P - y, i + 1), (x, y)) for i, x in enumerate(cube_roots(y * y - B))]
    y = 1
    while not cube_roots(y * y - B):
        y += 1
    valid += [("smallest y, which is %d (%d/3)" % (y, i + 1), (x, y)) for i, x in enumerate(cube_roots(y * y - B))]
    assert len(valid) == 12 and all(on_curve(pt) for _, pt in valid)

    # y = p + k is the smallest overflowing y for which k is the y of three points.
    k = 1
    while not cube_roots(k * k - B):
        k += 1
    xvalid = [("valid if the y overflow is ignored, y = p + %d (%d/3)" % (k, i + 1), b64(x) + b64(P + k))
              for i, x in enumerate(cube_roots(k * k - B))]
    pt = rand_point()
    y8 = pow(pt[0]**3 + 8, (P + 1) // 4, P)
    assert (y8 * y8 - pt[0]**3 - 8) % P in (0, P - 2 * (pt[0]**3 + 8) % P)
    xvalid.append(("x on the curve, y is the result of the sqrt ladder for x^3 + 8", b64(pt[0]) + b64(y8)))
    assert len(xvalid) == 4 and all(lift_x(int.from_bytes(e[:NBYTES], "big")) for _, e in xvalid)

    invalid = []
    x = -2 * BETA % P
    assert pow(x, 3, P) == P - 8 and lift_x(x) is None
    invalid.append(("x is a third root of -8, y is -(x^3 + 7) = 1, on the curve y^2 = x^3 + 9", b64(x) + b64(1)))
    # x = p + k is the smallest overflowing x for which k is the x of a point.
    k = 0
    while lift_x(k) is None:
        k += 1
    pt = lift_x(k)
    invalid += [("valid if the x overflow is ignored, x = p + %d (1/2)" % k, b64(P + k) + b64(pt[1])),
                ("valid if the x overflow is ignored (2/2)", b64(P + k) + b64(P - pt[1]))]
    # The largest x that is not on the curve, and zero. The y values are roots of -(x^3 + 7).
    x = P - 1
    while lift_x(x) is not None:
        x -= 1
    for x, label in ((x, "x is %d below p" % (P - x)), (0, "x is zero")):
        y = pow(-(x**3 + B) % P, (P + 1) // 4, P)
        assert (y * y + x**3 + B) % P == 0
        invalid += [(label + ", not on the curve, y^2 = -(x^3 + 7) (1/2)", b64(x) + b64(y)),
                    (label + " (2/2)", b64(x) + b64(P - y))]
    assert len(invalid) == 7 and all(int.from_bytes(e[:NBYTES], "big") >= P or
                                     lift_x(int.from_bytes(e[:NBYTES], "big")) is None for _, e in invalid)

    print()
    print("/* Points for run_ec_pubkey_parse_test, as x and y.")
    print(" * Valid points:")
    for i, (label, _) in enumerate(valid):
        print(" *  %2d: %s" % (i, label))
    print(" * Points with a valid x only:")
    for i, (label, _) in enumerate(xvalid):
        print(" *  %2d: %s" % (i, label))
    print(" * Points with an invalid x:")
    for i, (label, _) in enumerate(invalid):
        print(" *  %2d: %s" % (i, label))
    print(" */")
    print("#define SECP256K1_TESTS_K512_PARSE_VALID " + " \\\n".join(byte_table([xy(pt) for _, pt in valid])))
    define("PARSE_XVALID", byte_table([e for _, e in xvalid]))
    define("PARSE_INVALID", byte_table([e for _, e in invalid]))
    define("G_UNCOMPRESSED", byte_array(uncompressed(G) + b"\x00"),
           "The generator, uncompressed and compressed, each followed by one byte that nothing may read.")
    define("G_COMPRESSED", byte_array(compressed(G) + b"\x00"))

    # Public key comparison and sorting.
    x1, x2 = sorted([rand_point()[0], rand_point()[0]])
    define("CMP_PK1", byte_array(b"\x02" + b64(x1)), "Two public keys with an even y, the first with the smaller x.")
    define("CMP_PK2", byte_array(b"\x02" + b64(x2)))
    tops = [t for t in range(1, 256) if lift_x(t << (8 * NBYTES - 8))][:5]
    keys = [bytes([2, t]) for t in tops[2:]] + [bytes([3, t]) for t in tops[:2]]
    assert keys == sorted(keys)
    define("SORT_PKS", ["{ " + ", ".join("{ 0x%02x, 0x%02x }" % (k[0], k[1]) for k in keys) + " }"],
           "Five public keys in sorted order. Their x is the given byte followed by zeros.")

    # ECDSA verification edge cases.
    pt = lift_x(N)
    define("ECDSA_R0_PUBKEY", byte_array(compressed(pt if pt else G)),
           "A public key with x = n, which is 0 mod n." if pt else
           "The generator. There is no point with x = n on this curve.")
    r = 2
    while lift_x(r) is None or lift_x(r + N) is None:
        r += 1
    assert r + N < P
    define("ECDSA_MSG0_R", ["%d" % r], "The smallest r > 1 for which r and r + n are both the x of a point, "
           "and public keys with these x. A signature (r, r) for message 0 has R = Q.")
    define("ECDSA_MSG0_PUBKEY", byte_array(compressed(lift_x(r))))
    define("ECDSA_MSG0_PUBKEY2", byte_array(compressed(lift_x(r + N))))
    # Verification also tries r + n as x of the point if r is below p - n. This r is the largest
    # below that bound for which r and r + n are both the x of a point.
    r = next(v for v in range(P - N - 1, 0, -1) if lift_x(v) and lift_x(v + N))
    assert P - N - r < 16
    rinv = pow(r, -1, N)
    define("ECDSA_MSG1_R", byte_array(b64(r)), "The largest r below p - n for which r and r + n are both the x of a point, "
           "and the keys (R - G)/r for these two points R. A signature (r, 1) for message 1 has G + r*Q = R.")
    define("ECDSA_MSG1_PUBKEY", byte_array(compressed(mul(rinv, pt_add(P, lift_x(r), neg(G))))))
    define("ECDSA_MSG1_PUBKEY2", byte_array(compressed(mul(rinv, pt_add(P, lift_x(r + N), neg(G))))))
    big_r = rand_point()
    r = big_r[0] % N
    define("ECDSA_MSGNEG1_R", byte_array(b64(r)), "r = x(R) for a random R, and the key (R + G)/r. "
           "A signature (r, 1) for message -1 has -G + r*Q = R.")
    define("ECDSA_MSGNEG1_PUBKEY", byte_array(compressed(mul(pow(r, -1, N), pt_add(P, big_r, G)))))
    r = P - N + G[0]
    assert G[0] == 2 and 0 < r < N
    define("ECDSA_OVERFLOW_R", byte_array(b64(r)), "r = p - n + 2, so that (r + n) mod p = 2, and the key G/r. "
           "A signature (r, 1) for message 0 has R = G, whose x is 2.")
    define("ECDSA_OVERFLOW_PUBKEY", byte_array(compressed(mul(pow(r, -1, N), G))))
    while True:
        k, d = rand_scalar(), rand_scalar()
        m = -MUL_G(k)[0] * d % N
        if m & 0xFF != 0xAA:
            break
    define("ECDSA_S0_NONCE", byte_array(b64(k)), "Nonces k and n - k, a key d and the message -x(k*G)*d, for which s is zero.")
    define("ECDSA_S0_NONCE2", byte_array(b64(N - k)))
    define("ECDSA_S0_KEY", byte_array(b64(d)))
    define("ECDSA_S0_MSG", byte_array(b64(m)))

    # ECDSA known answers.
    cases = [(b64(rand_scalar()), b64(rng.bits(512))) for _ in range(4)]
    cases += [(b64(1), b64(rng.bits(512))), (b64(N - 1), b64(rng.bits(512))),
              (b64(rand_scalar()), b64(0)), (b64(rand_scalar()), b64(N)), (b64(rand_scalar()), b64(2**512 - 1))]
    print()
    print("/* ECDSA signatures with the default nonce function, which is RFC 6979 with HMAC-SHA-512.")
    print(" * The last three messages are 0, n and 2^512 - 1. */")
    print("static const struct {")
    print("    unsigned char seckey[64];")
    print("    unsigned char msg[64];")
    print("    unsigned char pubkey[129];")
    print("    unsigned char sig[128];")
    print("} secp256k1_tests_k512_ecdsa_kat[] = {")
    for seckey, msg in cases:
        pub = uncompressed(MUL_G(int.from_bytes(seckey, "big")))
        print("    {")
        for field in (seckey, msg, pub, ecdsa_sign(seckey, msg)):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")

    # ECDH known answers.
    print()
    print("/* ECDH with the default hash function, which is SHA-256 of the compressed point. */")
    print("static const struct {")
    print("    unsigned char seckey[64];")
    print("    unsigned char pubkey[129];")
    print("    unsigned char secret[32];")
    print("} secp256k1_tests_k512_ecdh_kat[] = {")
    for _ in range(4):
        d, pub = rand_scalar(), rand_point()
        print("    {")
        for field in (b64(d), uncompressed(pub), hashlib.sha256(compressed(mul(d, pub))).digest()):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")

    # Public key recovery edge cases.
    def pad(text):
        return (text + b"." * NBYTES)[:NBYTES]

    msg = pad(b"This is a very secret message...")
    m = int.from_bytes(msg, "big") % N
    counter = 0
    while True:
        k = int.from_bytes(pad(b"This is the nonce we will use %d..." % counter), "big") % N
        big_r = MUL_G(k)
        r, s = big_r[0] % N, m * pow(k, -1, N) % N
        recid = (big_r[1] & 1) ^ (s > N // 2)
        if recid == 0 and big_r[0] < N:
            break
        counter += 1
    define("RECOVERY_MSG", byte_array(msg), "A message and its signature with the nonce 'This is the nonce we will use "
           "%d...' and the invalid secret key 0. The recovery id of this signature is 0. Recovery gives the point at "
           "infinity for it and a valid key for the id 1." % counter)
    define("RECOVERY_SIG_KEY0", byte_array(b64(r) + b64(min(s, N - s))))
    r = 2
    while lift_x(r) is None or lift_x(r + N) is None:
        r += 1
    assert r < 128
    zeros = bytes(NBYTES - 1)
    define("RECOVERY_SIGB", byte_array(b64(r) + b64(r)),
           "The signature (%d, %d), which can be recovered with all 4 recovery ids, in compact form and in DER." % (r, r))
    define("RECOVERY_SIGB_DER", ["{0x30, 0x06, 0x02, 0x01, 0x%02x, 0x02, 0x01, 0x%02x}" % (r, r)])
    define("RECOVERY_SIGB_DER_ALT1", byte_array(bytes([0x30, NBYTES + 5, 0x02, NBYTES]) + zeros + bytes([r, 0x02, 0x01, r])),
           "The same signature with leading zeros, first in r and then in s, as integers of 64 and of 65 bytes.")
    define("RECOVERY_SIGB_DER_ALT2", byte_array(bytes([0x30, NBYTES + 5, 0x02, 0x01, r, 0x02, NBYTES]) + zeros + bytes([r])))
    define("RECOVERY_SIGB_DER_ALT3", byte_array(bytes([0x30, NBYTES + 6, 0x02, NBYTES + 1, 0]) + zeros + bytes([r, 0x02, 0x01, r])))
    define("RECOVERY_SIGB_DER_ALT4", byte_array(bytes([0x30, NBYTES + 6, 0x02, 0x01, r, 0x02, NBYTES + 1, 0]) + zeros + bytes([r])))
    define("RECOVERY_SIGB_DER_LONG", byte_array(bytes([0x30, NBYTES + 6, 0x02, NBYTES + 1, 0]) + b64(N + r) + bytes([0x02, 0x01, r])),
           "(n + %d, %d) in DER." % (r, r))
    r = 1
    while lift_x(r) is None:
        r += 1
    define("RECOVERY_SIGC_R", ["%d" % r], "The smallest x of a point, and the signature (%d, 1)." % r)
    define("RECOVERY_SIGC", byte_array(b64(r) + b64(1)))

    # X-only public keys.
    define("XONLY_CMP_PK1", byte_array(b64(x1)), "The x coordinates of CMP_PK1 and CMP_PK2.")
    define("XONLY_CMP_PK2", byte_array(b64(x2)))

    # Schnorr signatures.
    def padded(data):
        return data + bytes(80 - len(data))

    msgs = [b64(rng.bits(512)), b64(rng.bits(512)), b"", b"\x11",
            rng.bits(136).to_bytes(17, "big"), rng.bits(640).to_bytes(80, "big"), bytes(NBYTES), b"\xff" * NBYTES]
    auxs = [None, b64(rng.bits(512)), None, b64(rng.bits(512)), bytes(NBYTES), b64(rng.bits(512)), b"\xff" * NBYTES, None]
    # Draw the random keys again until the signatures show all four combinations of the parities.
    parities = set()
    while len(parities) != 4:
        keys = [b64(rand_scalar()) for _ in msgs]
        keys[2], keys[3] = b64(1), b64(N - 1)
        valid = []
        parities = set()
        for seckey, msg, aux in zip(keys, msgs, auxs):
            sig, p_odd, r_odd = schnorr_sign(seckey, msg, aux)
            px = MUL_G(int.from_bytes(seckey, "big"))[0]
            assert schnorr_verify(px, msg, sig)
            parities.add((p_odd, r_odd))
            valid.append((seckey, b64(px), aux, msg, sig))
    print()
    print("/* Schnorr signatures for the scheme that src/modules/schnorrsig/main_k512_impl.h describes.")
    print(" * Without auxiliary randomness the signature is the one for 64 zero bytes. */")
    print("static const struct {")
    print("    unsigned char seckey[64];")
    print("    unsigned char pubkey[64];")
    print("    int has_aux;")
    print("    unsigned char aux[64];")
    print("    size_t msglen;")
    print("    unsigned char msg[80];")
    print("    unsigned char sig[128];")
    print("} secp256k1_tests_k512_schnorrsig_valid[] = {")
    for seckey, px, aux, msg, sig in valid:
        print("    {")
        for field in (seckey, px):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("        %d," % (aux is not None))
        print("        {\n" + "\n".join(byte_rows(aux or bytes(NBYTES), "            ")) + "\n        },")
        print("        %d," % len(msg))
        for field in (padded(msg), sig):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("    },")
    print("};")

    seckey, px, _, msg, sig = valid[0]
    d = int.from_bytes(seckey, "big")
    px_int = int.from_bytes(px, "big")
    if MUL_G(d)[1] & 1:
        d = N - d
    r, s = int.from_bytes(sig[:NBYTES], "big"), int.from_bytes(sig[NBYTES:], "big")
    e = schnorr_challenge(r, px_int, msg)
    k = (s - e * d) % N
    off_curve = rng.bits(511)
    while lift_x(off_curve) is not None:
        off_curve += 1
    other = rand_point()[0]
    invalid = [
        ("the nonce point has an odd y", msg, sig[:NBYTES] + b64((e * d - k) % N)),
        ("s is negated", msg, sig[:NBYTES] + b64(N - s)),
        ("the message differs in one bit", bytes([msg[0] ^ 1]) + msg[1:], sig),
        ("the message lacks its last byte", msg[:-1], sig),
        ("r is p", msg, b64(P) + sig[NBYTES:]),
        ("r is not the x of a point", msg, b64(off_curve) + sig[NBYTES:]),
        ("s is n", msg, sig[:NBYTES] + b64(N)),
        ("s*G - e*P is the point at infinity", msg, b64(other) + b64(schnorr_challenge(other, px_int, msg) * d % N)),
        # The nonce point is G, whose x is 2 and whose y is even.
        ("valid if r = p + 2 is reduced modulo p", msg, b64(P + 2) + b64((1 + schnorr_challenge(P + 2, px_int, msg) * d) % N)),
    ]
    assert not any(schnorr_verify(px_int, m, sg) for _, m, sg in invalid)
    print()
    print("/* Invalid Schnorr signatures for the first public key above:")
    for i, (label, _, _) in enumerate(invalid):
        print(" *  %d: %s" % (i, label))
    print(" */")
    print("static const struct {")
    print("    size_t msglen;")
    print("    unsigned char msg[80];")
    print("    unsigned char sig[128];")
    print("} secp256k1_tests_k512_schnorrsig_invalid[] = {")
    for _, m, sg in invalid:
        print("    {")
        print("        %d," % len(m))
        for field in (padded(m), sg):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("    },")
    print("};")
    assert G == (2, G[1]) and G[1] % 2 == 0 and lift_x(2) == G
    print()
    print("/* Byte strings that are not x-only public keys: an x that is not on the curve, p, and p + 2. */")
    print("static const unsigned char secp256k1_tests_k512_xonly_invalid[3][64] = " + "\n".join(byte_table([b64(off_curve), b64(P), b64(P + 2)])) + ";")

    # MuSig2.
    print()
    print("/* MuSig2 sessions of two signers for the scheme that src/modules/musig/main_k512_impl.h")
    print(" * describes. The second session has the same key twice. */")
    print("static const struct {")
    print("    unsigned char seckey[2][64];")
    print("    unsigned char secrand[2][64];")
    print("    unsigned char msg[64];")
    print("    unsigned char agg_pk[64];")
    print("    unsigned char pubnonce[2][130];")
    print("    unsigned char aggnonce[130];")
    print("    unsigned char partial_sig[2][64];")
    print("    unsigned char sig[128];")
    print("} secp256k1_tests_k512_musig_kat[] = {")
    parities = set()
    sessions = 0
    while len(parities) < 4 or sessions < 4:
        seckeys = [b64(rand_scalar()), b64(rand_scalar())]
        if sessions == 1:
            seckeys[1] = seckeys[0]
        secrands = [b64(rng.bits(512)), b64(rng.bits(512))]
        msg = b64(rng.bits(512))
        agg_x, pubnonces, aggnonce, partials, sig, p_odd, r_odd = musig_sign(seckeys, secrands, msg)
        if sessions >= 4 and (p_odd, r_odd) in parities:
            continue
        parities.add((p_odd, r_odd))
        sessions += 1

        def rows(data):
            return "{\n" + "\n".join(byte_rows(data, "            ")) + "\n        }"

        print("    {")
        for group in (seckeys, secrands):
            print("        {" + ", ".join(rows(x) for x in group) + "},")
        print("        " + rows(msg) + ",")
        print("        " + rows(agg_x) + ",")
        print("        {" + ", ".join(rows(x) for x in pubnonces) + "},")
        print("        " + rows(aggnonce) + ",")
        print("        {" + ", ".join(rows(x) for x in partials) + "},")
        print("        " + rows(sig))
        print("    },")
    print("};")

    # ElligatorSwift.
    def fe_one_line(v):
        w = ["0x%08x" % ((v >> (32 * i)) & 0xFFFFFFFF) for i in range(15, -1, -1)]
        return "SECP256K1_FE_CONST16(" + ", ".join(w) + ")"

    def bytes_one_line(data):
        return "{" + ", ".join("0x%02x" % c for c in data) + "}"

    inv_tests = []
    bitmaps = {}
    kinds = (0x00, 0x33, 0xcc, 0xff)

    def inv_test(u, x):
        encs = [xswiftec_inv(x, u, c) for c in range(8)]
        for t in encs:
            assert t is None or xswiftec(u, t)[0] == x
        bitmap = sum(1 << c for c in range(8) if encs[c] is not None)
        row = "    {0x%02x, %s, %s, {%s}}" % (bitmap, fe_one_line(u), fe_one_line(x),
                                           ", ".join(fe_one_line(t or 0) for t in encs))
        return bitmap, row

    # A random pair has none, either half or all of the eight encodings. Take three of each kind.
    while any(bitmaps.get(kind, 0) < 3 for kind in kinds):
        bitmap, row = inv_test(rng.below(P - 1) + 1, rand_point()[0])
        assert bitmap in kinds
        if bitmaps.get(bitmap, 0) < 3:
            bitmaps[bitmap] = bitmaps.get(bitmap, 0) + 1
            inv_tests.append(row)
    x = rand_point()[0]
    inv_tests.append(inv_test(x, x)[1])
    define("ELLSWIFT_INV_TESTS", ["{"] + [row + ("," if i + 1 < len(inv_tests) else "") for i, row in enumerate(inv_tests)] + ["}"],
           "ElligatorSwift: pairs of u and x with the encodings t that the eight cases of the inverse map give. "
           "A bit of the first number says whether its case has an encoding. The last entry has u = x.")

    decode_inputs = [(0, 0), (0, rng.below(P)), (rng.below(P), 0), (P + 1, P + 2), (2**512 - 1, 2**512 - 1), (P, P)]
    while True:
        u = rng.below(P)
        t = fe_sqrt(-(u**3 + B) % P)
        if t:
            decode_inputs.append((u, t))
            break
    branches = set()
    while len(branches) < 3 or len(decode_inputs) < 16:
        u, t = rng.below(P), rng.below(P)
        branch = xswiftec(u, t)[1]
        if len(decode_inputs) >= 16 and branch in branches:
            continue
        branches.add(branch)
        decode_inputs.append((u, t))
    decode_tests = []
    for u, t in decode_inputs:
        x, _ = xswiftec(u % P, t % P)
        decode_tests.append("    {%s, %s, %d}" % (bytes_one_line(b64(u) + b64(t)), fe_one_line(x), (t % P) & 1))
    define("ELLSWIFT_DECODE_TESTS", ["{"] + [row + ("," if i + 1 < len(decode_tests) else "") for i, row in enumerate(decode_tests)] + ["}"],
           "ElligatorSwift: encodings u || t with the x they decode to and the parity of y, which is the parity of t mod p. "
           "The first entries have zeros, values that are not below p, and u^3 + t^2 + 7 = 0. The rest reach all three candidates of the map.")

    def ellswift_encode(pt):
        while True:
            u, case = rng.below(P - 1) + 1, rng.bits(3)
            t = xswiftec_inv(pt[0], u, case)
            if t is not None:
                if (t ^ pt[1]) & 1:
                    t = P - t
                return b64(u) + b64(t)

    tag = hashlib.sha256(b"bip324_ellswift_xonly_ecdh").digest()
    xdh_tests = []
    for i in range(6):
        ours, theirs = rand_scalar(), rand_scalar()
        ell_ours, ell_theirs = ellswift_encode(MUL_G(ours)), ellswift_encode(MUL_G(theirs))
        their_x = xswiftec(int.from_bytes(ell_theirs[:NBYTES], "big"), int.from_bytes(ell_theirs[NBYTES:], "big"))[0]
        assert their_x == MUL_G(theirs)[0]
        shared_x = mul(ours, lift_x(their_x))[0]
        initiating = i & 1
        ell_a, ell_b = (ell_ours, ell_theirs) if initiating else (ell_theirs, ell_ours)
        secret = hashlib.sha256(tag + tag + ell_a + ell_b + b64(shared_x)).digest()
        xdh_tests.append("    {%s, %s, %s, %d, %s}" % (bytes_one_line(b64(ours)), bytes_one_line(ell_ours), bytes_one_line(ell_theirs),
                                                    initiating, bytes_one_line(secret)))
    define("ELLSWIFT_XDH_TESTS", ["{"] + [row + ("," if i + 1 < len(xdh_tests) else "") for i, row in enumerate(xdh_tests)] + ["}"],
           "ElligatorSwift: a secret key, the encodings of both public keys, who initiates, and the shared secret "
           "of secp256k1_ellswift_xdh_hash_function_bip324.")

    # Modular inversion.
    def divsteps(modulus, x):
        """The number of divsteps, starting with delta = 1/2, after which g is zero."""
        delta2, f, g, steps = 1, modulus, x, 0
        while g:
            if delta2 > 0 and g & 1:
                delta2, f, g = 2 - delta2, g, (g - f) >> 1
            else:
                delta2, g = 2 + delta2, (g + (g & 1) * f) >> 1
            steps += 1
        return steps

    # The inversion in constant time runs 20 rounds of 59 divsteps. These inputs come from a search
    # for many divsteps and are not done after 18 rounds. Random inputs need about 1034. The search
    # found no input that needs the last round.
    hard_fe = int("e6288785e55877027d549cfe9570669629c9d726513be8cf67b0aa19d88de3f0"
                  "2d2597ede81160434790fe91ee073f6217479958e5294ab6f58a637e3786ec8f", 16)
    hard_scalar = int("81b230d1490b98a60bc04aa4e46a2c0b3df0408157bbb8101aa693000641c632"
                      "d54cd44230c072d905895e15f11d420939e6d84d83548abe1f12729ac8d3c7f9", 16)
    assert divsteps(P, hard_fe) == 1107 and divsteps(N, hard_scalar) == 1107 and 1107 > 18 * 59

    def pair(first, second):
        return ["{"] + first[:-1] + [first[-1] + ","] + second + ["}"]

    define("INVERSE_FE_CASE", pair(fe(hard_fe), fe(pow(hard_fe, -1, P))),
           "A field element whose inversion needs 1107 divsteps, and its inverse.")
    define("INVERSE_SCALAR_CASE", pair(scalar(hard_scalar), scalar(pow(hard_scalar, -1, N))),
           "A scalar whose inversion needs 1107 divsteps, and its inverse.")

    print()
    print("/* Modular inversion: a number, an odd modulus of up to 512 bits and the inverse. The sizes of")
    print(" * the moduli lie around the limbs of 62 bits. */")
    print("static const struct {")
    print("    unsigned char x[64];")
    print("    unsigned char modulus[64];")
    print("    unsigned char inverse[64];")
    print("} secp256k1_tests_k512_modinv[] = {")
    # A stream of its own keeps these vectors independent of the sections above.
    modinv_rng = Rng("secp256k1/tests/512/modinv")
    for i in range(16):
        bits = (512, 511, 497, 496, 435, 373, 311, 257)[i % 8]
        while True:
            modulus = (1 << (bits - 1)) | modinv_rng.below(1 << (bits - 1)) | 1
            x = modinv_rng.below(modulus)
            try:
                inverse = pow(x, -1, modulus)
            except ValueError:
                continue
            break
        print("    {")
        for field in (b64(x), b64(modulus), b64(inverse)):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")
    print()
    print("#endif /* SECP256K1_TESTS_VECTORS_K512_H */")


if __name__ == "__main__":
    main()
