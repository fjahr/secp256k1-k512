"""Prime order of finite field underlying secp512k1 (2^512 - 314258493)"""
P = 2^512 - 314258493

"""Finite field underlying secp512k1"""
F = FiniteField(P)

"""Elliptic curve secp512k1: y^2 = x^3 + 7"""
C = EllipticCurve([F(0), F(7)])

"""Base point of secp512k1"""
G = C.lift_x(2)
if int(G[1]) & 1:
    # G.y is even
    G = -G

"""Prime order of secp512k1"""
N = C.order()

"""Finite field of scalars of secp512k1"""
Z = FiniteField(N)

""" Beta value of secp512k1 non-trivial endomorphism: lambda * (x, y) = (beta * x, y)"""
BETA = F(5)^(2*(P-1)/3)

""" Lambda value of secp512k1 non-trivial endomorphism: lambda * (x, y) = (beta * x, y)"""
LAMBDA = Z(7)^((N-1)/3)

assert is_prime(P)
assert is_prime(N)

assert G[1] == 0x53BC462C8AF1C5D62098452AC975A06C798D8C3DD42A932A2D374C5AAD56C4B98FA5D711260D7E512638B64251CF3B6FCA419413C12543CBDCC79B77896B4DE2
assert N == 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEDD2794CDFCF7475FFFE2F922D0C8587E7602D68AA9A8C11986D52C874FA9B077

assert BETA != F(1)
assert BETA^3 == F(1)
assert BETA^2 + BETA + 1 == 0

assert LAMBDA != Z(1)
assert LAMBDA^3 == Z(1)
assert LAMBDA^2 + LAMBDA + 1 == 0

assert Integer(LAMBDA)*G == C(BETA*G[0], G[1])
