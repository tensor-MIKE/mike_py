# Example 10
# on E_0' : y^2 = x^3 - x over F_p, all of E_0'[2] is F_p-rational. So π - 1 and
# π + 1 kill E_0'[2], hence factor through [2], and ω = (1 + π)/2 is an
# endomorphism of E_0'. The ring R' = Z[(1 + sqrt(-p))/2] orients E_0'.
#
# The paper keeps p general; we take p = 127, as in the later examples.

p = 127
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

E0p = EllipticCurve(F, [0, 0, 0, -1, 0])     # y^2 = x^3 - x
E2p = EllipticCurve(F2, [0, 0, 0, -1, 0])    # y^2 = x^3 - x

def frob(P):                                 # π, i.e. sqrt(-p)
    if P.is_zero():
        return P
    x, y = P.xy()
    return P.curve()(x^p, y^p)

# the points of order 2 are (0, 0), (1, 0) and (-1, 0), all over F_p
E0p2 = E0p(0).division_points(2)
print(f"\nE0'[2] = {E0p2}")

print(f"\nwhat is the action of π - 1 and π + 1 on E0'[2]?")
print(f"    π - 1 on E0'[2]: {[frob(P) - P for P in E0p2]}")
print(f"    π + 1 on E0'[2]: {[frob(P) + P for P in E0p2]}")

print("\nwe can define ω = (1 + π)/2 by taking preimage")
# so we can define ω = (1 + π)/2: to apply it to P, pick R with 2R = P and
# compute R + π(R). This does not depend on the choice of R:
# another choice is R + T with T in E0'[2], and (1 + π)(T) = 0
def omega(P):
    R = P.division_points(2)[0]
    return R + frob(R)

# lets see this on a random point, we may sometimes need to go to Fp2 to find
# the preimage, although more advanced methods exist to avoid this
P = E0p.random_point()
P = E2p(P)
print(f"we halve a random point {P = }")
print("each of the four choices of preimage R with [2]R = P gives the same [ω](P) = R + π(R):")
for R in P.division_points(2):
    print(f"    R = {R},   R + π(R) = {R + frob(R)}")

for _ in range(20):
    P = E2p(E0p.random_point())     # random Fp-point on E(Fp2)
    assert len({R + frob(R) for R in P.division_points(2)}) == 1


# in contrast, on E0 : y^2 = x^3 + x the point (i, 0) has π(i, 0) = (-i, 0),
# so π + 1 does not kill E0[2], and halving gives different answers
E0 = EllipticCurve(F, [0, 0, 0, 1, 0])
E02 = E0(0).division_points(2)
E2 = EllipticCurve(F2, [0, 0, 0, 1, 0])

print("\nthe situation is different on E0:")
print(f"    E0[2] = {E02}")


P = E2(2*E0.random_point())
print(f"\nwe halve a random point {P = }")
print("now the four choices of R do not all give the same R + π(R):")
for R in P.division_points(2):
    print(f"    R = {R},   R + π(R) = {R + frob(R)}")
assert len({R + frob(R) for R in P.division_points(2)}) > 1
print("so on E0, (1 + π)/2 is not well defined")
