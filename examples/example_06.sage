# Example 6
#   - E_0 : y^2 = x^3 + x is its own quadratic twist, because of the extra
#     automorphism iota : (x, y) -> (-x, i y); the same holds for E_0' : y^2 = x^3 - x.
#   - E_0 and E_0' are not isomorphic over F_p: E_0(F_p) = Z_{p+1} has one point of
#     order 2, E_0'(F_p) = Z_{(p+1)/2} x Z_2 has three.
#   - E_0 and E_0' are isomorphic over F_{p^2}: E_0' is a twist of E_0, but not a
#     quadratic twist.
#
# The paper keeps p general (p = 3 mod 4); we take p = 47.

p = 47
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

E0  = EllipticCurve(F, [0, 0, 0,  1, 0])   # y^2 = x^3 + x
E0p = EllipticCurve(F, [0, 0, 0, -1, 0])   # y^2 = x^3 - x

# iota is an automorphism of E_0 that is only defined over F_{p^2}!
E0_2 = E0.change_ring(F2)
def iota(P):
    if P.is_zero():
        return P
    x, y = P.xy()
    return E0_2(-x, i*y)

print(f"\nOn E0, we have the automorphism ι :(x, y) -> (-x, iy) with ι² = [-1]")
P = E0_2.random_point()
print(f"On a random point {P = },\nwe get ι(ι(P)) = {iota(iota(P))} = [-1]P\n")

for _ in range(100):
    P, Q = E0_2.random_point(), E0_2.random_point()
    assert iota(P + Q) == iota(P) + iota(Q)
assert iota(iota(P)) == -P                  # iota acts as i, with i^2 = -1

# so E_0 and E_0' are their own quadratic twists
print(f"E_0  is its own quadratic twist: {E0.quadratic_twist().is_isomorphic(E0)}")
print(f"E_0' is its own quadratic twist: {E0p.quadratic_twist().is_isomorphic(E0p)}")
print(f"E_0 and E_0p are isomorphic over Fp: {E0.is_isomorphic(E0p)}\n")

# we can easily see that they can't be isomorphic, E0p has more points of order 2!
E02 = [P for P in E0.points() if P.order() == 2]
E0p2 = [P for P in E0p.points() if P.order() == 2]
print(f"E0 has {len(E02)} point of order 2: {E02}")
print(f"E0' has {len(E0p2)} point of order 2: {E0p2}")
print("so they cannot be isomorphic over Fp\n")

print("lets see if they are isomorphic over Fp2:")
E0 = E0.change_ring(F2)
E0p = E0p.change_ring(F2)

print(f"    E0 and E0' are isomorphic over Fp2: {E0.is_isomorphic(E0p)}")

# over F_{p^2} they are isomorphic by (x, y) -> (i x, b y) with b^2 = -i:
# b is a primitive 8th root of unity, so this is not a quadratic twist
b = 27*i + 20
assert b^2 == -i

def psi(P):
    if P.is_zero():
        return E0p(0)
    x, y = P.xy()
    return E0p(i*x, b*y)

for _ in range(100):
    P, Q = E0.random_point(), E0.random_point()
    assert psi(P + Q) == psi(P) + psi(Q)

print("    ψ is an isomorphism over F_p^2")
print("    ψ : E_0 -> E_0', (x, y) -> (i x, (27*i + 20)*y) with (27*i + 20)^2 = -i\n")
print("    however, they are not quadratic twists of each other!")
