# Example 5
# quadratic twists E_A : y^2 = x^3 + A x^2 + x and E_{-A} : y^2 = x^3 - A x^2 + x
# over F_p with p = 3 mod 4. Writing F_{p^2} = F_p(i), they are isomorphic by
#   psi : E_A -> E_{-A},  (x, y) -> (-x, i y),
# but psi is not defined over F_p.
#
# The paper keeps p and A general; we take p = 47 and some random A

p = 47
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

print("\nwe try for a few random Montgomery curves")
for _ in range(5):
    A = F.random_element()
    if A^2 == 4:            # this is the exception: E_2 and E_-2 are singular curves
        continue

    print(f"    {A = }")
    EA  = EllipticCurve(F, [0,  A, 0, 1, 0])
    EAm = EllipticCurve(F, [0, -A, 0, 1, 0])

    print(f"    EA and EAm are isomorphic over Fp: {EA.is_isomorphic(EAm)}")

    #now we base change, see if they are isomorphic over Fp2
    EA = EA.change_ring(F2)
    EAm = EAm.change_ring(F2)
    print(f"    EA and EAm are isomorphic over Fp2: {EA.is_isomorphic(EAm)}\n")

# now lets take a specific A and show the isomorphism
while true:
    A = F.random_element()
    if A^2 == 4 or A == 0:            # this is the exception: E_2 and E_-2 are singular curves
        continue
    break

print(f"for {A = }, we try the isomorphism ψ : (x, y) --> (-x, iy)")

EA  = EllipticCurve(F2, [0,  A, 0, 1, 0])
EAm = EllipticCurve(F2, [0, -A, 0, 1, 0])

def psi(P):
    if P.is_zero():
        return EAm(0)
    x, y = P.xy()
    return EAm(-x, i*y)

# psi is an isomorphism over F_{p^2}
for _ in range(100):
    P, Q = EA.random_point(), EA.random_point()
    assert psi(P + Q) == psi(P) + psi(Q)
assert EA.is_isomorphic(EAm)
print("psi : E_A -> E_{-A} is an isomorphism over F_p^2")

# note that psi sends points from EA over F_p to points 
# on EAm that are not over F_p, so it is not an Fp-isomorphism
P = EllipticCurve(F, [0,  A, 0, 1, 0]).random_point()
while P.is_zero() or P[1] == 0:
    P = EllipticCurve(F, [0,  A, 0, 1, 0]).random_point()

print(f"the image of {P = } is ψ(P) = {psi(P)}, not over Fp!")
