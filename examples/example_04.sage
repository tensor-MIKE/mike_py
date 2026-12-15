# Example 4
# the curve E_0' : y^2 = x^3 - x over F_47 is isomorphic to the Montgomery curve
# E_M : y^2 = x^3 + M x^2 + x with M = 34, by psi : (x, y) -> (27x + 20, 15y).

p = 47
F = GF(p)

E0p = EllipticCurve(F, [0, 0, 0, -1, 0])    # y^2 = x^3 - x
M = 34
EM = EllipticCurve(F, [0, M, 0, 1, 0])      # y^2 = x^3 + 34x^2 + x

# sage can also tell us very quickly if these curves are isomorphic
print(f"E0p is isomorphic to EM: {E0p.is_isomorphic(EM)}")

# another tool that we can use is the j-invariant
assert E0p.j_invariant() == EM.j_invariant()

# now lets check the isomorphism given in the paper
def psi(P):
    if P.is_zero():
        return EM(0)
    x, y = P.xy()
    return EM(27*x + 20, 15*y)              

# psi maps every point of E_0'(F_p) to E_M, and is a bijection ...
image_psi = [psi(P) for P in E0p.points()]
assert len(set(image_psi)) == E0p.order() == EM.order()

# ... and a group homomorphism
for P in E0p.points():
    for Q in E0p.points():
        assert psi(P + Q) == psi(P) + psi(Q)
print("psi : E_0' -> E_34 is an isomorphism over F_47")

# where does it come from? psi sends the 2-torsion point (1, 0) to (0, 0),
# which is how we shift a root of x^3 - x to 0 to get a Montgomery curve
assert psi(E0p(1, 0)) == EM(0, 0)

# the above doesn't yet tell us the curves are isomorphic per se
# a reader familiar with Silverman , however, will recognize that
# psi fits the shape of a general isomorphism of elliptic curves

