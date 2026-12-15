# Example 2 
# the Frobenius map pi : (x, y) -> (x^p, y^p) on E : y^2 = x^3 + A x^2 + x over F_p.
#   - pi acts trivially exactly on the points of E(F_p),
#   - pi^k acts trivially exactly on the points of E(F_{p^k}), i.e. ker(pi^k - 1) = E(F_{p^k}).
#
# The paper keeps p and A general; we take p = 47 and A = 6.

p = 47
A = 6
E = EllipticCurve(GF(p), [0, A, 0, 1, 0])   # y^2 = x^3 + 6x^2 + x

def frob(P):
    if P.is_zero():
        return P
    x, y = P.xy()
    return E(x^p, y^p)

for P in E.points():
    assert frob(P) == P

order_E_Fp = E.order()

# lets see over a field extension
F2 = GF(p^2)
E = E.change_ring(F2)

# frob(P) = P exactly for the points of E2(F_p)
fixed_by_pi = [P for P in E.points() if frob(P) == P]
assert len(fixed_by_pi) == order_E_Fp
assert all(P[0] in GF(p) and P[1] in GF(p) for P in fixed_by_pi)
print(f"pi fixes exactly E(F_p) from the points of E(F_p^2): ")

# pi^2 fixes all points of E(F_{p^2}) ...
assert all(frob(frob(P)) == P for P in E.points())
print("pi^2 fixes all of E(F_p^2)")

# ... but not the points of E(F_{p^4}) that are not in E(F_{p^2})
E = E.change_ring(GF(p^4))
P = E.random_point()

# this could fail if by really really bad luck you get a random point in E(Fp2)
assert frob(frob(P)) != P and frob(frob(frob(frob(P)))) == P
print(f"a random point {P} of E(F_p^4) is not fixed by pi^2, but it is fixed by pi^4")
