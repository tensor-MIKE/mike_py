# Example 15
# two abelian surfaces over F_p with rational group structure Z_{p+1} x Z_{p+1}:
#   - the Weil restriction W(E_A) of E_A : y^2 = x^3 + A x^2 + x with A in F_{p^2} \ F_p,
#   - the Jacobian J of H : y^2 = 312x^6 + 58x^4 + 58x^2 + 312 over F_419 (example 12).
#
# For W(E_A) the paper keeps A general; we take the curve E_{199} over F_419.
# Run from the examples/ folder.

load("helpers/2d_group_structure.sage")

print("\nthere is not much to show in this example...")
print("\nwe can take a random point on E_A and map it to W(EA)")

# first the Weil restriction W(E_A)
p = 419
R.<x> = GF(p)[]
F2.<i> = GF(p^2, modulus=[1, 0, 1])

A = 199
EA = EllipticCurve(F2, [0, A, 0, 1, 0])
A0 = 199
A1 = 0

# write x = x0 + x1*i and y = y0 + y1*i, and split y^2 = x^3 + A x^2 + x into a
# real and an imaginary part. The F_p-points of W(E_A) are the points
# (x0, x1, y0, y1) in F_p^4 on both equations
#   W_re : y0^2 - y1^2 = x0^3 - 3 x0 x1^2 + A0 (x0^2 - x1^2) + x0 - 2 A1 x0 x1
#   W_im : 2 y0 y1     = 3 x0^2 x1 - x1^3 + 2 A0 x0 x1 + A1 (x0^2 - x1^2) + x1
def W_re(x0, x1, y0, y1):
    return y0^2 - y1^2 - (x0^3 - 3*x0*x1^2 + A0*(x0^2 - x1^2) + x0 - 2*A1*x0*x1)

def W_im(x0, x1, y0, y1):
    return 2*y0*y1 - (3*x0^2*x1 - x1^3 + 2*A0*x0*x1 + A1*(x0^2 - x1^2) + x1)

# every point P = (x0 + x1*i, y0 + y1*i) of E_A(F_p^2) gives such a point
P = EA.random_point()
while P.is_zero():                           # the point at infinity has no coordinates
    P = EA.random_point()
x0, x1 = list(P[0])
y0, y1 = list(P[1])
print(f"    the random point on E_A is {P = } ")
print(f"    gets mapped on W(E_A) to W(P) = {(x0, x1, y0, y1)}")
print(f"    and satisfies")
print(f"        W_re(x0, x1, y0, y1) == 0: {W_re(x0, x1, y0, y1) == 0}")
print(f"        W_im(x0, x1, y0, y1) == 0: {W_im(x0, x1, y0, y1) == 0}")

# lets check this for all points on EA
for P in EA.points():
    if P.is_zero():
        continue
    x0, x1 = list(P[0])
    y0, y1 = list(P[1])
    assert W_re(x0, x1, y0, y1) == 0 and W_im(x0, x1, y0, y1) == 0

# and the other way around, so W(E_A)(F_p) is the group E_A(F_p^2)
# .invariants() tells us the group structure Z_N x Z_M
print(f"\nW(E_A)(Fp) = E_A(Fp^2) has group structure {EA.abelian_group().short_name()}")

# compare with the paper: W(E_A)(F_p) = Z_{p+1} x Z_{p+1}
assert EA.abelian_group().invariants() == (p + 1, p + 1)

# then the Jacobian J of H over F_419
H = HyperellipticCurve(312*x^6 + 58*x^4 + 58*x^2 + 312)
J = H.jacobian()

print(f"and we find that J(Fp) has group structure {J.abelian_group().short_name()}")
assert J.abelian_group().invariants() == (p + 1, p + 1)
