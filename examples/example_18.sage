# Example 18
# Scholten's construction W'(E_A) for E_A : y^2 = x^3 + (45 + 96i) x^2 + x over F_{127^2},
# using the simple version of Scholten's theorem:
#   take a nonzero root r_1 of x^3 + A x^2 + x, a point P with [2]P = (r_1, 0),
#   and r_2 = x_P - r_1. With N(a + bi) = a^2 + b^2,
#     λ = (N(r_2) + N(r_1) + 1)/2,  μ = (N(r_2) - N(r_1) + 1)/2,  ν = λμ / N(r_2),
#   and W'(E_A) is the Jacobian of C : y^2 = x (x - 1)(x - λ)(x - μ)(x - ν).
#
# Run from the examples/ folder.

load("helpers/2d_group_structure.sage")

p = 127
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

A = 45 + 96*i
EA = EllipticCurve(F2, [0, A, 0, 1, 0])

def N(z):                                    # the norm F_p^2 -> F_p, a + bi -> a^2 + b^2
    a, b = list(z)
    return F(a^2 + b^2)

# the conditions of the theorem: j(E_A) not in F_p, and E_A[4] defined over F_p^2
print(f"\nwe take E_A with {A = }")
print(f"    j(E_A) = {EA.j_invariant()} is not in F_p")
assert EA.j_invariant() not in F

# E_A[4] is defined over F_p^2 when E_A(F_p^2) contains Z_4 x Z_4
print(f"    E_A(F_p^2) has group structure {EA.abelian_group().invariants()}, so E_A[4] is defined over F_p^2")
assert EA.abelian_group().torsion_subgroup(4).invariants() == (4, 4)

# a nonzero root r1 of x^3 + A x^2 + x, i.e. (r1, 0) is a point of order 2
r1 = 54 + 123*i                              # as given in the paper
assert r1^3 + A*r1^2 + r1 == 0
print(f"\n{r1 = }")

# a point P with 2P = (r1, 0); .division_points(2) gives all of them
print(f"the points P with 2P = (r1, 0) are")
for P in EA(r1, 0).division_points(2):
    print(f"    {P}")

P = EA(1 + 48*i, 95 + 32*i)                  # as given in the paper
assert P in EA(r1, 0).division_points(2)
print(f"we take {P = }")

r2 = P[0] - r1
print(f"{r2 = }")
print(f"    N(r1) = {N(r1)}, N(r2) = {N(r2)}")
# compare with the paper: r_2 = 74 + 52i, N(r_1) = 11 and N(r_2) = 52
assert r2 == 74 + 52*i
assert N(r1) == 11 and N(r2) == 52

# then the values we need
lam = (N(r2) + N(r1) + 1)/2
mu  = (N(r2) - N(r1) + 1)/2
nu  = lam*mu / N(r2)
print(f"\n    λ = {lam}, μ = {mu}, ν = {nu}")
# compare with the paper: λ = 32, μ = 21, ν = 52
assert (lam, mu, nu) == (32, 21, 52)

R.<x> = F[]
f = x * (x - 1) * (x - lam) * (x - mu) * (x - nu)
C = HyperellipticCurve(f)
print(f"\nW'(E_A) is the Jacobian of C : y^2 = x * (x - 1) * (x - {lam}) * (x - {mu}) * (x - {nu})")
print(f"                                   = {f}")
# compare with the paper: C : y^2 = x^5 + 21x^4 + 104x^3 + 109x^2 + 19x
assert f == x^5 + 21*x^4 + 104*x^3 + 109*x^2 + 19*x

# its group structure over F_p, with our own function from helpers/2d_group_structure.sage
J = C.jacobian()
print(f"we get the group structure J_C(F_p) = {J.abelian_group().short_name()}")
# compare with the paper: J_C(F_p) = Z_{(p+1)/2}^2 x Z_2^2
assert J.abelian_group().invariants() == (2, 2, (p + 1)/2, (p + 1)/2)
