# Example 17
# Scholten's construction. For E_A : y^2 = x^3 + A x^2 + x with j(E_A) not in F_p and
# E_A[2] in E_A(F_{p^2}), represent W(E_A) as E_A x E_A^(p), and take the kernel
#   G = { (P, π(P)) : P in E_A[2] } = W(E_A)(F_p) ∩ W(E_A)[2].
# The (2,2)-isogeny W(E_A) -> J_A has as codomain a Jacobian over F_p with
#   J_A(F_p) = Z_{(p+1)/2}^2 x Z_2^2,   in contrast to   W(E_A)(F_p) = Z_{p+1}^2.
#
# The paper keeps A general; we take p = 127 and A = 45 + 96i, as in example 18.
# Run from the examples/ folder.

load("helpers/2d_isogenies.sage")
load("helpers/2d_group_structure.sage")

p = 127
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])
R.<x> = F2[]

A = 45 + 96*i
EA  = EllipticCurve(F2, [0, A,   0, 1, 0])   # E_A
EAp = EllipticCurve(F2, [0, A^p, 0, 1, 0])   # its conjugate E_A^(p)
print(f"\nwe take E_A with {A = }, and its conjugate E_A^(p) with A^p = {A^p}")
print(f"    j(E_A) = {EA.j_invariant()} is not in F_p")
assert EA.j_invariant() not in F

# the Frobenius π maps E_A to E_A^(p), and E_A^(p) back to E_A
def frob(P):
    if P.curve() == EA:
        other = EAp
    else:
        other = EA
    if P.is_zero():
        return other(0)
    x, y = P.xy()
    return other(x^p, y^p)

# E_A[2] is defined over F_p^2
EA2  = EA(0).division_points(2)
EAp2 = EAp(0).division_points(2)
print(f"    E_A[2] = {EA2}")
assert len(EA2) == 4

# the Frobenius of W(E_A) = E_A x E_A^(p) is (P, Q) -> (π(Q), π(P)), and the
# F_p-rational 2-torsion points are the ones fixed by it
def frob_W(P, Q):
    return (frob(Q), frob(P))

G = [(P, Q) for P in EA2 for Q in EAp2 if frob_W(P, Q) == (P, Q)]
print("\nthe points of W(E_A)[2] defined over F_p:")
for P, Q in G:
    print(f"    ({P}, {Q})")

# compare with the paper: G = { (P, π(P)) : P in E_A[2] }
assert set(G) == {(P, frob(P)) for P in EA2}
print("so G = W(E_A)(F_p) ∩ W(E_A)[2] = { (P, π(P)) : P in E_A[2] }")

# the (2,2)-isogeny W(E_A) = E_A x E_A^(p) -> J_A with kernel G is a gluing, as in example 12
pairs = [(P, Q) for P, Q in G if not P.is_zero()]
C, Φ = glue(EA, EAp, pairs, model="hlp")
assert all(Φ(PQ) == 0 for PQ in G)
print(f"\nJ_A is the Jacobian of C : y^2 = {C.hyperelliptic_polynomials()[0]}")

# C has coefficients in F_p^2, but its absolute invariants lie in F_p:
# so J_A has a model over F_p
invariants = C.absolute_igusa_invariants_kohel()
print(f"    C has absolute invariants {invariants}, all in F_p")
assert all(I in F for I in invariants)

# such a model is the curve that the theorem of example 18 gives
R.<x> = F[]
C_Fp = HyperellipticCurve(x^5 + 21*x^4 + 104*x^3 + 109*x^2 + 19*x)
print(f"    a model over F_p is C' : y^2 = {C_Fp.hyperelliptic_polynomials()[0]}")
assert C_Fp.absolute_igusa_invariants_kohel() == invariants

# now compare the group structures. W(E_A)(F_p) is just E_A(F_p^2)
J = C_Fp.jacobian()
print(f"\nW(E_A)(F_p) = {EA.abelian_group().short_name()}")
print(f"J_A(F_p)    = {J.abelian_group().short_name()}")

# compare with the paper: W(E_A)(F_p) = Z_{p+1}^2 and J_A(F_p) = Z_{(p+1)/2}^2 x Z_2^2
assert sorted(EA.abelian_group().invariants()) == [p + 1, p + 1]
assert J.abelian_group().invariants() == (2, 2, (p + 1)/2, (p + 1)/2)
