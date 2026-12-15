# Example 11
# the vertical ideal f = (2, sqrt(-p) - 1) acting on E_0 : y^2 = x^3 + x over F_p:
#   E_0[f] = E_0[2] ∩ E_0(F_p) = { (0, 0), O },
# and the isogeny with this kernel is E_0 -> E_0' : y^2 = x^3 - x, so E_0' = f * E_0.
# There is no ideal that brings us back down from E_0' to E_0.
#
# The paper keeps p general; we take p = 419, as in example 9.

p = 419
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

E0  = EllipticCurve(F2, [0, 0, 0,  1, 0])    # y^2 = x^3 + x
E0p = EllipticCurve(F2, [0, 0, 0, -1, 0])    # y^2 = x^3 - x

def frob(P):                                 # π, i.e. sqrt(-p)
    if P.is_zero():
        return P
    x, y = P.xy()
    return P.curve()(x^p, y^p)

# E0[f]: the points of E0[2] with π(P) = P
E02 = E0(0).division_points(2)
E0f = [T for T in E02 if frob(T) == T]
print(f"\nE0[2] = {E02}")
print(f"E0[f] = {E0f}")

# compare with the paper: E_0[f] = { (0, 0), O }
assert set(E0f) == {E0(0), E0(0, 0)}

# the isogeny with kernel <(0, 0)> is defined over F_p.
# Over F_p^2, E0 and E0' are isomorphic anyway (example 6), so we check this over F_p
E0  = EllipticCurve(F, [0, 0, 0,  1, 0])
E0p = EllipticCurve(F, [0, 0, 0, -1, 0])
φ = E0.isogeny(E0(0, 0))
print(f"\nthe isogeny with kernel <(0, 0)> is φ:")
print(f"    domain:   {φ.domain()},\n    codomain: {φ.codomain()}")
print(f"    this codomain is isomorphic to E0': {φ.codomain().is_isomorphic(E0p)}")
print("    so f * E_0 = E_0'")

# we take an isomorphism and adjust φ accordingly
Em = φ.codomain()
α = Em.isomorphisms(E0p)[0]
φ = α * φ 

print("\nthe action of f changes the Fp-structure of the curve")
print(f"    E0(Fp)  = {E0.abelian_group().short_name()}")
print(f"    E0'(Fp) = {E0p.abelian_group().short_name()}")

# going down again? On E0', all of E0'[2] is defined over F_p (example 10),
# so all of E0'[2] is killed by π - 1, and E0'[f] = E0'[2]
print(f"\nhow does f act on E0'?")
E0p2 = E0p(0).division_points(2)
print(f"    E0'[2] is all defined over F_p: {len(E0p2) == 4}")
print("    so E0'[f] = E0'[2] ∩ E0'(Fp) = E0'[2]")
print("    then, f acts as [2] : E0' -> E0', giving f * E_0' = E_0'")

# the way back down is the dual isogeny of φ, whose kernel has only 2 points
print(f"\nby duality, there is a dual ψ of φ that goes E0' → E0")
ψ = φ.dual()
print(f"    ψ has degree {ψ.degree()}, e.g. a 2-isogeny")
assert ψ.codomain().is_isomorphic(E0)
assert ψ.degree() == 2
print(f"    but ker(ψ) = {[P for P in ψ.kernel_subgroup()]} is not defined by an ideal")
