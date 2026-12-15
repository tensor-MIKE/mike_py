# Example 9
# the ideal a = (5, sqrt(-p) - 1) in R = Z[sqrt(-p)] acting on E_0 : y^2 = x^3 + x
# over F_p with p = 419, where sqrt(-p) acts as Frobenius π. Then
#   E_0[a] = E_0[5] ∩ E_0[π - 1] = < (349, 133) >,
# and the isogeny with this kernel is the one from example 7, so a * E_0 = E_199.

p = 419
F = GF(p)
F2.<i> = GF(p^2, modulus=[1, 0, 1])

E0 = EllipticCurve(F2, [0, 0, 0, 1, 0])      # y^2 = x^3 + x

def frob(P):                                 # π, which is how sqrt(-p) acts on E0
    if P.is_zero():
        return P
    x, y = P.xy()
    return E0(x^p, y^p)

# first all points of E0[5]: the points P with 5P = 0
# since 5 divides p + 1 = 420, they are all defined over F_p^2
E05 = E0(0).division_points(5)
print(f"\nE0[5] has {len(E05)} points over F_p^2")
assert len(E05) == 25

# the element 5 of the ideal a kills E0[5], 
# the element sqrt(-p) - 1 kills E0[π - 1],
# so E0[a] are the points in E0[5] such that pi(P) = P
E0a = [P for P in E05 if frob(P) == P]
print(f"of these, {len(E0a)} overlap with E0[π - 1], e.g. are defined over Fp:")
print(f"    E0[a] = {E0a}")

# compare with the paper: E_0[a] = { O, (349, 133), (185, 346), (185, 73), (349, 286) }
assert set(E0a) == {E0(0), E0(349, 133), E0(185, 346), E0(185, 73), E0(349, 286)}

# so E0[a] = <K> with K = (349, 133), the kernel from example 7.
# The isogeny is defined over F_p, so lets ask Sage for it over F_p
E0 = EllipticCurve(F, [0, 0, 0, 1, 0])
K = E0(349, 133)
φ = E0.isogeny(K, model='montgomery')
print(f"\nthe isogeny with kernel <{K}> is φ:")
print(f"    domain:   {φ.domain()},\n    codomain: {φ.codomain()}")
E199 = EllipticCurve(F, [0, 199, 0, 1, 0])
assert φ.codomain() == E199
print("so a * E_0 = E_199")
