# Example 3
# the scalar multiplication map [n] : P -> P + ... + P is an isogeny of degree n^2,
# with kernel E[n]. Over F_q, the points of E[n] usually only all appear over a
# (much!) larger extension F_{q^k}.
#
# The paper keeps E general; we take E_0 : y^2 = x^3 - x over F_47.

p = 47
E = EllipticCurve(GF(p), [0, 0, 0, -1, 0])   # y^2 = x^3 - x

print("\nsmall examples of [n]:")
# [n] as a map (x, y) -> (f(x), y g(x)): f has numerator of degree n^2
for n in [2, 3, 4]:
    f, g = E.multiplication_by_m(n)
    print(f"   [{n}] : x -> {f}")
    assert f.numerator().degree() == n^2
print("we see that [n] is written as polynomials of degree n^2\n")

# the rational part of E[n] is usually smaller than Z_n x Z_n:
print("we compute E[n](Fp) for a few small n")
G = E.abelian_group()
for n in [2, 3, 5, 7, 9, 16, 32]:
    # .torsion_subgroup(n) gives the things of order n
    # .invariants tells us the group structure Z/N x Z/M
    Gn = G.torsion_subgroup(n)

    if len(Gn.invariants()) == 0:
        print(f"   E has no rational [{n:2d}]-torsion") 
    elif len(Gn.invariants()) == 1:
        n1 = Gn.invariants()[0]
        print(f"   rational E[{n:2d}](Fp) is of the form Z_{n1}") 
    else:
        assert len(Gn.invariants()) == 2
        n1, n2 = Gn.invariants()
        print(f"   rational E[{n:2d}](Fp) is of the form Z_{n1} x Z_{n2}") 


# E[n] has n^2 points over the algebraic closure; find the smallest k with
# E[n] inside E(F_p^k), i.e. E(F_p^k) contains Z_n x Z_n
# we check this by computing the group structure of E(F_p^k)
def smallest_k(n):
    k = 1
    while True:
        Fpk = GF(p^k)
        Epk = E.change_ring(Fpk)
        G = Epk.abelian_group()

        # .torsion_subgroup(n) gives the things of order n
        # .invariants tells us the group structure Z/N x Z/M
        Gn = G.torsion_subgroup(n)
        if Gn.invariants() == (n, n):
            return k
        k += 1

print("\nfor different n, the kernel E[n] may live over larger fields")
for n in [2, 3, 5, 7, 9, 16, 32]:
    print(f"   E[{n:2d}] lives over F_p^{smallest_k(n)}")

