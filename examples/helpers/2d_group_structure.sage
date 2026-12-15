# The group structure of J(C)(F_p) for a genus-2 curve C : y^2 = f(x):
#
#   group_structure(C)           the abelian group J(C)(F_p) as invariant factors
#   show_group(invariants)       written as in the paper, e.g. Z_64 x Z_64 x Z_2 x Z_2
#
# Load from the examples/ folder with   load("helpers/2d_group_structure.sage")

from sage.groups.additive_abelian.additive_abelian_wrapper import basis_from_generators


def over_Fp(C):
    """C as a curve over F_p (its equation must have F_p coefficients)."""
    f, h = C.hyperelliptic_polynomials()
    Fp = GF(C.base_ring().characteristic())
    return HyperellipticCurve(f.change_ring(Fp), h.change_ring(Fp))


def random_Fp_point(C, J):
    """A random element of J(C)(F_p): the divisor P + sigma(P), for a random point
    P on C over F_{p^2} and sigma the p-Frobenius."""
    f, _ = C.hyperelliptic_polynomials()
    p = C.base_ring().characteristic()
    F2 = GF(p^2)
    x = polygen(J.base_ring())
    while True:
        xP = F2.random_element()
        if xP^p == xP or not f(xP).is_square():
            continue
        yP = f(xP).sqrt()
        xQ, yQ = xP^p, yP^p
        u = (x - xP) * (x - xQ)
        v = yP + (yQ - yP)/(xQ - xP) * (x - xP)            # the line through P and sigma(P)
        return J([u.change_ring(J.base_ring()), v.change_ring(J.base_ring())])


def group_structure(C):
    """The invariant factors [n1, n2, ...] of J(C)(F_p), sorted so that n1 | n2 | ...
    #J(C)(F_p) comes from the Frobenius polynomial; we then add random points until
    they generate a subgroup of that size."""
    C = over_Fp(C)
    J = C.jacobian()(C.base_ring())
    N = C.frobenius_polynomial()(1)
    gens = []
    while True:
        P = random_Fp_point(C, J)
        gens.append(P)
        basis, orders = basis_from_generators(gens)
        if prod(orders) == N:
            return sorted(AbelianGroup(orders).invariants())


def show_group(invariants):
    """Write invariant factors as in the paper, e.g. [2, 2, 64, 64] -> Z_64 x Z_64 x Z_2 x Z_2."""
    return " x ".join(f"Z_{n}" for n in sorted(invariants, reverse=True))
