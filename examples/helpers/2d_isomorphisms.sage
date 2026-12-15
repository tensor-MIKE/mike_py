# Isomorphisms of genus-2 curves C : y^2 = f(x) over F_p:
#
#   find_isomorphism(C1, C2)     an explicit F_p-isomorphism C1 -> C2
#
# Load from the examples/ folder with   load("helpers/2d_isomorphisms.sage")


def weierstrass_points(f):
    """The roots of f in P^1(F_p), as vectors (x : 1), plus (1 : 0) when deg f = 5."""
    F = f.base_ring()
    pts = [vector(F, [r, 1]) for r, _ in f.roots()]
    if f.degree() == 5:
        pts.append(vector(F, [1, 0]))
    return pts


def moebius_through(src, dst):
    """The 2x2 matrix M with M * src[k] ~ dst[k] for three points of P^1."""
    def frame(v1, v2, v3):
        # A with A(1:0) ~ v1, A(0:1) ~ v2 and A(1:1) ~ v3
        l1, l2 = matrix([v1, v2]).transpose().solve_right(v3)
        return matrix([l1*v1, l2*v2]).transpose()
    return frame(*dst) * frame(*src).inverse()


def find_isomorphism(C1, C2):
    """An explicit F_p-isomorphism C1 -> C2, as (M, e) meaning
        (x, y) -> ( (a x + b)/(c x + d),  e * y / (c x + d)^3 ),   M = [[a, b], [c, d]].
    Assumes all six Weierstrass points of C1 are F_p-rational, and returns None
    if there is no isomorphism."""
    f1, _ = C1.hyperelliptic_polynomials()
    f2, _ = C2.hyperelliptic_polynomials()
    x = f1.parent().gen()
    W1, W2 = weierstrass_points(f1), weierstrass_points(f2)
    if len(W1) != 6 or len(W2) != 6:
        raise ValueError("not all Weierstrass points are F_p-rational")

    # an isomorphism must map Weierstrass points to Weierstrass points, and
    # a Moebius map is fixed by the images of three points
    for k1, k2, k3 in Arrangements(range(6), 3):
        M = moebius_through(W1[:3], [W2[k1], W2[k2], W2[k3]])
        (a, b), (c, d) = M.rows()
        # f2 at (a x + b)/(c x + d), times (c x + d)^6, must be e^2 * f1(x)
        g = sum(f2[k] * (a*x + b)^k * (c*x + d)^(6 - k) for k in range(7))
        kappa = g.leading_coefficient() / f1.leading_coefficient()
        if g == kappa * f1 and kappa.is_square():
            return M, kappa.sqrt()
    return None
