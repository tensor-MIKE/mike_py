# Wrappers that follow the paper's notation, for the MIKE examples:
#
#   1D: key generation
#     frob(P), iota(P), omega(P)         π, ι : (x, y) -> (-x, iy) and ω = (1 + π)/2
#     to_montgomery(E0p)                 the isomorphism ψ : E_0' -> E_103 (for p = 127)
#     two_isogeny(E, T)                  the 2-isogeny with kernel <T>, by the Renes formula
#     isogeny_chain(E, K, e)             the 2^e-isogeny with kernel <K>, as e 2-isogenies
#
#   from kernels to modules
#     R_prime(p)                         the ring R' = Z[ω], with ω = (1 + sqrt(-p))/2
#     mike_module(x, e, omega)           the generators m_1, ..., m_4 of the MIKE module M_A
#     show_R(r), show_module(M)          print elements and modules as a + bω, as in the paper
#     act(r, P), act_m(m, K)             r in R' acting on P, and m in R'^2 acting on K = (P, Q)
#     module_kernel_generators(P0, Q0, x) K_1 = (K_A, ι K_A) and K_2 = ω(K_1)
#
#   4D: shared secret
#     kernel_points_4d(P, Q, x)          the points T_3, T_4 in E_B^2
#     theta_null_point(EB, P, Q, x, e)   the codomain of F_A : W(E_B)^2 -> X_AB, using mike_py
#     relative_invariants(t)             I_0, ..., I_9 of a theta null point
#     normalised_invariants(I)           I_k' = I_k / I_0
#     absolute_invariants(I')            J_2, J_3, J_4, J_5
#
# Load from the examples/ folder with   load("helpers/wrappers.sage")

import sys
sys.path.insert(0, "..")
from gluing.mike_gluing import gluing_isogeny
from dim_four.isogeny_chain import dim_four_isogeny_chain


# ---------------------------------------------------------------------------
# 1D: key generation
# ---------------------------------------------------------------------------

def frob(P):
    """π : (x, y) -> (x^p, y^p). On E_0' this is an endomorphism, acting as sqrt(-p)."""
    if P.is_zero():
        return P
    p = P.curve().base_ring().characteristic()
    x, y = P.xy()
    return P.curve()(x^p, y^p)


def iota(P):
    """ι : (x, y) -> (-x, iy) on E_0' : y^2 = x^3 - x."""
    if P.is_zero():
        return P
    i = P.curve().base_ring().gen()
    x, y = P.xy()
    return P.curve()(-x, i*y)


def omega(P):
    """ω = (1 + π)/2 on E_0': pick R with 2R = P, then ω(P) = R + π(R) (see example 10)."""
    R = P.division_points(2)[0]
    return R + frob(R)


def to_montgomery(E0p):
    """The isomorphism ψ : E_0' -> E_103, (x, y) -> ((x + 1)/16, y/64) for p = 127,
    as in example 16. Here s = 16 is a square root of 2, 64^2 = s^3, and A = -3/s = 103.
    It sends (1, 0) to (1/8, 0), so that kernel points are not above (0, 0).
    Returns (E_103, ψ)."""
    F2 = E0p.base_ring()
    s, t = F2(16), F2(64)
    assert s^2 == 2 and t^2 == s^3
    EA = EllipticCurve(F2, [0, -3/s, 0, 1, 0])
    def psi(P):
        if P.is_zero():
            return EA(0)
        return EA((P[0] + 1)/s, P[1]/t)
    return EA, psi


def two_isogeny(E, T):
    """The 2-isogeny E_A -> E_A' with kernel <T>, T = (alpha, 0), alpha != 0, by the
    Renes formula (example 8):  A' = 2(1 - 2 alpha^2),  f(x) = x (x alpha - 1)/(x - alpha).
    We only use x-coordinates, so the image of a point is only defined up to sign.
    Returns (E_A', φ)."""
    alpha = T[0]
    assert T[1] == 0 and alpha != 0
    Ep = EllipticCurve(E.base_ring(), [0, 2*(1 - 2*alpha^2), 0, 1, 0])
    def φ(P):
        if P.is_zero() or P[0] == alpha:     # the kernel maps to zero
            return Ep(0)
        x = P[0]
        return Ep.lift_x(x * (x*alpha - 1) / (x - alpha))
    return Ep, φ


def isogeny_chain(E, K, e):
    """The 2^e-isogeny with kernel <K>, as a chain of e 2-isogenies.
    Returns the list of curves E -> E_1 -> ... -> E_e."""
    curves = [E]
    for step in range(1, e + 1):
        T = 2^(e - step) * K                 # the point of order 2 in <K>
        E, φ = two_isogeny(E, T)
        K = φ(K)
        curves.append(E)
    return curves


# ---------------------------------------------------------------------------
# From kernels to modules
# ---------------------------------------------------------------------------

def R_prime(p):
    """The ring R' = Z[ω] with ω = (1 + sqrt(-p))/2, inside Q(sqrt(-p)). Returns ω."""
    K.<sqrt_mp> = QuadraticField(-p)
    return (1 + sqrt_mp)/2


def mike_module(x, e, omega):
    """The generators of the MIKE module M_A of the core translation lemma:
        m_1 = (2^e, 0), m_2 = (0, 2^e), m_3 = (α, β), m_4 = (-conj(β), conj(α)),
    with α = -1 + ω and β = x - x ω."""
    R = omega.parent()
    alpha = -1 + omega
    beta = x - x*omega
    return [(R(2^e), R(0)),
            (R(0), R(2^e)),
            (alpha, beta),
            (-beta.conjugate(), alpha.conjugate())]


def in_omega(r):
    """Write r in R' as a + bω: returns (a, b)."""
    c0, c1 = r.list()                        # r = c0 + c1 sqrt(-p) = (c0 - c1) + (2 c1) ω
    return ZZ(c0 - c1), ZZ(2*c1)


def show_R(r):
    """r in R' as a string 'a + bω', as in the paper, e.g. -1 + ω or 3 - 3ω."""
    a, b = in_omega(r)
    if b == 0:
        return f"{a}"
    b_str = {1: "ω", -1: "-ω"}.get(b, f"{b}ω")
    if a == 0:
        return b_str
    return f"{a} + {b_str}".replace("+ -", "- ")


def show_module(M):
    """The generators of a module M in R'^2, written with ω."""
    return ", ".join(f"({show_R(r1)}, {show_R(r2)})" for r1, r2 in M)


def act(r, P):
    """r = a + bω in R' acts on P in E_0' as [a]P + [b]ω(P)."""
    a, b = in_omega(r)
    if b == 0:
        return a*P
    return a*P + b*omega(P)


def act_m(m, K):
    """m = (r_1, r_2) in R'^2 acts on K = (P, Q) in E_0'^2 as r_1(P) + r_2(Q)."""
    r1, r2 = m
    P, Q = K
    return act(r1, P) + act(r2, Q)


def module_kernel_generators(P0, Q0, x):
    """K_1 = (K_A, ι(K_A)) and K_2 = ω(K_1), with K_A = P_0 + [x]Q_0:
    the generators of E_0'^2[M_A] from the core translation lemma."""
    KA = P0 + x*Q0
    K1 = (KA, iota(KA))
    K2 = (omega(K1[0]), omega(K1[1]))
    return K1, K2


# ---------------------------------------------------------------------------
# 4D: shared secret
# ---------------------------------------------------------------------------

def kernel_points_4d(P, Q, x):
    """The points T_3, T_4 in E_B^2, for a basis (P, Q) of E_B[2^(e+2)]:
        T_3 = (-[(1 + x)/2] P,  [(1 - x)/2] P),
        T_4 = ( [(1 + x)/2] Q, -[(1 - x)/2] Q)."""
    a = (1 + x) // 2
    b = (1 - x) // 2
    T3 = (-a*P, b*P)
    T4 = (a*Q, -b*Q)
    return T3, T4


def theta_null_point(EB, P, Q, x, e):
    """The theta null point t of the codomain X_AB of F_A : W(E_B)^2 -> X_AB, computed
    with mike_py, normalised so that its first coordinate is 1.
    (P, Q) is a basis of E_B[2^(e+2)], with [2^(e+1)]Q = (0, 0), and x is the secret.

    mike_py first glues W(E_B)^2 to a theta model (using smaller multiples of the basis
    and of T_3, T_4), and then computes the remaining e - 3 steps of (2,2,2,2)-isogenies
    with kernel generated by T_3, T_4. This is mike_py's Mike.shared_secret, written
    in the paper's notation."""
    T3, T4 = kernel_points_4d(P, Q, x)
    c = 2^(e - 3)
    gluing_basis = [(c*T4[0], c*T4[1]),
                    (c*T3[0], c*T3[1]),
                    (c*(T4[0] + T3[0]), c*(T4[1] + T3[1]))]
    diag_basis = [2^(e - 2)*Q, 2^(e - 2)*P]
    scholten_basis = [2^(e - 1)*P, 2^(e - 1)*Q]

    domain, chain_kernel = gluing_isogeny(EB, (scholten_basis, diag_basis, gluing_basis),
                                          [list(T4), list(T3)])
    codomain = dim_four_isogeny_chain(domain, chain_kernel, e - 3)
    t = codomain.null_point().coords
    return [a / t[0] for a in t]


def relative_invariants(t):
    """The relative MIKE invariants I_0, ..., I_9 of t = (a_0 : ... : a_15)."""
    a = t
    return [(a[0] + a[6] + a[9] + a[15])^2,
            (a[0] - a[6] + a[9] - a[15])^2,
            (a[0] + a[6] - a[9] - a[15])^2,
            (a[0] - a[6] - a[9] + a[15])^2,
            4*(a[2] + a[11])^2,
            4*(a[2] - a[11])^2,
            4*(a[1] + a[7])^2,
            4*(a[1] - a[7])^2,
            4*(a[3] + a[5])^2,
            4*(a[3] - a[5])^2]


def normalised_invariants(I):
    """I_k' = I_k / I_0 for k = 1, ..., 9."""
    return [Ik / I[0] for Ik in I[1:]]


def absolute_invariants(In):
    """J_2, J_3, J_4, J_5, with J_n the sum of the n-th powers of the I_k'."""
    return [sum(Ik^n for Ik in In) for n in [2, 3, 4, 5]]
