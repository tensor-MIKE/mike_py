# Example 1
# an isogeny phi : E -> E' of degree 3 between
#   E  : y^2 = x^3 + x   and   E' : y^2 = x^3 + 5   over F_11.
#
# We don't prove that phi(P) + phi(Q) = phi(P + Q),
# we just check it on many points.

p = 11
F = GF(p)
R.<x> = F[]

E  = EllipticCurve(F, [0, 0, 0, 1, 0])      # y^2 = x^3 + x
Ep = EllipticCurve(F, [0, 0, 0, 0, 5])      # y^2 = x^3 + 5

# the isogeny phi, as in the paper: (x, y) -> (f(x), y * g(x))
f = (x^3 + x^2 + x + 2) / (x - 5)^2
g = (x^3 - 4*x^2 + 2) / (x - 5)^3

def phi(P):
    if P.is_zero():            # zero maps to zero
        return Ep(0)
    xP, yP = P.xy()
    try:
        return Ep(f(xP), yP * g(xP))
    except ZeroDivisionError:  # when the point is in the kernel, we get infinity
        return Ep(0)

# lets compute the kernel
kernel = [P for P in E.points() if phi(P) == Ep(0)]
print("kernel of phi:", kernel)

# we see that the degree of Phi is 3!
assert len(kernel) == 3

# phi(P) + phi(Q) = phi(P + Q), checked on all pairs of points over F_11 ...
for P in E.points():
    for Q in E.points():
        assert phi(P) + phi(Q) == phi(P + Q)
print("phi satisfies phi(P) + phi(Q) = phi(P + Q)")

# lets also try this for a field exentsion
F = GF(p^4, 'a')
E = E.change_ring(F)
Ep = Ep.change_ring(F)

for _ in range(100):
    P, Q = E.random_point(), E.random_point()
    assert phi(P) + phi(Q) == phi(P + Q)
print("phi(P) + phi(Q) = phi(P + Q) for all tested P, Q over field extension")

# we can also use sage's internal isogeny function from kernel generators
K = E(5,3)           # the kernel generator
phi2 = E.isogeny(K)  # the isogeny with kernel <K>
assert phi2.codomain().is_isomorphic(Ep)
