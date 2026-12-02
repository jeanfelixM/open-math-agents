"""Verify an isolated row-4 extension whose angular parameter has infinite order."""
from itertools import combinations
from sympy import Poly, QQ, Rational, symbols


u = symbols("u")
f = Poly(u**3 + 2*u**2 - 3*u - 8, u, domain=QQ)
assert f.is_irreducible and f.discriminant() == -464
assert f.count_roots(Rational(7, 4), 2) == 1


def reduce(value):
    return Poly(value, u, domain=QQ).rem(f).as_expr()


def distance(p, q):
    return reduce((p[0] - q[0])**2 + (p[1] - q[1])**2)


a = u/2
y = (u**2 + u - 2)/2
c = (1 - y)/2
assert reduce(a*a + c*c) == 1
core = [(1, 0), (0, 1), (-1, 0), (a, -c), (c, a), (-c, a)]
pin = (0, y)
old = {distance(p, q) for p, q in combinations(core, 2)}
seen = {distance(pin, q) for q in core}
assert 0 not in old and len(old) == 8 and seen <= old
assert reduce(y*y - 1) != 0
print("row 4 cubic example: eight old squared lengths; pin sees",
      len(seen), "of them", flush=True)

# Another row-4 example lies in the imaginary quadratic field Q(sqrt(-15)).
K = QQ.alg_field_from_poly(Poly(2*u**2 + u + 2, u), "z")
z = K.unit
t = -z**-2
assert t == (3 - 2*z)/4
phases = [K.one, z, z*z, K.one/t, z/t, z*t]
old = {(p-q) * (K.one/p - K.one/q) for p, q in combinations(phases, 2)}
pin = 3*z/2
seen = {(pin-q) * (3*K.one/(2*z) - K.one/q) for q in phases}
assert K.zero not in old and len(old) == 8 and seen <= old
print("row 4 quadratic example: eight old squared lengths; pin sees",
      len(seen), "of them", flush=True)
