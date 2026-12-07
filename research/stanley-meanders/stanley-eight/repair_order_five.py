"""Exact test of a third long-cycle coefficient in the first obstructed signed sector."""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / 'stanley-six'))
from build_blocks import matchings, image, loop_type

words = matchings(5)
reps = []
orbits = []
seen = set()
for word in words:
    if word in seen:
        continue
    orbit = {image(word, shift, sign) for shift in range(10) for sign in (-1, 1)}
    seen.update(orbit)
    reps.append(word)
    orbits.append(orbit)

def coefficient(shape):
    return sp.Matrix([[sum(loop_type(u,v) == shape for v in column)
                       for column in orbits] for u in reps])

a = coefficient((5,))
b = coefficient((1,4))
c = coefficient((1,1,3))
assert len(reps) == 6 and b.nullspace() and a.det() != 0
x, t = sp.symbols('x t')
for name, other in [('two types', b), ('equal weights', b+c), ('three types', b+2*c)]:
    poly = (t*a + other).charpoly(x).as_expr()
    disc = sp.Poly(sp.discriminant(poly, x), t)
    common = sp.gcd(disc,disc.diff())
    print(name, 'nullity at t=0', 6 - other.rank(), 'degree', disc.degree(),
          'gcd', common.monic().as_expr(), flush=True)
    if name == 'three types':
        assert disc.degree() == 30 and common.degree() == 0
