"""Exact off-field observer check for the three cores in Erdős–Fishburn Fig. 1."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt

import sympy as sp


RADICAL_FIELD = sp.QQ.algebraic_field(sp.sqrt(3))
SQRT3 = RADICAL_FIELD.from_sympy(sp.sqrt(3))


def coefficients(value):
    if hasattr(value, "to_list"):
        parts = [Fraction(int(x.numerator), int(x.denominator)) for x in value.to_list()]
        padded = [Fraction(0)] * (2 - len(parts)) + parts
        return padded[1], padded[0]
    return Fraction(value), Fraction(0)


def sign(value):
    a, b = coefficients(value)
    if a * b >= 0:
        return (a + b > 0) - (a + b < 0)
    diff = a * a - 3 * b * b
    return ((a > 0) - (a < 0)) * ((diff > 0) - (diff < 0))


def rational_root(value):
    if value < 0:
        return None
    n, d = isqrt(value.numerator), isqrt(value.denominator)
    return Fraction(n, d) if n * n == value.numerator and d * d == value.denominator else None


@lru_cache(maxsize=None)
def square_in_field(value, quadratic):
    a, b = coefficients(value)
    if not b:
        return rational_root(a) is not None or (quadratic and rational_root(a / 3) is not None)
    norm_root = rational_root(a * a - 3 * b * b)
    if norm_root is None:
        return False
    return any(rational_root((a + eps * norm_root) / 2) is not None for eps in (1, -1))


def scalar_key(a, b, delta):
    """Unique real scalar a + b sqrt(delta) for delta positive and nonsquare."""
    return a, b * b * delta, sign(b)


def models():
    a = [(x, y) for y in (0, 2) for x in (1, 3, 5)] + [(x, 1) for x in (0, 2, 4)]
    b = [(3, 3), (5, 3), (0, 2), (2, 2), (4, 2), (1, 1), (3, 1), (5, 1), (4, 0)]
    for name, points in [('lattice-left', a), ('lattice-middle', b)]:
        yield name, [(Fraction(x), Fraction(y)) for x, y in points], Fraction(3), False
    one = RADICAL_FIELD.one
    triangle = [(0 * one, one), (SQRT3 / 2, -one / 2), (-SQRT3 / 2, -one / 2)]
    radii = [(1 + SQRT3) / 2, -one, (1 - SQRT3) / 2]
    yield 'three-triangles', [(r*x, r*y) for r in radii for x, y in triangle], one, True


def check(points, metric, quadratic):
    def norm(x, y):
        return x*x + metric*y*y

    old = {norm(x-u, y-v) for (x,y), (u,v) in combinations(points, 2)}
    assert len(set(points)) == 9 and len(old) == 4
    candidates = {}
    for (x,y), (u,v) in combinations(points, 2):
        px, py = (x+u)/2, (y+v)/2
        qx, qy = -metric*(v-y), u-x
        quadratic_term = norm(qx, qy)
        constant = [norm(px-a, py-b) for a,b in points]
        linear = [2*(qx*(px-a) + metric*qy*(py-b)) for a,b in points]
        for i in range(len(points)):
            differences = [(term-constant[i], coeff-linear[i]) for term, coeff in zip(constant, linear)]
            new_functions = {(c,l) for c,l in differences if l}
            if len(new_functions) > 4:
                continue
            offset = -linear[i]/(2*quadratic_term)
            for radius in old:
                if any(radius+c not in old for c,l in differences if not l):
                    continue
                delta = offset**2 + (radius-constant[i])/quadratic_term
                if sign(delta) <= 0 or square_in_field(delta, quadratic):
                    continue
                for eps in (-1, 1):
                    point = (scalar_key(px+offset*qx, eps*qx, delta), scalar_key(py+offset*qy, eps*qy, delta))
                    palette = frozenset(scalar_key(radius+c+offset*l, eps*l, delta) for c,l in new_functions)
                    assert 3 <= len(palette) <= 4
                    assert point not in candidates or candidates[point] == palette
                    candidates[point] = palette
    palettes = set(candidates.values())
    unions = palettes | {u | v for u,v in combinations(palettes, 2) if len(u | v) <= 4}
    maximum = max((sum(p <= u for p in candidates.values()) for u in unions), default=0)
    return len(candidates), len(palettes), maximum


def projection_check(points, metric, quadratic):
    """Independent, deduplicated axes with x or y chosen as the parameter."""
    def dot(a, b):
        return a[0]*b[0] + metric*a[1]*b[1]

    def sub(a, b):
        return a[0]-b[0], a[1]-b[1]

    old = set()
    axes = set()
    for a, b in combinations(points, 2):
        x, y = sub(a, b)
        old.add(dot((x,y), (x,y)))
        A, B, C = 2*x, 2*metric*y, dot(a,a)-dot(b,b)
        scale = A or B
        axes.add((A/scale, B/scale, C/scale))
    slots = equations = squares = 0
    least_nonfield = len(points)
    for A, B, C in axes:
        if A:
            origin, direction = (C/A, 0), (-B/A, 1)
        else:
            origin, direction = (0, C/B), (1, 0)
        coeffs = set()
        for a in points:
            diff = sub(a, origin)
            coeffs.add((dot(diff, diff), -2*dot(diff, direction)))
        for slope in {h for g,h in coeffs}:
            group = {g for g,h in coeffs if h == slope}
            nonfield = sum(h != slope for g,h in coeffs)
            least_nonfield = min(least_nonfield, nonfield)
            if nonfield > 4:
                continue
            assert nonfield == 4
            slots += 1
            anchor = next(iter(group))
            for r in old:
                if all(r+g-anchor in old for g in group):
                    equations += 1
                    disc = slope**2 - 4*dot(direction, direction)*(anchor-r)
                    squares += square_in_field(disc, quadratic)
    return len(axes), least_nonfield, slots, equations, squares


if __name__ == '__main__':
    X = sp.Symbol('X')
    chord = (X-3)*(X**3-6*X**2+9*X-3)
    reciprocal = sp.cancel((X-1)**4 * chord.subs(X, X/(X-1)))
    assert sp.resultant(chord, reciprocal, X) == 729
    expected = [(21,4,11,11,11), (24,4,3,3,3), (24,5,0,0,0)]
    for (name, points, metric, quadratic), wanted in zip(models(), expected):
        counts = projection_check(points, metric, quadratic)
        direct = check(points, metric, quadratic)
        print(name, counts, direct, flush=True)
        assert counts == wanted and direct == (0,0,0)
