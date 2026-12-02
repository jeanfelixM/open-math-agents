"""Exact single-parameter pin test for the three antipodal-fibre cores."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from sympy import QQ
from sympy.polys.rings import ring

R, s = ring("s", QQ)


@cache
def cosine(j):
    if j == 0:
        return R(2)
    if j == 1:
        return s
    return s * cosine(j - 1) - cosine(j - 2)


@cache
def factors(poly):
    if poly.degree() < 1:
        return set()
    return {f.monic() for f, _ in poly.factor_list()[1]}


small_orders = set().union(*(factors(cosine(j) - 2) for j in range(1, 17)))


def run(kind):
    if kind == "four pairs":
        core = list(product(range(4), (-1, 1)))
        anchor = [(j, k, e) for j in range(4) for k in range(4)
                  if abs(j - k) == 1 for e in (-1, 1)]
    else:
        core = [(0, 1), *product(range(1, 4), (-1, 1)),
                (4, 1 if kind == "equal ends" else -1)]
        anchor = [(1, 2, 1)]
    old = {2 - e * f * cosine(abs(j - k))
           for (j, e), (k, f) in combinations(core, 2)}
    assert len(old) == (7 if kind == "four pairs" else 8)
    double_old = {2 * q for q in old}
    room = 8 - len(old)
    survivors = defaultdict(set)
    generic = set()
    for d, h, u in product(old, repeat=3):
        B, X = d + h, h - d
        if B in (2, 4):
            continue
        for j, k, e in anchor:
            Y = e * (B - 2 * u)
            norm = X * X + Y * Y - s * X * Y - 2 * (4 - s * s) * (B - 2)
            if norm and not (factors(norm) - small_orders):
                continue
            coords = {j: X, k: Y}
            a, b = min(j, k), max(j, k)
            for t in range(a - 1, -1, -1):
                coords[t] = s * coords[t + 1] - coords[t + 2]
            for t in range(b + 1, max(x for x, _ in core) + 1):
                coords[t] = s * coords[t - 1] - coords[t - 2]
            values = {B - sign * coords[t] for t, sign in core}
            if norm:
                options = factors(norm) - small_orders
            else:
                if len(values - double_old) <= room:
                    generic.add((B, coords[0], coords[1]))
                options = set()
                for left, right in combinations(values | double_old, 2):
                    options |= factors(left - right)
                options -= small_orders
            for f in options:
                if not ((B - 2) % f) or not ((B - 4) % f):
                    continue
                old_mod = {q % f for q in double_old}
                extra = {q % f for q in values} - old_mod
                if len(extra) <= room:
                    survivors[f].add((B % f, coords[0] % f, coords[1] % f))
    print(kind, "generic", len(generic), "exceptional pins",
          sorted((str(f), len(v)) for f, v in survivors.items()))
    return generic, survivors


if __name__ == "__main__":
    for case in ("four pairs", "equal ends", "opposite ends"):
        generic, special = run(case)
        assert not generic
        if case != "four pairs":
            assert not special
            continue
        expected = {s + QQ(a, b) for a, b in
                    [(1, 2), (-1, 2), (3, 2), (-3, 2), (3, 1), (-3, 1)]}
        assert set(special) == expected
        assert all(len(triples) == 2 for triples in special.values())
        for value, B, x, y, extra in [
                (Fraction(1, 2), Fraction(11, 4), Fraction(9, 4), Fraction(3, 2), Fraction(17, 8)),
                (Fraction(3, 2), Fraction(9, 4), Fraction(5, 4), Fraction(1, 2), Fraction(11, 8))]:
            as_field = lambda a: R(QQ(a.numerator, a.denominator))
            root = s - as_field(value)
            assert special[root] == {(as_field(B), as_field(e*x), as_field(e*y)) for e in (-1, 1)}
            C, V = [2, value], [x, y]
            for j in (2, 3):
                C.append(value * C[-1] - C[-2])
                V.append(value * V[-1] - V[-2])
            old = {4} | {2 + e*w for e in (-1, 1) for w in C[1:]}
            new = {(B + e*w)/2 for e in (-1, 1) for w in V}
            rho = B/2 - 1
            assert new-old == {extra} and 4*rho in old
            assert len(old | new | {1, rho}) == 10
            assert x*x+y*y-value*x*y == 2*(4-value*value)*(B-2)
