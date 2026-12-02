"""Symbolic two-old-hit certificates for five collinear sites with 7 or 8 spacings."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dec-finite"))
from core_spaces import generate, points
from parametric_pins import add, factors, literal_family, mul, neg, primitive, sub, trim
from six_sites import normalize


def zeros(p):
    """None means the identity; otherwise record the irreducible factors over Q."""
    return None if not p else factors(primitive(p))


def common(conditions):
    answers = None
    for z in conditions:
        if z is not None:
            answers = set(z) if answers is None else answers & z
    return answers


def locus(A, i, j, u, v, O):
    """Enumerate potential parameter factors for this seed, allowing one new label."""
    a, b = A[i], A[j]
    den = sub(b, a)
    if () in (sub(den, add(u, v)), sub(den, sub(u, v)), sub(den, sub(v, u))):
        return set()
    u2, v2 = mul(u, u), mul(v, v)
    numerators = []
    olds = []
    rest = [h for h in range(5) if h not in (i, j)]
    for h in rest:
        z = A[h]
        ac, bc = sub(z, a), sub(z, b)
        numerator = add(mul(den, add(u2, mul(ac, bc))), mul(ac, sub(v2, u2)))
        numerators.append(numerator)
        matches = [zeros(sub(numerator, mul(den, mul(d, d)))) for d in O]
        olds.append(None if None in matches else set().union(*matches))
    if len(O) == 8:
        return common(olds)
    assert len(O) == 7
    choices = [common([olds[h] for h in range(3) if h != j]) for j in range(3)]
    for h in range(3):
        left, right = [j for j in range(3) if j != h]
        choices.append(common((olds[h], zeros(sub(numerators[left], numerators[right])))))
    return None if None in choices else set().union(*choices)


def seeds(A):
    O = sorted({sub(b, a) for a, b in combinations(A, 2)})
    linear_collisions = set().union(*(zeros(sub(v, u)) for u, v in combinations(O, 2)))
    generic = []
    exceptional = defaultdict(list)
    for i, j in combinations(range(5), 2):
        for u, v in product(O, repeat=2):
            z = locus(A, i, j, u, v, O)
            data = (i, j, u, v)
            if z is None:
                generic.append(data)
            else:
                for f in z - linear_collisions:
                    if min(f) < 0 < max(f):
                        exceptional[f].append(data)
    return O, generic, exceptional, linear_collisions


def subspaces(k):
    fam, _ = generate(5, k)
    lines, rational, nonline = set(), set(), set()
    for b in fam:
        shape = points(b, 5)
        dim = len(shape[0])
        if dim == 1:
            f = normalize(tuple(p[0] for p in shape))
            if f:
                rational.add(f)
            continue
        A = literal_family(shape)
        diffs = set(sub(y, x) for x, y in combinations(A, 2))
        if len(diffs) != k:
            continue
        if dim == 2:
            lines.add(A)
        else:
            nonline.add(A)
    return sorted(lines), sorted(rational), sorted(nonline)


if __name__ == "__main__":
    for k in (7, 8):
        lines, isolated, more = subspaces(k)
        print("rank", k, len(lines), len(isolated), len(more), flush=True)
        for idx, A in enumerate(lines):
            O, g, ex, coll = seeds(A)
            threshold = 18 if k == 7 else 60
            threats = sum(len(r) + len(g) >= threshold for r in ex.values())
            print(idx, len(g), len(ex), max([len(g)]+[len(g)+len(r) for r in ex.values()]),
                  threats, A, flush=True)
