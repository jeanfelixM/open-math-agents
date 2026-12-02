"""Reproduce the power ledger and test concrete dyadic charging sums.

The sample and geometry are proved in adaptive-motions.md. The checks here
exercise only its numeric inequalities and its elementary anchor-energy count.
"""

from collections import Counter
from fractions import Fraction
from math import ceil, log2


def check_dyadic():
    maxima = [0.0] * 4
    for k in [2, 3, 5, 7] + [2**u + v for u in range(3, 51) for v in (-1, 0, 1)]:
        bins = [2**i for i in range(ceil(log2(16*k)) + 1) if 2**i < 16*k]
        weights = [max(min(k**(-0.75), b*b*k**(-1.25)), (b/k)**2) for b in bins]
        values = [k*sum(w/b for b, w in zip(bins, weights))]
        values += [sum(b**j/w for b, w in zip(bins, weights)) / k**j for j in (3, 4, 5)]
        for i, v in enumerate(values):
            maxima[i] = max(maxima[i], v)
    assert all(v < limit for v, limit in zip(maxima, [40, 35, 350, 5000]))
    return maxima


def check_anchor_energy():
    # A strictly convex parabola chain in integer coordinates.
    for s in range(3, 51):
        points = [(x, x*x) for x in range(s)]
        counts = Counter()
        apex_square_sum = 0
        isosceles = 0
        for x, y in points:
            pinned = Counter((x-u)**2 + (y-v)**2 for u, v in points if (x, y) != (u, v))
            counts.update(pinned)
            apex_square_sum += sum(value**2 for value in pinned.values())
            isosceles += sum(value*(value-1) for value in pinned.values())
        assert isosceles <= 2*s*(s-1)
        assert sum(value**2 for value in counts.values()) <= s*apex_square_sum <= 3*s**3


def check_degrees():
    # In the main claim d << k*m. A condition m >> k**a * d**r
    # therefore requires m >> k**((a+r)/(1-r)).
    def need(a, r):
        return (a+r)/(1-r)

    scale = 13
    ledger = {
        "noncircular loci": need(5, Fraction(3, 4)),
        "exceptional circles": need(3, Fraction(7, 8)),
        "equal rotations": 2*scale + 4,
        "productive motion pairs": 3*scale + Fraction(3, 2),
        "late cap": need(1, Fraction(7, 8)),
    }
    peak = max(ledger.values())
    assert list(ledger.values()) == [23, 31, 30, Fraction(81, 2), 15]
    assert peak / (peak+1) == Fraction(81, 83)
    assert 2*(peak+1) == 83
    return ledger


if __name__ == "__main__":
    print("Dyadic normalized maxima", check_dyadic())
    check_anchor_energy()
    print("Anchor-energy inequalities passed on 48 parabola chains")
    print("Convex scale ledger", check_degrees())
