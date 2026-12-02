"""Exact phase-rigidity checks. Run with Python 3 and SymPy."""

from collections import Counter
from itertools import combinations

from sympy import I, Matrix, expand_complex, simplify, sqrt


def exact(z):
    return simplify(expand_complex(z))


def pair_data(points):
    edges = {}
    for i, j in combinations(range(len(points)), 2):
        diff = points[j] - points[i]
        norm = exact(diff * diff.conjugate())
        assert norm != 0
        edges[i, j] = diff, norm
    return edges


def triangle_matrix(points):
    edges = pair_data(points)
    labels = sorted({norm for _, norm in edges.values()}, key=str)
    index = {norm: i for i, norm in enumerate(labels)}
    rows = []
    for i, j in combinations(range(1, len(points)), 2):
        row = [0] * len(labels)
        for pair, sign in (((0, i), 1), ((i, j), 1), ((0, j), -1)):
            diff, norm = edges[pair]
            row[index[norm]] += sign * diff
        rows.append(row)
    return Matrix(rows)


square = [0*I, 1+0*I, 1+I, I]
square_matrix = triangle_matrix(square)
assert square_matrix.cols == 2 and square_matrix.rank() == 1

root = (1 + I) * sqrt(2)/2
roots = [exact(root**k) for k in range(8)]
factor = 20 + 3*I
points = [0*I] + roots + [factor*r for r in roots]
second_map = [0*I]*9 + roots
counts = Counter()
slopes = {}
for (i, j), (diff, norm) in pair_data(points).items():
    slope = exact((second_map[j] - second_map[i]) / diff)
    assert slopes.setdefault(norm, slope) == slope
    counts[norm] += 1
assert len(set(slopes.values())) == 10
assert len(counts) == 18 and max(counts.values()) == 8
assert sum(counts.values()) == 136
print("Square nullity 1. Seventeen sites: 10 slopes, 18 rare lengths, 136 pairs.")
