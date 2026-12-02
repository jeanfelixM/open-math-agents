"""Exhaust every subset of a 4 by 4 integer grid, and test the sharp example."""
from fractions import Fraction
from itertools import combinations, product


def verify(points):
    n = len(points)
    buckets = {}
    for i, j in combinations(range(n), 2):
        x, y = points[i]
        u, v = points[j]
        area = (x - u) * (y - v)
        if area:
            buckets.setdefault(area, []).append((i, j))
    for sign in (-1, 1):
        labels = sorted((t for t in buckets if sign * t > 0), key=lambda t: -sign * t)
        if not labels:
            continue
        edges = buckets[labels[0]]
        parent = list(range(n))

        def find(i):
            while parent[i] != i:
                i = parent[i]
            return i

        for i, j in edges:
            a, b = find(i), find(j)
            assert a != b, (points, labels[0], edges)
            parent[a] = b
        if len(labels) == len(buckets):
            assert n < 4 or len(labels) >= 2
            for rank, label in enumerate(labels, 1):
                assert len(buckets[label]) <= rank
    return max((len(edges) for t, edges in buckets.items() if t > 0), default=0)


if __name__ == "__main__":
    grid = list(product(range(4), repeat=2))
    checked = 0
    for n in range(2, len(grid) + 1):
        for subset in combinations(grid, n):
            verify(subset)
            checked += 1
    for n in range(5, 25):
        points = [(0, 0)] + [(i, Fraction(1, i)) for i in range(1, n)]
        assert verify(points) == n - 1
    print(f"{checked} grid subsets and 20 sharp hyperbola examples passed.")
