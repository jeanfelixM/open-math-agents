"""Verify the projection argument using exact integer arithmetic."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
import json


def canonical(x, y):
    return (-x, -y) if (x, y) < (0, 0) else (x, y)


def check(points):
    n = len(points)
    types = Counter(canonical(x - a, y - b)
                    for (x, y), (a, b) in combinations(points, 2))
    shells = defaultdict(dict)
    directions = set()
    for (x, y), count in types.items():
        shells[x * x + y * y][x, y] = count
        x, y = x // gcd(x, y), y // gcd(x, y)
        directions.update([(x, y), canonical(-y, x)])
    max_types = max(map(len, shells.values()))
    widths = {}
    for x, y in directions:
        projections = sorted(x * a + y * b for a, b in points)
        denom = x * x + y * y
        for t in range(2, n // 2 + 1):
            num = (projections[n - t] - projections[t - 1]) ** 2
            old_num, old_den = widths.get(t, (-1, 1))
            if num * old_den > old_num * denom:
                widths[t] = num, denom
    for t, (num, den) in widths.items():
        outer = [s for radius_sq, s in shells.items() if radius_sq * den > num]
        assert sum(sum(s.values()) for s in outer) >= t * (t - 1)
        assert all(max(s.values()) <= 2 * (t - 1) for s in outer)
        assert all(sum(s.values()) <= 2 * (t - 1) * len(s) for s in outer)
        assert 2 * max_types * len(outer) >= t
    return len(widths)


def main():
    grid = list(product(range(4), range(3)))
    sets = tests = 0
    for size in range(4, len(grid) + 1):
        for points in combinations(grid, size):
            tests += check(points)
            sets += 1
    additional = [
        [(x, 0) for x in range(24)],
        [(x, x*x) for x in range(-9, 10)],
        [(3*x - 7*y, 4*x + 2*y) for x, y in product(range(7), range(5))],
        [(x, y) for x in range(-26, 27) for y in range(-26, 27)
         if x*x + y*y in (25, 625)],
    ]
    for points in additional:
        tests += check(points)
        sets += 1
    print(json.dumps(dict(configurations=sets, projection_thresholds=tests,
                          grid_subsets=sets-len(additional)), indent=2))


if __name__ == "__main__":
    main()
