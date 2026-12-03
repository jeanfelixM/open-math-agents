"""Exact largest convex subset of a finite rational planar point set.

Run this file to compare the algorithm with exhaustive hull tests on small sets.
"""

from fractions import Fraction
from itertools import combinations
from math import lcm
from random import Random


def _cross(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def largest_convex_polygon(points):
    """Return original indices of a largest strictly convex subset, in CCW order.

    Inputs must be distinct points with rational coordinates. If all points are
    collinear, a pair is returned (or every point when there are fewer than two).
    Points inside the polygon do not affect its eligibility.

    Lexicographic order is the strict x-order after a sufficiently small shear
    (x, y) -> (x + epsilon*y, y), which preserves every orientation. Any convex
    polygon then consists of one increasing-slope chain and one decreasing-slope
    chain between its leftmost and rightmost vertices. Conversely, chains of
    the two kinds with the same endpoints lie on opposite sides of the chord,
    and their union is convex. A two-point chain can serve on either side.
    """
    points = [(Fraction(x), Fraction(y)) for x, y in points]
    n = len(points)
    if len(set(points)) != n:
        raise ValueError("The point set contains duplicate coordinates")
    if n < 3:
        return tuple(range(n))

    # Independent positive coordinate dilations clear denominators and preserve
    # every orientation and the lexicographic order.
    sx = lcm(*(x.denominator for x, _ in points))
    sy = lcm(*(y.denominator for _, y in points))
    order = sorted(range(n), key=points.__getitem__)
    scaled = [(int(points[i][0] * sx), int(points[i][1] * sy)) for i in order]
    turn = {}
    for i, j, k in combinations(range(n), 3):
        area = _cross(scaled[i], scaled[j], scaled[k])
        turn[i, j, k] = (area > 0) - (area < 0)

    best = (0, 1)
    for left in range(n - 1):
        # For this fixed left endpoint, keep a longest path for each last edge.
        lower = {}
        upper = {}
        for r in range(left + 1, n):
            low_best = high_best = (left, r)
            lower[left, r] = upper[left, r] = (left, r)
            for j in range(left + 1, r):
                low_prefix = high_prefix = ()
                for i in range(left, j):
                    side = turn[i, j, r]
                    if side > 0:
                        prefix = lower.get((i, j), ())
                        if len(prefix) > len(low_prefix):
                            low_prefix = prefix
                    elif side < 0:
                        prefix = upper.get((i, j), ())
                        if len(prefix) > len(high_prefix):
                            high_prefix = prefix
                if low_prefix:
                    lower[j, r] = low_prefix + (r,)
                    if len(lower[j, r]) > len(low_best):
                        low_best = lower[j, r]
                if high_prefix:
                    upper[j, r] = high_prefix + (r,)
                    if len(upper[j, r]) > len(high_best):
                        high_best = upper[j, r]
            if len(low_best) + len(high_best) - 2 > len(best):
                best = low_best + high_best[-2:0:-1]
    return tuple(order[i] for i in best)


def convex_k_gon(points, k):
    """Return k strictly convex vertices in CCW order, or None, for k >= 3."""
    if k < 3:
        raise ValueError("A polygon needs at least three vertices")
    polygon = largest_convex_polygon(points)
    return polygon[:k] if len(polygon) >= k else None


def _hull_size(points):
    """Independent supporting-line criterion; a hull vertex begins a CCW hull edge."""
    if len(points) < 3:
        return len(points)
    # A collinear point in the interior of a hull edge cannot count as a vertex.
    def strictly_supported(a, b, p):
        turn = _cross(a, b, p)
        if turn:
            return turn > 0
        return ((p[0] - a[0]) * (p[0] - b[0])
                + (p[1] - a[1]) * (p[1] - b[1])) <= 0

    return sum(any(all(strictly_supported(a, b, p) for p in points)
                   for b in points if a != b) for a in points)


def _selftest():
    rng = Random(107)
    grid = [(x, y) for x in range(-2, 3) for y in range(-2, 3)]
    samples = [[], [(0, 0)], [(0, i) for i in range(7)],
               [(i, i * i) for i in range(9)], grid[::3]]
    samples += [rng.sample(grid, rng.randrange(3, 10)) for _ in range(65)]
    samples += [[(Fraction(x, 2 + i % 2), Fraction(y, 3))
                 for i, (x, y) in enumerate(rng.sample(grid, 8))]
                for _ in range(12)]
    for sample in samples:
        sample = list(dict.fromkeys(sample))
        polygon = largest_convex_polygon(sample)
        expected = max(k for k in range(len(sample) + 1)
                       if any(_hull_size(s) == k for s in combinations(sample, k)))
        assert len(polygon) == expected, (sample, polygon, expected)
        if len(polygon) >= 3:
            ring = [sample[i] for i in polygon]
            assert all(_cross(ring[i - 1], ring[i], ring[(i + 1) % len(ring)]) > 0
                       for i in range(len(ring)))
            assert _hull_size(ring) == len(ring)
        for k in (3, 7):
            witness = convex_k_gon(sample, k)
            assert (witness is None) == (expected < k)
            if witness is not None:
                assert len(witness) == _hull_size([sample[i] for i in witness]) == k
    print(f"Verified {len(samples)} inputs against exhaustive supporting-line tests.")


if __name__ == "__main__":
    _selftest()
