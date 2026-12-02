"""Reproduce the finite geometry checks for diameter-cover.md, using stdlib."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from random import Random


def squared_distance(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def check_integer_sets():
    rng = Random(260132)
    counters = Counter()
    pool = list(product(range(-5, 6), repeat=2))
    for _ in range(60):
        core = rng.sample(pool, 40)
        diameter_squared = max(squared_distance(a, b) for a, b in combinations(core, 2))
        # Collinear centers give many symmetric chords, including internal ones.
        centers = [(x, 0) for x in (-34, -26, -21, 19, 25, 30)] + [
            (0, y) for y in (-31, -23, 18, 28)
        ]
        distances = [[squared_distance(a, x) for a in centers] for x in core]
        radii = Counter(r for row in distances for r in row if r > diameter_squared)
        most_frequent = [r for r, _ in radii.most_common(9)]
        targets = [set(radii), set(most_frequent)] + [
            set(rs) for rs in combinations(most_frequent, 3)
        ]
        for selected in targets:
            graph = set()
            intersections = 0
            k = len(selected)
            for i, j in combinations(range(len(centers)), 2):
                counts = Counter(
                    (row[i], row[j]) for row in distances
                    if row[i] in selected and row[j] in selected
                )
                d2 = squared_distance(centers[i], centers[j])
                is_edge = False
                for (u2, v2), count in counts.items():
                    assert count <= 2
                    if count == 2:
                        if abs(u2 - v2) < d2:
                            is_edge = True
                            counters["interior midpoint doubles"] += 1
                        else:
                            assert abs(u2 - v2) > d2
                            assert counts[v2, u2] == 0
                            counters["exterior midpoint doubles"] += 1
                if is_edge:
                    graph.add((i, j))
                total = sum(counts.values())
                assert total <= (1 + is_edge) * k * k
                intersections += total
            for i, j, h in combinations(range(len(centers)), 3):
                assert not {(i, j), (j, h), (i, h)} <= graph
            b = len(centers)
            assert intersections <= k * k * (comb(b, 2) + b * b // 4)
            independent_count = sum(comb(sum(r in selected for r in row), 2)
                                    for row in distances)
            assert intersections == independent_count
            counters["radius-set checks"] += 1
    print(dict(counters))


def intersection_boxes(a, b, r, s):
    """Enclose both intersections in rational boxes using an exact integer root."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    d2 = dx * dx + dy * dy
    t = (r * r - s * s + d2) / (2 * d2)
    radicand = r * r / d2 - t * t
    assert radicand > 0
    scale = 10 ** 62
    low = isqrt(radicand.numerator * scale * scale // radicand.denominator)
    lo, hi = Fraction(low, scale), Fraction(low + 1, scale)
    foot = a[0] + t * dx, a[1] + t * dy
    for sign in (-1, 1):
        normal = -sign * dy, sign * dx
        yield tuple((p + min(q * lo, q * hi), p + max(q * lo, q * hi))
                    for p, q in zip(foot, normal))


def check_internal_triangle():
    # All three pairs have both intersections in the core. One pair is internal.
    centers = [(Fraction(-1), 0), (Fraction(99, 100), 0), (Fraction(-301, 200), 0)]
    radii = [Fraction(1), Fraction(1), Fraction(3, 2)]
    interior = []
    for i, j in combinations(range(3), 2):
        boxes = list(intersection_boxes(centers[i], centers[j], radii[i], radii[j]))
        for box in boxes:
            assert all(-Fraction(1, 5) < lo <= hi < Fraction(1, 5) for lo, hi in box)
        if abs(radii[i] ** 2 - radii[j] ** 2) < squared_distance(centers[i], centers[j]):
            interior.append((i, j))
    assert interior == [(0, 1), (1, 2)]
    print("Triangle with three double intersections has exactly two interior midpoints.")


def check_equality():
    rng = Random(437)
    b = 18
    centers = []
    for i in range(b):
        t = Fraction(i + 1, 1000)
        side = 1 if i < b // 2 else -1
        x, y = side * (1 - t * t) / (1 + t * t), side * 2 * t / (1 + t * t)
        centers.append((x + Fraction(rng.randrange(1, 100000), 10 ** 18),
                        y + Fraction(rng.randrange(1, 100000), 10 ** 18)))
    k = 3
    radii = [1 + Fraction(i, 10 ** 20) for i in range(k)]
    keys = set()
    counts = Counter()
    mesh = Fraction(1, 10 ** 52)
    for i, j in combinations(range(b), 2):
        for r, s in product(radii, repeat=2):
            retained = 0
            for box in intersection_boxes(centers[i], centers[j], r, s):
                if not all(-Fraction(1, 12) < lo <= hi < Fraction(1, 12) for lo, hi in box):
                    continue
                key = tuple(lo // mesh for lo, hi in box)
                assert all(hi - lo < mesh for lo, hi in box)
                for dx, dy in product((-1, 0, 1), repeat=2):
                    assert (key[0] + dx, key[1] + dy) not in keys
                keys.add(key)
                counts[r, s] += 1
                retained += 1
            assert retained == (2 if i < b // 2 <= j else 1)
    capacity = comb(b, 2) + b * b // 4
    assert len(keys) == k * k * capacity
    assert list(counts.values()) == [capacity] * (k * k)
    print(f"Sharp example with {b} centers and {k} radii: {len(keys)} distinct core points.")


if __name__ == "__main__":
    check_integer_sets()
    check_internal_triangle()
    check_equality()
