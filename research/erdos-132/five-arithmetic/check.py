"""Exact independent finite tests for the partition and displacement bounds."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from random import Random


def nullspace(n, equations):
    rows = {}
    for row in equations:
        while row:
            i = row.bit_length() - 1
            if i not in rows:
                rows[i] = row
                break
            row ^= rows[i]
    vectors = []
    for free in sorted(set(range(n)) - rows.keys()):
        x = 1 << free
        for i in sorted(rows):
            if (rows[i] & x).bit_count() % 2:
                x |= 1 << i
        vectors.append(x)
    return vectors


def hierarchy(n, colors, exhaustive=False):
    edges = list(zip(combinations(range(n), 2), colors, strict=True))

    @lru_cache(None)
    def refine(blocks):
        if len(set(blocks)) == n:
            return True
        masks = defaultdict(list)
        for (i, j), color in edges:
            if blocks[i] == blocks[j]:
                masks[color].append((1 << i) | (1 << j))
        equations = [edge ^ group[0] for group in masks.values()
                     for edge in group[1:]]
        candidates = range(1, 1 << (n - 1)) if exhaustive else nullspace(n, equations)
        for x in candidates:
            if exhaustive and any((x & eq).bit_count() % 2 for eq in equations):
                continue
            if not any((g[0] & x).bit_count() % 2 for g in masks.values()):
                continue
            refined = tuple(2 * v + ((x >> i) & 1) for i, v in enumerate(blocks))
            if not exhaustive:
                return refine(refined)
            if refine(refined):
                return True
        return False

    return refine((0,) * n)


def patterns(length, previous=()):
    if len(previous) == length:
        yield previous
        return
    for color in range(max(previous, default=-1) + 2):
        yield from patterns(length, previous + (color,))


def labels(points):
    return [(x - u) ** 2 + (y - v) ** 2
            for (x, y), (u, v) in combinations(points, 2)]


def check_grid(points):
    n = len(points)
    spectrum = Counter(labels(points))
    representatives = {}
    equations = []
    for (i, j), d in zip(combinations(range(n), 2), labels(points), strict=True):
        edge = (1 << i) | (1 << j)
        equations.append(edge ^ representatives.setdefault(d, edge))
    assert len(nullspace(n, equations)) - 1 <= sum(v <= n for v in spectrum.values())
    levels = defaultdict(list)
    for d, count in spectrum.items():
        levels[(d & -d).bit_length() - 1].append(count)
    last = sorted(levels, reverse=True)
    assert 2 ** len(last) >= n
    for j, k in enumerate(last[:3]):
        assert 2 * sum(levels[k]) <= (1 << j) * n
        assert min(levels[k]) <= n
    for k in last:
        largest = max(d for d in spectrum if (d & -d).bit_length() - 1 == k)
        assert spectrum[largest] <= n
    assert hierarchy(n, labels(points))
    offsets = [(abs(x - u), abs(y - v)) for (x, y), (u, v) in combinations(points, 2)]
    # Squared aspect ratio irrational, so offsets exactly identify lengths.
    for half in [1, 2]:
        t = min(n // 2, n // (4 * half) + 1)
        if t >= 2:
            rare = sum(half * v <= n for v in Counter(offsets).values())
            assert 4 * rare >= t


def main():
    cases = 0
    for colors in patterns(6):
        assert hierarchy(4, colors) == hierarchy(4, colors, True)
        cases += 1
    assert cases == 203
    rng = Random(132)
    for _ in range(500):
        colors = [rng.randrange(6) for _ in range(10)]
        assert hierarchy(5, colors) == hierarchy(5, colors, True)
    assert not hierarchy(3, [0, 0, 0])
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    cross = [(0, 0), (0, -1), (0, 1), (-1, 0), (1, 0)]
    assert len(set(labels(square))) == 2 and len(set(labels(cross))) == 3
    sites = list(product(range(4), range(3)))
    grids = 0
    for n in range(2, 13):
        for subset in combinations(sites, n):
            check_grid(subset)
            grids += 1
    print(f"Passed {cases} exhaustive and 500 sampled pattern comparisons, "
          f"{grids} grid subsets, and both sharp examples.")


if __name__ == "__main__":
    main()
