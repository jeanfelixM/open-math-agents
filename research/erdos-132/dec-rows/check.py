"""Exact checks for row tails, mixed equal-distance energy and two-row deficits."""
from collections import Counter, defaultdict
from itertools import combinations
from random import Random


def summaries(sites):
    sites = sorted(sites)
    bins = defaultdict(Counter)
    edges = []
    for p, q in combinations(sites, 2):
        u, h = abs(q[0] - p[0]), abs(q[1] - p[1])
        d = u*u + h*h
        edges.append((p, q, d, h))
        bins[d][h] += 1
    counts = {d: sum(weights.values()) for d, weights in bins.items()}
    mixed = sum(counts[d]**2 - sum(v*v for v in group.values()) for d, group in bins.items())
    return edges, bins, counts, mixed


def test_tails(points, full):
    sites = sorted(points)
    n = len(sites)
    edges, bins, counts, mixed = summaries(sites)
    if full:
        direct = sum(1 for i, e in enumerate(edges) for f in edges[i+1:]
                     if e[2] == f[2] and e[3] != f[3])
        assert mixed == 2*direct
    max_column = max(Counter(x for x, y in sites).values())
    for t in sorted({1, max(n//16, 1), max(n//8, 1), max(n//4, 1)}):
        left = set(sites[:t])
        right = set(sites[-t:])
        w = sites[-t][0] - sites[t-1][0]
        candidates = [e for e in edges if e[0] in left and e[1] in right and e[1][0]-e[0][0] > w]
        assert len(candidates) >= t*t - max_column*max_column
        assert all(bins[d][h] <= 4*t for _, _, d, h in candidates)
        heavy = sum(counts[d] > 8*t for _, _, d, _ in candidates)
        assert 4*t*heavy <= mixed
        light_count = sum(v <= 8*t for v in counts.values())
        assert len(candidates) <= 8*t*light_count + heavy


def test_grid(h, m, brute):
    tau = sum((h*h) % j == 0 for j in range(1, h*h+1))
    counts = Counter({d*d: 2*(m-d) for d in range(1, m)})
    counts[h*h] += m
    for u in range(1, m):
        counts[h*h + u*u] += 2*(m-u)
    if brute:
        actual = summaries([(x, y) for x in range(m) for y in (0, h)])[2]
        assert counts == actual
    assert sum(v <= 2*m for v in counts.values()) == 2*m-2-tau


if __name__ == "__main__":
    grid = [(x, y) for x in range(4) for y in range(3)]
    total = 0
    for mask in range(1, 1 << len(grid)):
        subset = [p for i, p in enumerate(grid) if mask & (1 << i)]
        if len(subset) >= 2:
            test_tails(subset, True)
            total += 1
    rng = Random(132)
    for k in range(2, 13):
        for j in range(8):
            sample = {(rng.randrange(100), rng.randrange(k)) for _ in range(40+4*k)}
            test_tails(sample, False)
            total += 1
    for h in range(3, 32, 2):
        test_grid(h, h*h+1, h <= 7)
    print(f"{total} exact tail configurations and 15 divisor-count grids passed.")
