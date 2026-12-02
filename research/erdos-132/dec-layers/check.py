"""Exact finite checks for the threshold, its bicliques, and the separated grid."""

from collections import Counter
from itertools import combinations, product


def d2(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2


def norm2(p):
    return p[0] ** 2 + p[1] ** 2


def in_lifted_halfspace(p, q, threshold):
    return norm2(p) >= 2 * (p[0] * q[0] + p[1] * q[1]) + threshold - norm2(q)


def check_thresholds(sites):
    n = len(sites)
    labels = Counter(d2(p, q) for p, q in combinations(sites, 2))
    bisector_cap = max(
        sum(d2(p, a) == d2(p, b) for p in sites) for a, b in combinations(sites, 2)
    )
    ranks = 0
    witnesses = 0
    for k, threshold in enumerate(sorted(labels, reverse=True), start=1):
        ranks += 1
        neighbors = []
        for p in sites:
            row = 0
            for j, q in enumerate(sites):
                inside = in_lifted_halfspace(p, q, threshold)
                assert inside == (d2(p, q) >= threshold)
                row |= int(inside) << j
            neighbors.append(row)
        edge_count = sum(m for label, m in labels.items() if label >= threshold)
        assert sum(row.bit_count() for row in neighbors) == 2 * edge_count
        rare = sum(m <= n for label, m in labels.items() if label >= threshold)
        assert n * (k - rare) + k <= edge_count
        for t in range(1, n // 2 + 1):
            for left in combinations(range(n), t):
                common = (1 << n) - 1
                for i in left:
                    common &= neighbors[i]
                candidates = [i for i in range(n) if (common >> i) & 1]
                for right in combinations(candidates, t):
                    assert set(left).isdisjoint(right)
                    cross = Counter(d2(sites[i], sites[j]) for i in left for j in right)
                    pinned_energy = sum(
                        sum(v * v for v in Counter(d2(sites[i], sites[j]) for j in right).values())
                        for i in left
                    )
                    all_pairs = Counter(
                        d2(sites[i], sites[j]) for i, j in combinations(left + right, 2)
                    )
                    assert len(cross) <= k
                    assert t**4 <= k * sum(v * v for v in cross.values())
                    assert sum(v * v for v in cross.values()) <= t * pinned_energy
                    assert pinned_energy <= t * t + bisector_cap * t * (t - 1)
                    assert t <= k * (1 + bisector_cap)
                    assert all(v <= all_pairs[d] for d, v in cross.items())
                    witnesses += 1
    return ranks, witnesses


def separated(q):
    # Differences between a left and a right site are (4q+dx,dy).
    counts = Counter()
    for dx in range(1 - q, q):
        for dy in range(1 - q, q):
            label = (4 * q + dx) ** 2 + dy**2
            counts[label] += (q - abs(dx)) * (q - abs(dy))
    assert 2 * (q - 1) ** 2 < (2 * q) ** 2 <= min(counts)
    assert sum(counts.values()) == q**4
    return len(counts)


def main():
    cases = ranks = bicliques = 0
    for skew in (False, True):
        grid = [(x, y + x if skew else y) for x, y in product(range(3), repeat=2)]
        for n in range(2, len(grid) + 1):
            for subset in combinations(grid, n):
                count, witnesses = check_thresholds(subset)
                cases += 1
                ranks += count
                bicliques += witnesses
    print(f"{cases} configurations, {ranks} threshold graphs, {bicliques} ordered bicliques")
    for q in (2, 4, 8, 16, 32, 64, 128, 256):
        print(f"q={q:3}   cross-labels={separated(q):6}   cross-edges={q**4}")


if __name__ == "__main__":
    main()
