"""Verify the finite profile inequalities using exact lattice arithmetic."""

from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random


def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def hull(sites):
    vertices = sorted(sites)
    if len(vertices) < 3:
        return sites

    def chain(order):
        points = []
        for p in order:
            while len(points) > 1 and cross(points[-2], points[-1], p) <= 0:
                points.pop()
            points.append(p)
        return points

    return set(chain(vertices)[:-1] + chain(reversed(vertices))[:-1])


def check(sites, skew=0):
    n = len(sites)
    rest = set(sites)
    depth = {}
    sizes = []
    while rest:
        layer = hull(rest)
        sizes.append(len(layer))
        for p in layer:
            depth[p] = len(sizes)
        rest.difference_update(layer)

    full = Counter()
    by_max_depth = defaultdict(list)
    by_sum_depth = Counter()
    max_required_rank = defaultdict(int)
    for p, q in combinations(sites, 2):
        x, y = p[0] - q[0], p[1] - q[1]
        d = x*x + skew*x*y + y*y
        full[d] += 1
        by_max_depth[max(depth[p], depth[q])].append(d)
        required = depth[p] + depth[q] - 1
        by_sum_depth[required] += 1
        max_required_rank[d] = max(required, max_required_rank[d])

    rare = 0
    available = 0
    top_edges = 0
    local = Counter()
    energy = 0
    for k, d in enumerate(sorted(full, reverse=True), start=1):
        assert k >= max_required_rank[d]
        available += by_sum_depth[k]
        top_edges += full[d]
        for label in by_max_depth[k]:
            energy += 2*local[label]+1
            local[label] += 1
        rare += full[d] <= n
        assert full[d] == local[d]
        assert top_edges <= available
        assert rare >= k - (available - k) // n
        assert (k - rare) * (n + 1)**2 <= energy

    H = max(sizes)
    assert rare >= n // (H*H)
    return n, H, rare


def main():
    grid = list(product(range(4), range(3)))
    count = 0
    for r in range(2, len(grid)+1):
        for subset in combinations(grid, r):
            for skew in (0, 1):
                check(subset, skew)
                count += 1
    print(f"{count} rectangular and triangular lattice subsets passed")
    for b in (3, 5, 15, 40, 100):
        assert check(list(product(range(b), range(2)))) == (2*b, 4, 2*b-3)
        triangle = [(x*i, y*i) for i in range(1, b+1) for x,y in ((1,0),(0,1),(-1,-1))]
        assert check(triangle)[1] == 3
    print("10 nested-triangle and two-row examples passed")
    rng = Random(132)
    for _ in range(150):
        sites = rng.sample(list(product(range(13), range(9))), rng.randrange(3, 65))
        check(sites, rng.randrange(2))
    print("150 additional deterministic random profiles passed")


if __name__ == "__main__":
    main()
