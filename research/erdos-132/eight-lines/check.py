"""Check ranked cross-distances using integer squared distances only."""
from collections import Counter
from itertools import combinations
from random import Random


def square(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2


def check(A, B, parallel):
    pts = A + B
    assert len(pts) == len(set(pts))
    n = len(pts)
    all_pairs = Counter(square(p, q) for p, q in combinations(pts, 2))
    ranks = sorted({square(p, q) for p in A for q in B}, reverse=True)
    count = n // 4 if parallel else (n + 1) // 8
    assert len(ranks) >= count
    assert all(all_pairs[r] <= n for r in ranks[:count])


def main():
    rows = [s for k in range(1, 7) for s in combinations(range(-2, 4), k)]
    small = 0
    for X in rows:
        for Y in rows:
            A = [(x, 0) for x in X]
            for h in (1, 2, 3):
                check(A, [(y, h) for y in Y], True)
                small += 1
            if 0 not in X or 0 not in Y:
                for u, v in [(0, 1), (1, 2), (-2, 1)]:
                    check(A, [(y*u, y*v) for y in Y], False)
                    small += 1
    rng = Random(132)
    for _ in range(400):
        a = rng.randrange(3, 32)
        b = rng.randrange(2, 32)
        X = rng.sample(range(-24, 25), a)
        Y = rng.sample([j for j in range(-24, 25) if j or 0 not in X], b)
        A = [(x, 0) for x in X]
        check(A, [(y, 3) for y in Y], True)
        u, v = rng.randrange(-3, 4), rng.randrange(1, 4)
        check(A, [(u*y, v*y) for y in Y], False)
    for q in range(2, 65):
        # h^2=2q-1, which need not be a square integer.
        n = 4*q
        within = Counter()
        cross = Counter()
        for gap in range(1, 2*q):
            within[gap*gap] = 2*(2*q-gap)
        for gap in range(2*q):
            cross[gap*gap+2*q-1] = (2 if gap else 1)*(2*q-gap)
        key = sorted(cross, reverse=True)[q]
        assert key == q*q and within[key] + cross[key] == n+2
    print(f"Passed {small} small partitions, 800 larger samples and 63 sharpness cases.")


if __name__ == "__main__":
    main()
