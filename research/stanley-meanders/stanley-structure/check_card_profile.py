"""Check one-card counting and time evolution against finite matching enumeration."""

from collections import Counter
from itertools import combinations
from math import comb


def catalan(n):
    return comb(2 * n, n) // (n + 1)


def noncrossing_matchings(n):
    for openings in combinations(range(2 * n), n):
        opening_set = set(openings)
        stack = []
        partner = [None] * (2 * n)
        for i in range(2 * n):
            if i in opening_set:
                stack.append(i)
            elif stack:
                j = stack.pop()
                partner[i], partner[j] = j, i
            else:
                break
        else:
            yield partner


def verify(n):
    matchings = list(noncrossing_matchings(n))
    assert len(matchings) == catalan(n)
    weights = [catalan(j) * catalan(n - 1 - j) for j in range(n)]
    for x in range(2 * n):
        observed = Counter(m[x] for m in matchings)
        sign = 1 if x % 2 == 0 else -1
        assert observed == {
            ((x + sign * (2 * j + 1)) % (2 * n)): w
            for j, w in enumerate(weights)
        }
    counts = Counter({0: 1})
    formula = [1] + [0] * (n - 1)
    for t in range(1, 5):
        after = Counter()
        for x, ways in counts.items():
            for m in matchings:
                after[m[x]] += ways
        counts = after
        sign = 1 if t % 2 else -1
        formula = [
            sum(w * formula[(i - sign * j) % n] for j, w in enumerate(weights))
            for i in range(n)
        ]
        assert formula == [counts[2 * i + t % 2] for i in range(n)]
    print(f"n={n}: all {len(matchings)} matchings, all starting vertices, four steps OK")


if __name__ == "__main__":
    for size in range(1, 9):
        verify(size)
