"""Try to falsify the MO 378236 statement using the geometric definition.

Exhaustive at n=1,...,8, including every ordered pair of partitions of n.
No Lean, formula recurrence, lookup table, or existing enumeration is used.
"""
from collections import Counter
from itertools import permutations, product
from math import comb, factorial, prod


def cycles(p):
    seen = set()
    result = []
    for start in range(len(p)):
        if start in seen:
            continue
        x = start
        vertices = []
        while x not in seen:
            vertices.append(x)
            seen.add(x)
            x = p[x]
        assert x == start
        result.append(vertices)
    return result


def geometric_nc(blocks):
    # Each block starts at its least label. Its permutation must follow
    # the increasing cyclic ordering around the polygon.
    if any(v != sorted(v) for v in blocks):
        return False
    # Edges of different blocks intersect in their interiors exactly
    # when their endpoints alternate in circular order.
    edges = []
    for v in blocks:
        for i, t in enumerate(v):
            l, r = sorted((t, v[i - 1]))
            if any(l < a < r < b or a < l < b < r for a, b in edges):
                return False
        edges.extend(sorted((t, v[i - 1])) for i, t in enumerate(v))
    return True


def profile(blocks, n):
    sizes = Counter(map(len, blocks))
    return tuple(sizes[d] for d in range(1, n + 1))


def profiles(n):
    # Parametrize all nonnegative arrays with weighted sum n directly.
    def generate(d, remainder):
        if d == 1:
            yield (remainder,)
        else:
            for count in range(remainder // d + 1):
                for smaller in generate(d - 1, remainder - count * d):
                    yield smaller + (count,)

    return list(generate(n, n))


def check(n):
    counts = Counter()
    by_k = Counter()
    for g in permutations(range(n)):
        # The inverse forward rotation acts on the images of g.
        upper = cycles(g)
        lower = cycles(tuple((v - 1) % n for v in g))
        geometric = geometric_nc(upper)
        assert len(upper) + len(lower) <= n + 1, (n, g)
        assert geometric == (len(upper) + len(lower) == n + 1), (n, g)
        if geometric:
            counts[profile(upper, n), profile(lower, n)] += 1
            by_k[len(upper)] += 1
    valid_profiles = profiles(n)
    assert len(set(valid_profiles)) == len(valid_profiles)
    for a, b in product(valid_profiles, repeat=2):
        k, ell = sum(a), sum(b)
        actual = counts.get((a, b), 0)
        if k + ell == n + 1:
            lhs = actual * prod(map(factorial, a + b))
            rhs = n * factorial(k - 1) * factorial(ell - 1)
            assert lhs == rhs, (n, a, b, actual, lhs, rhs)
        else:
            assert actual == 0, (n, a, b, actual)
    assert all(a in valid_profiles and b in valid_profiles for a, b in counts)
    for k in range(1, n + 1):
        assert by_k[k] * n == comb(n, k) * comb(n, k - 1), (n, k)
    print(n, factorial(n), len(valid_profiles) ** 2, len(counts), sum(counts.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("n permutations ordered_profile_pairs nonempty_pairs NC")
    for size in range(1, 9):
        check(size)
