#!/usr/bin/env python3
"""Independent exact check of the equioriented support theorem through total degree 7.

Uses only Python’s standard library. Run with assertions enabled. Positions and
permutations in diagnostic output start at zero. Counts are by normalized input.
"""
from collections import Counter
from itertools import product, permutations, combinations
from functools import lru_cache

cache = lru_cache(None)


def parts(n, k=999):
    if n == 0:
        yield ()
    for i in range(min(n, k), 0, -1):
        for r in parts(n - i, i):
            yield (i,) + r


def dec(xs):
    return tuple(sorted((k for k in xs if k), reverse=True))


@cache
def length(p):
    return sum(i > j for i, j in combinations(p, 2))


def swap(p, i):
    return p[:i] + (p[i + 1], p[i]) + p[i + 2 :]


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def add(d, k, f, m=0, c=1):
    g = d.setdefault(k, [])
    if m + len(f) > len(g):
        g.extend([0] * (m + len(f) - len(g)))
    for i, x in enumerate(f):
        g[i + m] += c * x


@cache
def cell(v):
    """Column of P at v by multiplication of C'_{vs} by C'_s."""
    if not length(v):
        return {v: [1]}
    i = next(i for i in range(len(v) - 1) if v[i] > v[i + 1])
    vs = swap(v, i)
    prev = cell(vs)
    result = {}
    for u, f in prev.items():
        shift = int(u[i] > u[i + 1])
        add(result, u, f, shift)
        add(result, swap(u, i), f, shift)
    for z, f in prev.items():
        delta = length(vs) - length(z)
        if z[i] < z[i + 1] or delta % 2 == 0 or len(f) * 2 != delta + 1:
            continue
        for u, g in cell(z).items():
            add(result, u, g, (delta + 1) // 2, -f[-1])
    for u, f in result.items():
        while f and not f[-1]:
            f.pop()
        assert (
            f
            and f[0] == 1
            and min(f) >= 0
            and (u == v or 2 * (len(f) - 1) < length(v) - length(u))
        ), (u, v, f)
    assert result[v] == [1]
    return result


def hom_to_schur(D):
    """Invert Jacobi–Trudi determinants in descending lexicographic order."""
    out = {}
    for t in parts(D):
        det = Counter()
        for p in permutations(range(len(t))):
            a = tuple(j + p[i] - i for i, j in enumerate(t))
            if min(a) >= 0:
                det[dec(a)] += (-1) ** length(p)
        assert det.pop(t) == 1
        a = Counter({t: 1})
        for u, w in det.items():
            assert u in out
            for y, e in out[u].items():
                a[y] -= w * e
        assert min(a.values()) >= 0
        out[t] = {u: w for u, w in a.items() if w}
    return out


def dominates(l, m):
    return all(sum(l[:i]) >= sum(m[:i]) for i in range(1, len(m) + 1))


def moved(l, m):
    return sum(abs(x - y) for x, y in zip(l + (0,) * len(m), m + (0,) * len(l))) == 2


def maximal(c, w):
    inv = inverse(w)
    return all(
        c[i] != c[i + 1] or w[i] > w[i + 1] and inv[i] > inv[i + 1]
        for i in range(len(c) - 1)
    )


def labels(k, alphabet):
    """Normalize the last content to 0 and use 2 for any gap of size at least 2."""
    for gaps in product(alphabet, repeat=k - 1):
        yield tuple(sum(gaps[i:]) for i in range(k))


def run(maxD):
    """Invert each matrix indexed by feasible double-coset maxima and verify support."""
    stats = Counter()
    for D in range(1, maxD + 1):
        h = hom_to_schur(D)
        G = sorted(permutations(range(D)), key=length)
        count = Counter()
        for c in labels(D, range(3)):
            valid = [
                (w, dec(c[i] + 1 - c[j] for i, j in enumerate(w)))
                for w in G
                if all(c[i] + 1 >= c[j] for i, j in enumerate(w)) and maximal(c, w)
            ]
            count["vectors"] += 1
            r = {w: Counter(h[s]) for w, s in valid}
            for w, s in reversed(valid):
                support = {p: a for p, a in r[w].items() if a}
                count["simple"] += 1
                count["terms"] += len(support)
                assert support and min(support.values()) > 0
                least = [a for a in support if all(dominates(b, a) for b in support)]
                greatest = [a for a in support if all(dominates(a, b) for b in support)]
                assert (
                    least == [s]
                    and len(greatest) == 1
                    and support[s] == support[greatest[0]] == 1
                )
                for a in support:
                    up = [b for b in support if moved(a, b) and dominates(b, a)]
                    down = [b for b in support if moved(a, b) and dominates(a, b)]
                    assert bool(up) == (a != greatest[0]) and bool(down) == (a != s), (
                        a,
                        c,
                        w,
                        support,
                    )
                    if up and all(
                        any(
                            dominates(b, t) and dominates(t, a) and t != a and t != b
                            for t in h
                        )
                        for b in up
                    ):
                        if not stats["noncover"] and not count["noncover"]:
                            print("Forced noncover", c, w, support, a, up)
                        count["noncover"] += 1
                if len(s) < D:
                    count["empty"] += 1
                if len(set(c)) < D:
                    count["singular"] += 1
                if any(c[i] - c[i + 1] == 2 for i in range(D - 1)):
                    count["gaps"] += 1
                if any(i > j > k for i, j, k in combinations(w, 3)):
                    count["321"] += 1
                for u, f in cell(w).items():
                    if u not in r or u == w:
                        continue
                    mult = sum(f)
                    if mult > 1:
                        count["nonunit-kl"] += 1
                    for p, a in support.items():
                        r[u][p] -= mult * a
        assert all(g == [1] for g in cell(tuple(reversed(range(D)))).values())
        print(D, dict(count), flush=True)
        stats += count
    print("Totals", dict(stats))


if __name__ == "__main__":
    assert cell((2, 3, 0, 1))[(0, 1, 2, 3)] == [1, 1]
    assert cell((3, 1, 2, 0))[(0, 1, 2, 3)] == [1, 1]
    run(7)
