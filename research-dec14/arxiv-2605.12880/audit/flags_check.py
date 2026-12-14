"""Finite checks for the word specialization and changes of orientation. Stdlib only.
Run with python3 flags_check.py [maximum total dimension, default 6].
Compare the predicted I to an independent flag-resolution calculation of its entries.
"""

from collections import Counter
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from sys import argv


def swap(w, i):
    return w[:i] + (w[i + 1], w[i]) + w[i + 2 :]


def length(w):
    return sum(a > b for j, a in enumerate(w) for b in w[j + 1 :])


def bruhat_key(w):
    return tuple(x for j in range(1, len(w)) for x in sorted(w[:j]))


def subvec(a, b):
    return all(x <= y for x, y in zip(a, b))


def kl(n):
    S = sorted(permutations(range(n)), key=length)
    keys = [bruhat_key(w) for w in S]
    L = list(map(length, S))
    indices = {w: i for i, w in enumerate(S)}
    low = [{j for j in range(i + 1) if subvec(keys[j], keys[i])} for i in range(len(S))]
    upp = [set() for _ in S]
    for i, js in enumerate(low):
        for j in js:
            upp[j].add(i)
    # P[u,v] via R-polynomials, exactly as in the target statement.
    # B is a Kronecker substitution.  Every R has l1 norm <= 3^length(v)
    # by its recurrence. The bound checked below makes readback and
    # the complete polynomial identity exact, with no possible carries.
    B = 1 << 64

    @cache
    def R(i, j):
        if i == j:
            return 1
        if i not in low[j]:
            return 0
        k = next(k for k in range(n - 1) if S[j][k] > S[j][k + 1])
        a, b = indices[swap(S[i], k)], indices[swap(S[j], k)]
        if L[a] < L[i]:
            return R(a, b)
        return B * R(a, b) + (B - 1) * R(i, b)

    one = []
    largest = 0
    for j in range(len(S)):
        P = {j: 1}
        vals = {j: 1}
        for i in sorted(low[j] - {j}, reverse=True):
            d = L[j] - L[i]
            rhs = sum(R(i, k) * P[k] for k in upp[i] & low[j] if k != i)
            digits = [((-rhs) >> (64 * t)) % B for t in range((d + 1) // 2)]
            P[i] = sum(a << (64 * t) for t, a in enumerate(digits))
            vals[i] = sum(digits)
            largest = max(largest, vals[i])
            assert P[i] + rhs == sum(a << (64 * (d - t)) for t, a in enumerate(digits))
        one.append(vals)
    assert (len(S) * 3 ** max(L) + 2) * max(1, largest) * 2 < B
    # Check the signed w0 formula on every pair.
    rev = [indices[tuple(n - 1 - x for x in w)] for w in S]
    for j in range(len(S)):
        for i in low[j]:
            assert sum(
                (-1) ** (L[j] - L[k]) * one[k][i] * one[rev[k]][rev[j]]
                for k in upp[i] & low[j]
            ) == (i == j)
    return S, one


@cache
def words(Q, M):
    """Delete individual coordinate lines. Q=0 right, Q=1 left."""
    if not M:
        return Counter({(): 1})
    v = Counter()
    for j, (a, b) in enumerate(M):
        for t in range(a, b):
            if (a < t and not Q[t - 1]) or (t + 1 < b and Q[t]):
                continue
            rest = list(M[:j] + M[j + 1 :])
            if a < t:
                rest.append((a, t))
            if t + 1 < b:
                rest.append((t + 1, b))
            for w, m in words(Q, tuple(sorted(rest))).items():
                v[(t,) + w] += m
    return v


def partitions(n, maximum):
    if n == 0:
        yield ()
    for k in range(min(n, maximum), 0, -1):
        for p in partitions(n - k, k):
            yield (k,) + p


@cache
def pieri(lengths):
    if not lengths:
        return Counter({(): 1})
    s = Counter()
    for lam, a in pieri(lengths[:-1]).items():
        n = sum(lengths)
        for mu in partitions(n, n):
            if len(mu) not in (len(lam), len(lam) + 1):
                continue
            if all(
                mu[i] >= l >= (mu[i + 1] if i + 1 < len(mu) else 0)
                for i, l in enumerate(lam)
            ):
                s[mu] += a
    return s


def addto(out, inp, a):
    for k, x in inp.items():
        out[k] += a * x
        if out[k] == 0:
            del out[k]


@cache
def ribbons(Q, M):
    # Independent row-product inclusion-exclusion, allowing repeated lengths.
    if not M:
        return Counter({(): 1})
    (a, b), rest = M[0], M[1:]
    up = [t + 1 for t in range(a, b - 1) if Q[t]]
    res = Counter()
    for mask in product((0, 1), repeat=len(up)):
        cuts = [a] + [v for h, v in zip(mask, up) if h] + [b]
        L = tuple(y - x for x, y in zip(cuts, cuts[1:]))
        for R, c in ribbons(Q, rest).items():
            res[tuple(sorted(L + R))] += c * (-1) ** mask.count(0)
    return Counter({k: v for k, v in res.items() if v})


@cache
def direct_fillings(steps, n):
    # Three variables encoded as (1,t,t^(n+1)). At fixed degree <= n this
    # retains every coefficient. Each up step is a strict decrease.
    out = Counter()
    for labels in product(range(3), repeat=len(steps) + 1):
        if all((a > b) == rev for a, b, rev in zip(labels, labels[1:], steps)):
            out[labels.count(1) + (n + 1) * labels.count(2)] += 1
    return tuple(out[i] for i in range(max(out, default=-1) + 1))


@cache
def fill_product(shapes, n):
    f = (1,)
    for steps in shapes:
        f = times(f, direct_fillings(steps, n))
    return f


def hom(Q, X, Y):
    # Linear maps are one scalar on the overlap. Test commutativity on the boundary.
    a, b = X
    c, d = Y
    if max(a, c) >= min(b, d):
        return 0
    for t, rev in enumerate(Q):
        u, v = (t + 1, t) if rev else (t, t + 1)
        if a <= u < b and c <= v < d and ((a <= v < b) != (c <= u < d)):
            return 0
    return 1


def plus(p, q, sign=1):
    out = [
        (p[i] if i < len(p) else 0) + sign * (q[i] if i < len(q) else 0)
        for i in range(max(len(p), len(q)))
    ]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def times(p, q):
    if not p or not q or p == (0,) or q == (0,):
        return ()
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return tuple(out)


def reverse(p, d):
    assert len(p) <= d + 1
    return plus((), (0,) * (d + 1 - len(p)) + p[::-1])


def lowquotient(p, q, length):
    coeff = []
    for i in range(length):
        term = (p[i] if i < len(p) else 0) - sum(
            q[j] * coeff[i - j] for j in range(1, min(i + 1, len(q)))
        )
        x, r = divmod(term, q[0])
        assert r == 0
        coeff.append(x)
    return plus((), tuple(coeff))


@cache
def multis(d):
    if not any(d):
        return ((),)
    a = next(j for j, k in enumerate(d) if k)
    seq = list(d)
    out = set()
    for b in range(a + 1, len(d) + 1):
        if not seq[b - 1]:
            break
        seq[b - 1] -= 1
        for tail in multis(tuple(seq)):
            out.add(tuple(sorted(((a, b),) + tail)))
    return tuple(sorted(out))


def geometric_stalks(d, Q, orbits):
    """Independent ordinary IC algorithm using flags, support and duality."""
    assert set(multis(d)) == set(orbits)
    r = len(d)
    intervals = tuple((a, b) for a in range(r) for b in range(a + 1, r + 1))

    @cache
    def h(X, Y):
        return hom(Q, X, Y)

    @cache
    def hv(M):
        return tuple(sum(h(X, Y) for Y in M) for X in intervals)

    @cache
    def lookup(e):
        ans = {hv(M): M for M in multis(e)}
        assert len(ans) == len(multis(e))
        return ans

    @cache
    def kernels(M, t):
        # The first quotient is a line at t. Each projective coordinate
        # stratum is a torus, and rescaling summands trivializes the family.
        eligible = [
            (a, b)
            for a, b in M
            if a <= t < b and (a == t or Q[t - 1]) and (b == t + 1 or not Q[t])
        ]
        e = tuple(sum(a <= j < b for a, b in M) - (j == t) for j in range(r))
        out = {}
        for mask in product((False, True), repeat=len(eligible)):
            if not any(mask):
                continue
            support = [Y for Y, x in zip(eligible, mask) if x]
            dims = tuple(
                dim - int(X[0] <= t < X[1] and any(h(X, Y) for Y in support))
                for X, dim in zip(intervals, hv(M))
            )
            K = lookup(e)[dims]
            torus = (1,)
            for _ in range(len(support) - 1):
                torus = times(torus, (-1, 1))
            out[K] = plus(out.get(K, ()), torus)
        return out

    @cache
    def fiber(M, w):
        # Hodge-Deligne polynomial, q=uv. Affine paving identifies its
        # coefficients with even Betti numbers for the full fiber.
        if not w:
            return (1,)
        if w not in words(Q, M):
            return ()
        out = ()
        for K, f in kernels(M, w[0]).items():
            out = plus(out, times(f, fiber(K, w[1:])))
        assert sum(out) == words(Q, M)[w] and min(out) >= 0
        return out

    dim = [sum(x * x for x in d) - sum(h(X, Y) for X in M for Y in M) for M in orbits]
    order = sorted(range(len(orbits)), key=dim.__getitem__)
    # For each target pick an incidence map whose unique top-dimensional
    # image orbit is that target. Its proper irreducible image is the closure.
    seen = {}
    for i in order:
        for w in words(Q, orbits[i]):
            seen.setdefault(w, set()).add(i)
    choices = {}
    for w, seen_ids in seen.items():
        maxdim = max(dim[i] for i in seen_ids)
        top = [i for i in seen_ids if dim[i] == maxdim]
        assert len(top) == 1
        choices.setdefault(top[0], w)
    assert len(choices) == len(orbits)
    I = [[() for _ in order] for _ in order]
    for j in order:
        w = choices[j]
        y = sum(x * (x - 1) // 2 for x in d) + sum(
            (v == u + 1 and not Q[u]) or (u == v + 1 and Q[v])
            for i, u in enumerate(w)
            for v in w[i + 1 :]
        )
        m = {j: fiber(orbits[j], w)}
        assert m[j] and reverse(m[j], y - dim[j]) == m[j]
        I[j][j] = (1,)
        for i in reversed(order):
            if i == j or i not in seen[w]:
                continue
            p = fiber(orbits[i], w)
            for k, mu in m.items():
                if k != j and I[i][k]:
                    p = plus(p, times(mu, I[i][k]), -1)
            assert p and min(p) >= 0
            delta = dim[j] - dim[i]
            anti = plus(p, reverse(p, y - dim[i]), -1)
            I[i][j] = lowquotient(anti, m[j], (delta + 1) // 2)
            assert I[i][j] and I[i][j][0] == 1 and min(I[i][j]) >= 0
            m[i] = plus(p, times(m[j], I[i][j]), -1)
            assert all(x >= 0 for x in m[i]) and m[i] == reverse(m[i], y - dim[i])
    h.cache_clear()
    hv.cache_clear()
    lookup.cache_clear()
    kernels.cache_clear()
    fiber.cache_clear()
    return [[sum(p) for p in row] for row in I]


def check(d, S, P, stats):
    n = sum(d)
    m = len(d)
    c = tuple(j for j in reversed(range(m)) for _ in range(d[j]))
    reps = {}
    ids = {}
    maxima = []
    for j, w in enumerate(S):
        # A double coset is specified by the multiset of pairs of endpoint values.
        pairs = tuple(sorted((c[x], c[i] + 1) for i, x in enumerate(w)))
        ids[j] = pairs
        reps[pairs] = j
    for pair, j in reps.items():
        if all(a <= b for a, b in pair):
            maxima.append(j)
    maxima.sort()
    for j in maxima:
        for i, couple in ids.items():
            assert P[j].get(i, 0) == P[j].get(reps[couple], 0)
            if i in P[j]:
                assert all(a <= b for a, b in couple)
    orbits = [tuple((a, b) for a, b in ids[j] if a < b) for j in maxima]
    assert len(set(orbits)) == len(maxima)
    E = tuple(0 for _ in range(m - 1))
    v0 = [words(E, M) for M in orbits]
    heads = [max(v) for v in v0]
    assert len(set(heads)) == len(orbits)
    for i, M in enumerate(orbits):
        assert v0[i][heads[i]] == prod(factorial(k) for k in Counter(M).values())
    order = sorted(range(len(orbits)), key=heads.__getitem__, reverse=True)
    T = [[P[j].get(i, 0) for j in maxima] for i in maxima]
    Sright = [pieri(tuple(sorted(b - a for a, b in M))).copy() for M in orbits]
    for i in reversed(range(len(orbits))):
        for j in range(i + 1, len(orbits)):
            if T[i][j]:
                addto(Sright[i], Sright[j], -T[i][j])
        assert all(x > 0 for x in Sright[i].values())
    intervals = [(a, b) for a in range(m) for b in range(a + 1, m + 1)]
    for Q in product((0, 1), repeat=m - 1):
        IQ = []
        for i, M in enumerate(orbits):
            rem = words(Q, M).copy()
            coords = Counter()
            for j in order:
                x, y = divmod(rem.get(heads[j], 0), v0[j][heads[j]])
                assert y == 0
                if x:
                    addto(rem, v0[j], -x)
                    coords[j] = x
            assert not rem
            spec = Counter()
            for j, x in coords.items():
                spec[tuple(sorted(b - a for a, b in orbits[j]))] += x
            assert Counter({k: v for k, v in spec.items() if v}) == ribbons(Q, M)
            lhs = fill_product(tuple(Q[a : b - 1] for a, b in M), n)
            rhs = ()
            for lengths, coeff in spec.items():
                rows = tuple((0,) * (size - 1) for size in lengths)
                rhs = plus(rhs, times((coeff,), fill_product(rows, n)))
            assert lhs == rhs
            row = [
                sum(x * T[j][k] for j, x in coords.items()) for k in range(len(orbits))
            ]
            assert min(row) >= 0
            IQ.append(row)
        homs = [[sum(hom(Q, X, Y) for Y in M) for X in intervals] for M in orbits]
        ideals = {
            frozenset(i for i, h in enumerate(homs) if subvec(g, h)): k
            for k, g in enumerate(homs)
        }
        assert len(ideals) == len(orbits)
        IC = geometric_stalks(d, Q, orbits)
        matched = set()
        for j, col in enumerate(zip(*IQ)):
            key = frozenset(i for i, c in enumerate(col) if c)
            k = ideals[key]
            assert k not in matched and col[k] == 1
            if len(key) == len(orbits):
                assert set(col) == {1}
            if len(set(Q)) <= 1:
                assert col == tuple(row[k] for row in T)
            assert col == tuple(row[k] for row in IC), (d, Q, j, k, col, IC)
            matched.add(k)
        stats["orientations"] += 1
        stats["orbits"] += len(orbits)
        stats["nontrivial entries"] += sum(x > 1 for row in IQ for x in row)
        if len(set(Q)) > 1:
            stats["mixed"] += 1
            stats["mixed entries >1"] += sum(x > 1 for row in IQ for x in row)
        stats["largest"] = max(stats["largest"], max(map(max, IQ)))
    ribbons.cache_clear()
    words.cache_clear()


def compositions(n):
    if n == 0:
        yield ()
    for k in range(1, n + 1):
        for v in compositions(n - k):
            yield (k,) + v


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions execute.")
    total = Counter()
    for n in range(1, int(argv[1]) + 1 if len(argv) > 1 else 7):
        S, P = kl(n)
        stats = Counter()
        for d in compositions(n):
            check(d, S, P, stats)
        # Disconnected supports with zero vertices, avoiding unnecessary padding.
        if n == 6:
            for d in [(1, 2, 0, 2, 1), (2, 0, 0, 1, 2, 1), (0, 2, 2, 2, 0)]:
                check(d, S, P, stats)
        print(n, dict(stats), flush=True)
        largest = max(total["largest"], stats["largest"])
        total.update(stats)
        total["largest"] = largest
    print("total", dict(total))
