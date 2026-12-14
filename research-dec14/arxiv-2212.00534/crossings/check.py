"""Independent finite diagnostics for the open-meander paper. No dependencies."""
from functools import cache
from itertools import product
from math import sin, cos, pi, sqrt
from fractions import Fraction


@cache
def diagram(u):
    st = []
    mates = [-1] * len(u)
    for i, x in enumerate(u):
        if x == 1:
            st.append(i)
        elif st:
            j = st.pop()
            mates[i] = j
            mates[j] = i
    return tuple(mates)


@cache
def row(u, color):
    h = [0]
    for x in u:
        h.append(h[-1] + x)
    left = right = 0
    links = []
    for i in range(color, len(h), 2):
        if h[i] == min(h[:i + 1]):
            left |= 1 << i
        if h[i] == min(h[i:]):
            right |= 1 << i
        for j in range(i + 2, len(h), 2):
            if h[i] == h[j] == min(h[i:j + 1]):
                links.append((1 << i) | (1 << j))
    return left, right, tuple(links)


@cache
def green(u, d, color, strict=False):
    a, _, f = row(u, color)
    _, b, g = row(d, color)
    if strict:
        a &= ~(1 << len(u))
        b &= ~1
    while True:
        t = a
        for e in f + g:
            if a & e:
                a |= e
        if t == a:
            return bool(a & b)


@cache
def ranks(p, q):
    """Trace paths, ignoring the choices of left and right at each raw end."""
    up = [j for j, k in enumerate(p) if k == -1]
    dn = [j for j, k in enumerate(q) if k == -1]
    pairs = []
    for x, j in enumerate(up, 1):
        while q[j] >= 0:
            j = p[q[j]]
            if j < 0:
                break
        if j >= 0:
            pairs.append((x, dn.index(j) + 1))
    v = [0] + [x for x, _ in pairs] + [len(up) + 1]
    w = [0] + [y for _, y in pairs] + [len(dn) + 1]
    assert all(b > a and (b - a) % 2 for t in (v, w) for a, b in zip(t, t[1:]))
    return tuple(pairs)


def crossing_count(u, d):
    p, q = diagram(u), diagram(d)
    m = (p.count(-1) - sum(u)) // 2
    n = (q.count(-1) - sum(d)) // 2
    pairs = ranks(p, q)
    return sum(x <= m and y > n for x, y in pairs)


def check_box(L):
    words = list(product((-1, 1), repeat=L))
    counts = [0, 0, 0, 0]
    for u, d in product(words, repeat=2):
        a, b = green(u, d, 0), green(d, u, 0)
        h = crossing_count(u, d)
        assert a != green(d, u, 1) and b != green(u, d, 1)
        assert (h > 0) == (a and not b)
        counts[0] += a
        counts[1] += a and b
        counts[2] += h > 0
        counts[3] += h >= 2
        for col in (0, 1):
            weak = green(u, d, col)
            hard = green(u, d, col, True)
            if weak != hard:
                assert weak
                w = d if col == 0 else tuple(-i for i in reversed(u))
                assert min(sum(w[:k]) for k in range(1, L + 1)) > 0
    assert 2 * counts[0] == 4**L
    assert counts[1] == (1, 14, 208, 3158, 48520, 751112)[L // 2]
    print("sites", L, "words", 4**L, "A, A&B, H, 2+ crossings", *counts)


def check_monotone(L):
    words = list(product((-1, 1), repeat=L))
    for col in (0, 1):
        for u, d in product(words, repeat=2):
            for i in range(L + 1):
                # If i is a boundary only the interior sign changes.
                old = (1, -1) if i % 2 == col else (-1, 1)
                if i > 0 and u[i - 1] != old[0]:
                    continue
                if i < L and u[i] != old[1]:
                    continue
                w = tuple(-s if j in (i - 1, i) else s for j, s in enumerate(u))
                for strict in (False, True):
                    assert green(u, d, col, strict) <= green(w, d, col, strict)
                    assert green(d, u, col, strict) <= green(d, w, col, strict)
        for k in range(1, L + 1):
            groups = {}
            for u in words:
                p = diagram(u[:k])
                i = (p.count(-1) - sum(u[:k])) // 2
                groups.setdefault((p, u[k:]), {})[i] = u
            for (p, _), group in groups.items():
                a = p.count(-1)
                assert len(group) == a + 1
                for d in words:
                    v = [green(group[i], d, col) for i in range(a + 1)]
                    t = a + 1 - sum(v)
                    assert v == [False]*t + [True]*(a + 1 - t)
                    assert sum((2*i-a)*s for i, s in enumerate(v)) == t*(a+1-t)
    print("prefix thresholds, all interior and boundary swaps pass at", L)


def check_chain(N, dummy):
    """Integer transition counts on the full two-row sign cube."""
    M = N + dummy
    L = N - (N % 2 == 0)
    words = list(product((-1, 1), repeat=N))
    index = {x: j for j, x in enumerate(words)}
    B = len(words)
    neighbors = []
    for j, w in enumerate(words):
        t = [j]*dummy + [index[w[:-1]+(-w[-1],)]]
        for k in range(N - 1):
            t.append(index[w[:k]+(w[k+1], w[k])+w[k+2:]])
        neighbors.append(t)
    h = [sum(w) for w in words]
    a = [int(green(w[:L], v[:L], 0)) for w, v in product(words, repeat=2)]
    g, f = h[:], a[:]
    H = [(j + .5)*pi/N for j in range(N)]
    lam = [1 - (1-cos(t))/M for t in H]
    pm = [1/(2*N*N*sin(t/2)**2) for t in H]
    def proj(w):
        return sqrt(2/N)*sum(x*cos((i+.5)*H[0]) for i, x in enumerate(w))
    vu = [proj(w) for w in words]
    e0 = sum(x*vu[i//B] for i, x in enumerate(a)) / B**2
    e1 = sum(x*vu[i%B] for i, x in enumerate(a)) / B**2
    amp = e0*e0 + e1*e1
    den = 1
    for t in range(2*N**3 + 1):
        c = Fraction(sum(x*y for x,y in zip(g, h)), B*N*den)
        p = Fraction(sum(x*y for x,y in zip(f, a)), B*B*den)
        assert abs(float(c)-sum(w*l**t for w,l in zip(pm,lam))) < 1e-12
        if N >= 4:
            assert abs(float(p)-.25-amp*lam[0]**t) <= (.25-amp)*lam[0]**(2*t)+1e-12
        if t == 0:
            assert c == 1 and p == Fraction(1, 2)
        g = [M*g[i]+sum(g[k] for k in ns) for i,ns in enumerate(neighbors)]
        f = [sum(f[k*B+j] for k in neighbors[i])+sum(f[i*B+k] for k in neighbors[j])
             for i in range(B) for j in range(B)]
        den *= 2*M
    print("transition counts N", N, "dummy", dummy, "times 0..", t,
          "last endpoint, joint crossing, amplitude", *(f"{v:.8f}" for v in (float(c),float(p),amp)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in (1, 3, 5, 7, 9):
        check_box(n)
        if n <= 7:
            check_monotone(n)
    for n in range(2, 6):
        for d in (0, 1):
            check_chain(n, d)

