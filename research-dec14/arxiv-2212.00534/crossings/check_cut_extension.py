"""Direct Dyck tests of allowed cut increments, after restricting to the box."""
from itertools import product
from defects import crossing


def flips(w, lo, hi):
    u = []
    for i in range(lo, hi):
        if w[i] > 0:
            u.append(i)
        elif u:
            u.pop()
    if not u:
        return None
    t = u[0]
    return w[:t]+(-1,)+w[t+1:]


def run(n, p, strict):
    # Reflection with row exchange reduces lower decrements to upper increments.
    intervals = [(l, r) for l in range(n) for r in range(l+1, n+1)
                 if l == 0 or r == n]
    if strict:
        intervals = [(l, r) for l, r in intervals if (r == n if p else l == 0)]
    words = list(product((-1, 1), repeat=n))
    signs = {w: dict(zip(range(p+1, p+n+1), w)) for w in words}
    rows = {u: sum(crossing((signs[u], signs[d]), p, p+n, strict) << j
                   for j, d in enumerate(words)) for u in words}
    visits = 0
    for u in words:
        for l, r in intervals:
            v = flips(u, l, r)
            if v is not None:
                assert not (rows[u] & ~rows[v])
                visits += len(words)
    print(n, p, int(strict), visits, flush=True)


for n in (1, 3, 5, 7):
    for p in (0, 1):
        for strict in (False, True):
            run(n, p, strict)
