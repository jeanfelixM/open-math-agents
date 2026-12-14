"""Exact check for the path extension, supplementing short_overlap.py.

Run with Python 3.10+ and the standard library. The positional argument,
if present, sets the maximum overlap (at most eight). Run short_overlap.py
as well for its ordinary-ordinary profile checks and the h=0 comparison.
"""
from collections import Counter, defaultdict
from functools import cache
from math import comb
from pathlib import Path
import sys

# In the manuscript directory both scripts are side by side.
if not Path(__file__).with_name("short_overlap.py").exists():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wei-fkg-new"))
from short_overlap import connected, interface, join, noncrossing, response

# Cost of compensation in units of 1/64, by depth of the retained mark.
PRICE = {3: (16,), 4: (4, 12), 5: (24, 6), 6: (4, 20, 6),
         7: (28, 11, 2), 8: (4, 24, 7, 6)}


@cache
def cells(k, p, defect):
    classes = defaultdict(list)
    for word in range(4**k):
        classes[response(k, p, word, defect)].append(word)
    return [(x, sum(1 << i for i in indices)) for x, indices in classes.items()]


@cache
def profile(k, p, y, defect):
    return sum(mask for x, mask in cells(k, p, defect) if connected(x, y))


@cache
def priced(k, p):
    """Same profiles as short_overlap.profiles, keeping the cheapest price."""
    q, a, b = interface(k, p)
    canonical = tuple(0 if i <= a+1-q else i for i in range(k+2))
    prices = {}
    defects = range(1, a+1) if p else range(k-b+1, k+1)
    for defect in [0, *defects]:
        for y in noncrossing(k+2):
            if defect and p and any(y[j] for j in range(1, defect+1)):
                continue
            if defect and not p and (y[defect] or any(
                    y[j] != j or y.count(j) != 1 for j in range(defect+1, k+1))):
                continue
            f = profile(k, p, y, defect)
            price = PRICE[k][defect-(k-b)-1] if defect and not p else 0
            prices[f] = min(price, prices.get(f, price))
    if k % 2:
        prices[profile(k, p, canonical, a if p else a+1)] = 0
    return prices, profile(k, p, canonical, 0)


@cache
def tilts(h):
    """Masks for the observed neighboring crossing or its complement."""
    # The first gap is orange, hence the neighbor's last gap is orange iff h is even.
    masks = set(priced(h, int(h % 2 == 0))[0])
    full = (1 << (4**h))-1
    return sorted((masks | {full ^ f for f in masks}) - {0})


def prefix_type(h, word):
    """u,v are reflected heights after h. live records strict lower positivity."""
    top = lower = u = v = 0
    live = True
    for i in range(h):
        # The bit is stub occupancy. On an incoming site 1 is a minus sign.
        top += 2*(((word >> (2*i)) & 1) ^ (i % 2))-1
        lower += 2*(((word >> (2*i+1)) & 1) ^ (i % 2))-1
        live &= lower > 0
        u, v = min(u, top), min(v, lower)
    return top-u, lower-v, live


@cache
def histogram(h):
    groups = defaultdict(list)
    for x in range(4**h):
        groups[prefix_type(h, x)].append(x)
    masks = [sum(1 << x for x in words) for words in groups.values()]
    rows = [tuple((g & mask).bit_count() for mask in masks) for g in tilts(h)]
    return list(groups), rows


def binom(m, i):
    return comb(m, i) if 0 <= i <= m else 0


@cache
def reflected(m, height, cap):
    # Number of continuations with final reflected height <= cap.
    j = (m+cap-height)//2
    return sum(binom(m, j-i) for i in range(cap+1))


@cache
def killed(m, start, end):
    assert (m+start-end) % 2 == 0 and min(start, end) >= 1
    return binom(m, (m+end-start)//2)-binom(m, (m+end+start)//2)


def balance(k, m, kind):
    """64 times the canonical lower bound minus the price upper bound, in counts."""
    u, v, live = kind
    good = reflected(m, u, 1-k%2)*reflected(m, v, k%2)
    cost = 0
    if live:
        for i, price in enumerate(PRICE[k], 1):
            end = 2*i-(1-k%2)
            cost += price*killed(m, v, end)
    return 64*good-(1 << m)*cost


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def shortfalls(k, h):
    """Exact failed pairs (private length, tilt), after coarse ballot bounds.

    Each m of the required parity up to 196 is covered, including either
    195 or 196. For fixed parity all normalized bounds are nondecreasing
    from 195 onward, as proved in the manuscript. A coordinatewise lower
    bound speeds up easy cases. Every inconclusive row is checked exactly.
    """
    categories, rows = histogram(h)
    first = 1-(h+k) % 2
    checks = [(m, [balance(k, m, c) for c in categories])
              for m in range(first, 197, 2)]
    # For m>=3 divide by the positive square of the central binomial
    # coefficient, multiply by 2^24, then round down for a lower bound.
    quick = [min((v[i] << 24)//comb(m, m//2)**2 for m, v in checks if m >= 3)
             for i in range(len(categories))]
    failures = defaultdict(list)
    for mask, row in zip(tilts(h), rows):
        easy = dot(quick, row) >= 0
        for m, v in checks:
            if easy and m >= 3:
                break
            if dot(v, row) < 0:
                failures[m].append(mask)
    return failures


def exterior(k, s, w):
    """Actual literal p=0 profile after s>0 sites from an orange left corner."""
    q, a, b = interface(k, 0)
    assert (s+k) % 2 and s > 0
    z = [0]
    upper, lower = [], []
    vertex = 0
    for i in range(s):
        top = (w >> (2*i)) & 1
        bottom = (w >> (2*i+1)) & 1
        if i % 2:
            vertex = len(z)
            z.append(vertex)
            if top:
                join(z, vertex, upper.pop() if upper else 0)
            if bottom and lower:
                join(z, vertex, lower.pop())
        else:
            if top:
                upper.append(vertex)
            if bottom:
                lower.append(vertex)
    target = len(z)
    z.append(target)
    # Index 0 on the lower stack is the original corner stub, even after joins.
    for i in lower[:max(0, len(lower)-b)]:
        if i != 0:
            join(z, i, target)
    labels = [0]+([0]*a+upper)[-a:]
    if not q:
        labels.append(vertex)
    labels.extend(list(reversed(lower))[:b])
    labels.extend(len(z)+i for i in range(max(0, b-len(lower))))
    labels.append(target)
    labels = [z[i] if i < len(z) else i for i in labels]
    y = tuple(labels.index(i) for i in labels)
    defect = k-b+len(lower) if 0 in lower and len(lower) <= b else 0
    return profile(k, 0, y, defect)


def residuals(k, h, m, masks):
    """Vectors of exact profile multiplicities, after the h-site tilt."""
    s = h+m
    prices, canonical = priced(k, 0)
    words = defaultdict(Counter)
    for x in range(4**s):
        words[exterior(k, s, x)][x % (4**h)] += 1
    # Each profile occurs j times for some h-site prefixes. Store the
    # superlevel masks to sum the multiplicities by intersections.
    levels = {f: [sum(1 << x for x, n in w.items() if n >= j)
                  for j in range(1, max(w.values())+1)] for f, w in words.items()}
    for mask in masks:
        counts = {f: n for f, pages in levels.items()
                  if (n := sum((mask & g).bit_count() for g in pages))}
        assert sum(counts.values()) == mask.bit_count()*4**m
        deficit = sum(prices[f]*n for f, n in counts.items())-64*counts.get(canonical, 0)
        if deficit > 0:
            yield counts


def reflection(k):
    """Bit permutation on a truth table, reversing the 2k input bits."""
    swaps = []
    for i in range(k):
        j = 2*k-1-i
        lower = sum(1 << x for x in range(4**k) if (x >> i) & 1 and not (x >> j) & 1)
        swaps.append(((1 << j)-(1 << i), lower))

    def reverse(x):
        for d, lower in swaps:
            b = (x ^ (x >> d)) & lower
            x ^= b | (b << d)
        return x
    # Every coordinate function must become its mirror under this permutation.
    for i in range(2*k):
        f = sum(1 << x for x in range(4**k) if (x >> i) & 1)
        g = sum(1 << x for x in range(4**k) if (x >> (2*k-1-i)) & 1)
        assert reverse(f) == g
    return reverse


def compare(k, extra):
    """All comparisons beyond the ordinary-ordinary part of short_overlap.py."""
    n = 4**k
    left, H = priced(k, 0)
    right, T = priced(k, k % 2)
    reverse = reflection(k)
    t = reverse(T)

    def delta(f, g):
        return n*(f & g).bit_count()-f.bit_count()*g.bit_count()

    cols = [(reverse(g), j) for g, j in right.items()]
    cols = [(g, j, g.bit_count(), delta(H, g)) for g, j in cols]
    ht = delta(H, t)
    charged = 0
    # Odd k has only one charged side. Even k has reflected symmetry.
    for f, i in left.items():
        if not i:
            continue
        charged += 1
        x, ft = f.bit_count(), delta(f, t)
        for g, j, y, hg in cols:
            if i > j > 0 and k % 2 == 0:
                continue
            v = (4096*(n*(f & g).bit_count()-x*y)
                 +64*i*hg+64*j*ft+i*j*ht)
            if v < 0:
                raise ArithmeticError(("generator", k, i, j, v))

    # Additional tilt vectors are needed only for even k, both sides p=0.
    if extra:
        assert k % 2 == 0 and left == right and H == T
        basis = list(set().union(*(set(row) for row in extra)))
        index = {f: i for i, f in enumerate(basis)}
        rows = [[(index[f], r) for f, r in x.items()] for x in extra]
        ft = [delta(f, t) for f in basis]
        # Against all ordinary and compensated profiles.
        for g, j, y, hg in cols:
            d = [64*delta(f, g)+j*a for f, a in zip(basis, ft)]
            if min(d) < 0:
                for row in rows:
                    if sum(d[i]*r for i, r in row) < 0:
                        raise ArithmeticError(("tilt against generator", k, j))
        # Against every other residual vector, including itself.
        matrix = [[delta(f, g) for f in basis] for g in map(reverse, basis)]
        for i, row in enumerate(rows):
            d = [sum(col[j]*r for j, r in row) for col in matrix]
            for other in rows[:i+1]:
                if sum(d[j]*r for j, r in other) < 0:
                    raise ArithmeticError(("two tilts", k, i))
    print("verified", k, len(left), len(right), charged, len(extra), flush=True)


def main(limit):
    assert 3 <= limit <= 8
    for k in range(3, limit+1):
        extra = []
        for h in range(1, limit+1):
            for m, masks in sorted(shortfalls(k, h).items()):
                rows = list(residuals(k, h, m, masks))
                print("case", k, h, m, len(masks), len(rows), flush=True)
                extra.extend(rows)
        compare(k, extra)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to retain assertions.")
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
