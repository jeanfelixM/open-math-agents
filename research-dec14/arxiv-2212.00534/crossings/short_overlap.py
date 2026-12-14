"""Exact certificate for overlapping, nonnested meander boxes.

Python 3.10+ and the standard library suffice. Run `python3 short_overlap.py`.
The optional argument sets a smaller maximum number of shared sites.
Each profile is stored as a bit set with one bit per shared sign assignment.
"""
from collections import defaultdict
from functools import cache
from math import comb
import sys


@cache
def noncrossing(n):
    """Block labels are their minimal elements, starting at zero."""
    if n == 0:
        return [()]
    result = []
    # The next element of zero's block is t+1, or there is none if t=n-1.
    for t in range(n):
        for a in noncrossing(t):
            for b in noncrossing(n-t-1):
                result.append((0,) + tuple(x+1 for x in a)
                              + tuple(x+t+1 if x else 0 for x in b))
    assert len(result) == len(set(result)) == comb(2*n, n)//(n+1)
    return result


def join(z, i, j):
    a, b = z[i], z[j]
    if a > b:
        a, b = b, a
    if a != b:
        for h in range(len(z)):
            if z[h] == b:
                z[h] = a


def connected(x, y):
    z = list(x)
    for i, j in enumerate(y):
        if i != j:
            join(z, i, j)
    return z[0] == z[-1]


def interface(k, p):
    # p means the final gap is orange, q means the first gap is green.
    q = p ^ (k % 2 == 0)
    a = (k+q)//2                 # upper incoming stubs possible
    b = a-p                      # lower incoming stubs needed
    assert a + b + (1-q) == k
    return q, a, b


def response(k, p, w, defect):
    """Partition of the k+2 interface labels contributed by the suffix."""
    q, a, b = interface(k, p)
    z = list(range(k+2))
    upper = list(range(1, a+1))
    lower = list(range(k, k-b, -1))
    vertex = a+1                  # present only when q=0
    for i in range(k):
        top = (w >> (2*i)) & 1
        bottom = (w >> (2*i+1)) & 1
        if q ^ (i & 1):           # step arrives at a new orange vertex
            vertex = len(z)
            z.append(vertex)
            if top:
                label = upper.pop()
                if not (p and i == k-1 and label <= defect):
                    join(z, vertex, label)
            if bottom and i < k-p:
                join(z, vertex, lower.pop())
        else:                     # outgoing stubs from the current orange vertex
            if top:
                upper.append(vertex)
            if bottom:
                lower.append(vertex)
    if p:
        join(z, vertex, k+1)
    for label in lower:
        if p or label != defect:
            join(z, label, k+1)
    return tuple(z[:k+2])


def profiles(k, p, reflect):
    q, a, b = interface(k, p)
    canonical = tuple(0 if i <= a+1-q else i for i in range(k+2))
    masks = {}                     # False for ordinary, True for exceptional
    N = 1 << (2*k)
    words = range(N)
    if reflect:
        # Reflection with sign reversal and row exchange reverses all stub bits.
        words = [int(f'{w:0{2*k}b}'[::-1], 2) for w in words]
    defects = range(1, a+1) if p else range(k-b+1, k+1)
    for defect in [0, *defects]:
        classes = defaultdict(list)
        for index, word in enumerate(words):
            classes[response(k, p, word, defect)].append(index)
        cells = [(x, sum(1 << i for i in indices))
                 for x, indices in classes.items()]
        for y in noncrossing(k+2):
            if defect and p:
                if any(y[j] != 0 for j in range(1, defect+1)):
                    continue
            if defect and not p:
                if y[defect] != 0:
                    continue
                if any(y[j] != j or y.count(j) != 1 for j in range(defect+1, k+1)):
                    continue
            mask = sum(z for x, z in cells if connected(x, y))
            masks.setdefault(mask, bool(defect and not p))
            if not defect and y == canonical:
                positive = mask
    if k % 2:  # no exterior, including the missing-port rule at the actual corner
        defect = a if p else a+1
        mask = sum(1 << index for index, word in enumerate(words)
                   if connected(response(k, p, word, defect), canonical))
        masks[mask] = False
    return masks, positive


def ballot():
    # For L >= 256 the square-root bound in the proof suffices.
    for length in range(1, 256):
        odd = length & 1
        n = 4 if odd else 3
        a, b = (3, 8) if odd else (7, 16)
        central = comb(length, length//2)
        bad = sum(h * comb(length, (length-h)//2)
                  for h in range(2-odd, min(length, 2*n)+1, 2))
        assert b*length*central**2 >= a*(1 << length)*bad


def check(k, p):
    q, _, _ = interface(k, p)
    left, h = profiles(k, p, False)
    right, t = profiles(k, 1-q, True)
    N = 1 << (2*k)
    a, b = (7, 16) if k % 2 else (3, 8)
    def delta(f, g):
        return N*(f & g).bit_count() - f.bit_count()*g.bit_count()
    common = a*a*delta(h, t)
    rows = [(f, f.bit_count(), exc, a*b*delta(f, t)) for f, exc in left.items()]
    cols = [(g, g.bit_count(), exc, a*b*delta(h, g)) for g, exc in right.items()]
    negative = 0
    minimum = None
    for f, x, i, ft in rows:
        for g, y, j, hg in cols:
            d = N*(f & g).bit_count() - x*y
            negative += d < 0
            value = b*b*d + (ft if j else 0) + (hg if i else 0) + (common if i and j else 0)
            if value < 0:
                raise ArithmeticError((k, p, value, i, j))
            if x and y and x < N and y < N:
                if minimum is None or value < minimum:
                    minimum = value
    print(k, p, len(left), len(right), negative, minimum, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to retain the assertions.')
    ballot()
    print('k p left right negative-before-correction min-nonconstant-after-correction')
    upto = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for k in range(1, upto+1):
        check(k, 1)
        if not k % 2:             # odd k, p=0 follows by reflection and row swap
            check(k, 0)
