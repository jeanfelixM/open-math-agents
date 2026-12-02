"""Exact finite checks for the structured-core and Cartesian-product arguments."""

from collections import Counter
from itertools import combinations, product
from math import gcd
from random import Random


def sq(a, b):
    return sum((x-y)**2 for x, y in zip(a, b))


def det(u, v):
    return u[0]*v[1] - u[1]*v[0]


def sub(u, v):
    return u[0]-v[0], u[1]-v[1]


def noncollinear(a, b, c):
    return det(sub(b, a), sub(c, a)) != 0


def recover(x, a, b, c):
    u, v = sub(b, a), sub(c, a)
    p = sq(x, a) - sq(x, b) + sq(b, a)
    q = sq(x, a) - sq(x, c) + sq(c, a)
    divisor = 2*det(u, v)
    assert divisor
    assert (x[0]-a[0])*divisor == p*v[1] - q*u[1]
    assert (x[1]-a[1])*divisor == q*u[0] - p*v[0]


def check_cover(A, B):
    m = len(B)
    pinned = {x: [sq(x, b) for b in B] for x in A}
    largest_fiber = max(max(Counter(row).values()) for row in pinned.values())
    covered = set()
    selections = 0
    for row in pinned.values():
        if 2*sum(v in covered for v in row) < m:
            additions = set(row) - covered
            assert 2*len(additions)*largest_fiber >= m
            covered.update(additions)
            selections += 1
    assert selections*m <= 2*len(covered)*largest_fiber
    triples_checked = 0
    for x, row in pinned.items():
        good = [b for b, value in zip(B, row) if value in covered]
        assert 2*len(good) >= m
        success = 0
        for a,b,c in combinations(good, 3):
            if noncollinear(a,b,c):
                recover(x,a,b,c)
                success += 6
        # All input cores here have at most m/4 sites on a line.
        assert 32*success >= m**3
        triples_checked += success//6
    return selections, triples_checked


def corner_check(xs, ys):
    A = list(product(xs, ys))
    n = len(A)
    directions = set()
    for a,b in combinations(A, 2):
        x,y = sub(a,b)
        g = gcd(x,y)
        directions.update(((x//g,y//g),(-y//g,x//g)))
    widths = {t:(0,1) for t in range(2,n//2+1)}
    for x,y in directions:
        projections = sorted(x*a + y*b for a,b in A)
        denom = x*x+y*y
        for t,(num,den) in widths.items():
            val = (projections[n-t]-projections[t-1])**2
            if val*den > num*denom:
                widths[t] = val,denom
    for t,(num,den) in widths.items():
        remaining = [(x,y) for i,x in enumerate(xs,1) for j,y in enumerate(ys,1)
                     if min(i,len(xs)+1-i)*min(j,len(ys)+1-j) >= t]
        assert n-len(remaining) <= 4*sum((t-1)//i for i in range(1,t))
        assert all(sq(a,b)*den <= num for a,b in combinations(remaining,2))
    return len(widths)


def rank_check(rng):
    used_directions = set()
    vectors = []
    d = rng.randint(2, 6)
    while len(vectors) < d:
        x,y = rng.randrange(0,4),rng.randrange(-3,4)
        if (x,y) == (0,0):
            continue
        scale = gcd(x,y)
        v = (x//scale,y//scale)
        if v < (0,0):
            v = (-v[0],-v[1])
        if v not in used_directions:
            used_directions.add(v)
            vectors.append(v)
    sites = {(0,0)}
    scalar_sets = []
    for x,y in vectors:
        coordinates = rng.choice([(0,1),(0,2),(0,1,2),(0,1,3)])
        scalar_sets.append(coordinates)
        sites = {(a+i*x,b+i*y) for a,b in sites for i in coordinates}
    sizes = Counter()
    displacement_sets = {}
    for a,b in combinations(sites,2):
        radius = sq(a,b)
        sizes[radius] += 1
        displacement_sets.setdefault(radius,set()).update([sub(a,b),sub(b,a)])
    ranks = sorted(sizes,reverse=True)
    if len(sites) >= 5:
        assert sizes[ranks[1]] <= min(len(sites),4*d)
    for k,radius in enumerate(ranks,1):
        assert len(displacement_sets[radius]) <= 2*d+8*d*(k-1)**2
    fibers = [Counter(abs(det(v,w)) for w in vectors if w != v) for v in vectors]
    assert sum(sum(m*m for m in row.values()) for row in fibers) <= 3*d*(d-1)
    assert 3*max(len(row) for row in fibers) >= d-1
    for H in range(1,max(map(len,scalar_sets))):
        chosen = [(v,xx[:H+1]) for v,xx in zip(vectors,scalar_sets) if len(xx)>H]
        s = len(chosen)
        if s < 2:
            continue
        columns = [[sorted(det(v,w)*x for x in xx) for w,xx in chosen if w!=v]
                   for v,_ in chosen]
        lower = [0]*s
        for j in range(H):
            rows = [Counter(col[j+1]-col[j] for col in cols) for cols in columns]
            assert sum(sum(m*m for m in row.values()) for row in rows) <= 9*s*(s-1)
            assert 81*sum(len(row)**2 for row in rows) >= s*(s-1)**2
            for i,row in enumerate(rows):
                lower[i] += len(row)*(len(row)+1)//2
        for i,cols in enumerate(columns):
            projection = {0}
            for col in cols:
                projection = {a+b for a in projection for b in col}
            assert len(projection) >= 1+lower[i]
    return len(ranks)


def main():
    rng=Random(132)
    B=list(product(range(4),range(4)))
    assert all(4*sum(not noncollinear(a,b,z) for z in B) <= len(B)
               for a,b in combinations(B,2))
    tests=palettes=triples=thresholds=0
    for _ in range(32):
        A=list(dict.fromkeys(B+[(rng.randrange(-25,26),rng.randrange(-25,26))
                               for _ in range(18)]))
        rng.shuffle(A)
        selected,checked=check_cover(A,B)
        tests+=1
        palettes+=selected
        triples+=checked
    for _ in range(36):
        xs=sorted(rng.sample(range(-35,36),rng.randint(2,7)))
        ys=sorted(rng.sample(range(-35,36),rng.randint(2,7)))
        thresholds+=corner_check(xs,ys)
    print(f"{tests} core configurations, {palettes} palettes, {triples} exact noncollinear recoveries")
    print(f"36 nonuniform grids, {thresholds} squared trimmed-width checks")
    rank_tests = sum(rank_check(rng) for _ in range(72))
    print(f"72 collinear-factor sums, {rank_tests} ranked displacement shells")


if __name__ == "__main__":
    main()
