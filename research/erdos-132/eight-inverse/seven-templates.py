"""Reconstruct one-parameter angular families from finite cyclic samples."""

import sys
from functools import cache
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from sympy import Matrix


@cache
def slope_from_rows(rows):
    kernel = Matrix(rows).nullspace()
    assert len(kernel) == 1
    slope = [Fraction(int(x.p), int(x.q)) for x in kernel[0]]
    multiplier = lcm(*(x.denominator for x in slope))
    out = tuple(int(multiplier*x) for x in slope)
    assert gcd(*out) == 1
    return (0, *out)


def slope_at(m, sites):
    first = {}
    rows = set()
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            if i == j:
                continue
            r = (y-x) % m
            row = tuple(int(h == j) - int(h == i) for h in range(1,7))
            if r in first:
                difference = tuple(a-b for a,b in zip(row,first[r]))
                if any(difference):
                    rows.add(min(difference,tuple(-v for v in difference)))
            else:
                first[r] = row
    return slope_from_rows(tuple(sorted(rows)))


def normalize(m, sites, slope):
    # Rotation and reflection of the physical circle, and sign and translation
    # of the family parameter. Subtract the slope of a chosen rotating origin.
    best = None
    for sign in (-1,1):
        directed = [sign*s for s in slope]
        weights = [d-min(directed) for d in directed]
        h = min(w for w in weights if w)
        modulus = m*h
        for i in range(7):
            if weights[i] != 0:
                continue
            for j in range(7):
                if weights[j] != h:
                    continue
                for k in range(h):
                    t = sites[i]-sites[j]+m*k
                    residues = [(h*(x-sites[i])+w*t)%modulus for x,w in zip(sites,weights)]
                    common = gcd(modulus,*residues)
                    for orientation in (1,-1):
                        points = tuple(sorted((w, (orientation*r%modulus)//common)
                                             for w,r in zip(weights,residues)))
                        candidate = (modulus//common, points)
                        if best is None or candidate < best:
                            best = candidate
    return best


def run(paths):
    families = set()
    isolated = {}
    for path in paths:
        for line in Path(path).read_text(encoding="ascii").splitlines():
            m, rank, *sites = map(int,line.split())
            if rank == 6:
                isolated[m] = isolated.get(m, 0) + 1
                continue
            assert rank == 5
            slope = slope_at(m,sites)
            # Multiplication by a unit is part of the finite search symmetry,
            # but all distinct resulting torsion offsets are geometric inputs.
            base, pattern = normalize(m, sites, slope)
            for u in range(1,base+1):
                if gcd(u,base) == 1:
                    offsets = tuple((u*x)%base for _,x in pattern)
                    weights = tuple(w for w,_ in pattern)
                    families.add(normalize(base,offsets,weights))
    print("isolated", sorted(isolated.items()))
    print("templates", len(families))
    for m, pattern in sorted(families):
        print(m, " ".join(f"{w}:{b}" for w,b in pattern))
    return families


if __name__ == "__main__":
    run(sys.argv[1:] or sorted(Path(__file__).parent.glob("seven-models-*.txt")))
