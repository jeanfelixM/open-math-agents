"""Exact finite enumeration of the fourth orthoplex diagonal. Python 3 + SymPy."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod

import sympy as sp


def components(size, edges):
    parent = list(range(size))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for i, j in edges:
        a, b = root(i), root(j)
        if a != b:
            parent[a] = b
    groups = defaultdict(list)
    for i in range(size):
        groups[root(i)].append(i)
    return tuple(tuple(members) for members in groups.values())


def powerset(seq):
    for count in range(len(seq) + 1):
        yield from combinations(seq, count)


@cache
def internal(shape):
    return tuple((i, j) for i, j in combinations(range(len(shape)), 2)
                 if (shape[i] ^ shape[j]).bit_count() == 1)


@cache
def profiles(shape):
    counts = Counter()
    for tree in combinations(internal(shape), len(shape) - 1):
        if len(components(len(shape), tree)) == 1:
            colors = tuple(sorted((shape[i] ^ shape[j]).bit_length() - 1 for i, j in tree))
            counts[colors] += 1
    return counts


@cache
def tau(shape):
    return sum(profiles(shape).values())


def shape_catalog(r, h):
    shapes = {}
    for size in range(2, min(2**r, h+1) + 1):
        for points in combinations(range(2**r), size):
            orbit = {tuple(sorted(v ^ a for v in points)) for a in range(2**r)}
            if points == min(orbit) and tau(points):
                shapes[points] = Fraction(len(orbit), 2**r)
    return shapes


def multisets(shapes, budget, start=0):
    if not budget:
        yield ()
    for i in range(start, len(shapes)):
        h = len(shapes[i]) - 1
        if h <= budget:
            for rest in multisets(shapes, budget-h, i):
                yield (shapes[i],) + rest


def quota_probability(shapes, r):
    valid = 0
    for choices in product(*(profiles(s).items() for s in shapes)):
        colors = Counter(c for profile, _ in choices for c in profile)
        if all(colors[c] >= 2 for c in range(r)):
            valid += prod(count for _, count in choices)
    return Fraction(valid, prod(tau(s) for s in shapes))


@cache
def matches(a, b):
    shifts = Counter(x ^ y for x, y in product(a,b))
    return tuple((d,m) for d,m in shifts.items() if m >= 2)


@cache
def connected_ratio(shapes, links):
    # Each link is (blob i, blob j, relative translation in the repeated coordinates).
    if not links:
        return Fraction(1)
    start = [sum(map(len, shapes[:i])) for i in range(len(shapes))]
    size = sum(map(len, shapes))
    lap = [[0] * size for _ in range(size)]

    def edge(i,j):
        lap[i][i] += 1
        lap[j][j] += 1
        lap[i][j] -= 1
        lap[j][i] -= 1

    for i, shape in enumerate(shapes):
        for x,y in internal(shape):
            edge(start[i]+x,start[i]+y)
    for i,j,shift in links:
        for x,v in enumerate(shapes[i]):
            if (v ^ shift) in shapes[j]:
                edge(start[i]+x,start[j]+shapes[j].index(v ^ shift))
    minor = sp.Matrix([row[:-1] for row in lap[:-1]])
    return Fraction(prod(tau(s) for s in shapes),int(minor.det(method='domain-ge')))


def ratio(shapes, links):
    blocks = components(len(shapes),[(i,j) for i,j,_ in links])
    out = Fraction(1)
    for block in blocks:
        if len(block) > 1:
            sublinks = tuple((block.index(i),block.index(j),shift)
                             for i,j,shift in links if i in block)
            out *= connected_ratio(tuple(shapes[i] for i in block),sublinks)
    return out


@cache
def correction(shapes, edges):
    if not edges:
        return Fraction(1)
    total = Fraction()
    for settings in product(*(matches(shapes[i],shapes[j]) for i,j in edges)):
        links = tuple((i,j,shift) for (i,j),(shift,_) in zip(edges,settings))
        total += prod(m for _,m in settings) * sum(
            (-1)**(len(links)-len(kept)) * ratio(shapes,kept) for kept in powerset(links)
        )
    return total


def coefficients(r):
    h = r + 3
    catalog = shape_catalog(r,h)
    totals = defaultdict(Fraction)
    valid_multisets = 0
    for shapes in multisets(tuple(catalog),h):
        weight = quota_probability(shapes,r)
        if not weight:
            continue
        valid_multisets += 1
        weight *= prod(catalog[s] for s in shapes) / prod(
            factorial(m) for m in Counter(shapes).values())
        edges = tuple((i,j) for i,j in combinations(range(len(shapes)),2)
                      if matches(shapes[i],shapes[j]))
        for forest in powerset(edges):
            blocks = components(len(shapes),forest)
            if len(blocks) != len(shapes)-len(forest):
                continue
            masses = prod(sum(len(shapes[i]) for i in b) for b in blocks)
            totals[len(shapes),len(forest)] += weight * masses * correction(shapes,forest)
    return totals, valid_multisets


def main():
    n = sp.Symbol('n', positive=True, integer=True)
    total = 0
    for r in (1,2,3):
        h = r+3
        coeff, valid = coefficients(r)
        print(f'{r} repeated axes, {valid} allowed shape multisets', flush=True)
        prefactor = sp.prod(n-4-i for i in range(r)) / factorial(r)
        for (s,e), value in sorted(coeff.items()):
            if value:
                # Normalize by 2^(n-4) * n^(n-9).
                total += prefactor * sp.prod(n-h-i for i in range(1,s)) * n**(4-r-e) * value
    expected = (n-4)*(n-5)*(n-6)*(n**6-14*n**5+65*n**4-189*n**3+594*n**2-1305*n+6832)/48
    print('Normalized sum:', sp.factor(total))
    print('Difference from conjecture:', sp.factor(total-expected))
    assert sp.cancel(total-expected)==0


if __name__ == '__main__':
    main()
