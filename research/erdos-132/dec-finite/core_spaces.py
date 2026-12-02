"""Exact pigeonhole branching on equal differences of six ordered real sites."""

from fractions import Fraction as F
from itertools import combinations


def reduce_row(row, basis):
    row = list(row)
    for piv, line in basis:
        factor = row[piv]
        if factor:
            row = [a-factor*b for a,b in zip(row,line)]
    return tuple(row)


def impose(row, basis):
    row = reduce_row(row, basis)
    piv = next((i for i,a in enumerate(row) if a), None)
    if piv is None:
        return basis
    new = tuple(a/row[piv] for a in row)
    return tuple(sorted([(p,tuple(a-line[piv]*b for a,b in zip(line,new)))
                         for p,line in basis] + [(piv,new)]))


def generate(h=6, k=8, reverse=False):
    # Unknowns are the h-1 strictly positive successive gaps.
    rows = [tuple(F(i<=a<j) for a in range(h-1))
            for i,j in combinations(range(h),2)]
    if reverse:
        rows.reverse()
    visited, found = set(), set()

    def visit(basis):
        if basis in visited:
            return
        visited.add(basis)
        if any(min(row)>=0 or max(row)<=0 for _,row in basis):
            return
        indices = {}
        for i,row in enumerate(rows):
            val = reduce_row(row,basis)
            if not any(val):
                return
            indices[val] = i
            if len(indices)==k+1:
                break
        if len(indices)<=k:
            found.add(basis)
            return
        for a,b in combinations(indices.values(),2):
            diff = tuple(x-y for x,y in zip(rows[a],rows[b]))
            if min(diff)<0<max(diff):
                visit(impose(diff,basis))

    visit(())
    return found, len(visited)


def points(basis,h):
    free = [i for i in range(h-1) if i not in dict(basis)]
    return tuple(tuple(reduce_row(tuple(F(a<j) for a in range(h-1)),basis)[i] for i in free)
                 for j in range(h))


if __name__ == '__main__':
    from collections import Counter
    for h,k in [(6,8),(7,8)]:
        families,visited = generate(h,k)
        print(h,k,visited,Counter(h-1-len(b) for b in families),flush=True)
        for b in sorted(families):
            if h-1-len(b)>1:
                print(points(b,h),flush=True)
