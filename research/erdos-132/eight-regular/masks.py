"""Dihedral classes of eight-vertex subsets with at most eight chord lengths."""

from functools import cache
from math import gcd


@cache
def masks(m):
    results=[]
    chord=[1<<min(j,m-j) for j in range(m)]
    def normalized(points):
        x=tuple(points)
        return all(x<=tuple(sorted((s*(v-b))%m for v in x))
                   for s in (-1,1) for b in x)
    def extend(x,labels):
        if len(x)==8:
            if gcd(m,*x)==1 and normalized(x):
                results.append((tuple(x),labels))
            return
        for i in range(x[-1]+1,m-7+len(x)):
            new=labels
            for j in x: new|=chord[i-j]
            if new.bit_count()<=8: extend(x+[i],new)
    extend([0],0)
    return results


if __name__=='__main__':
    from collections import Counter
    for order in range(8,33):
        print(order,dict(sorted(Counter(t.bit_count() for x,t in masks(order)).items())),flush=True)
