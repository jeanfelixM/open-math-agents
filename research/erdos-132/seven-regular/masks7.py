"""List seven-vertex cyclic masks in primitive hosts, up to dihedral symmetry."""

from functools import cache
from math import gcd


@cache
def masks(m):
    shapes=[]
    chord=[1<<min(j,m-j) for j in range(m)]
    def extend(s,bits):
        if len(s)==7:
            if gcd(m,*s)==1 and all(s<=tuple(sorted((t*(j-i))%m for j in s)) for i in s for t in (1,-1)):
                shapes.append((s,bits))
            return
        for i in range(s[-1]+1,m-6+len(s)):
            new=bits
            for j in s: new|=chord[i-j]
            if new.bit_count()<=8: extend(s+(i,),new)
    extend((0,),0)
    return shapes


if __name__=='__main__':
    from collections import Counter
    for m in range(7,33):
        print(m,sorted(Counter(b.bit_count() for _,b in masks(m)).items()))
