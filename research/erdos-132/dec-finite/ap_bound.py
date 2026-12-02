"""Exact off-line completion of the six-term arithmetic progression."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

from six_sites import extra_palettes
from line_cores import matching_pins


def squarefree_root(value):
    n=value.numerator*value.denominator
    square=1
    for d in range(2,isqrt(n)+1):
        while n % (d*d)==0:
            square*=d
            n//=d*d
    return F(square,value.denominator),n


def label(p,q):
    x,h,sign=p; u,k,t=q
    a=(x-u)**2+h+k
    v,d=squarefree_root(h*k)
    b=-2*sign*t*v
    return (a+b,0,0) if d==1 else (a,b,d)


def scan():
    core=tuple(range(6))
    old,seeds=matching_pins(core)
    for a,b in combinations(core,2):
        x=F(a+b,2)
        for i,d in product(core,old):
            y2=d-(x-i)**2
            extra=frozenset((x-c)**2+y2 for c in core)-old
            if y2>0 and len(extra)<=3:
                seeds[x,y2]=extra
    assert len(seeds)==70 and min(map(len,seeds.values()))==2
    best=0;witnesses=set();families={}
    for e in set(seeds.values()):
        pins=seeds.copy()
        for s,off in product(old|e,(0,2,6)):
            w=s-off
            extra=frozenset([w,w+2,w+6])-old
            y2=w-F(1,4)
            if y2>0 and len(extra|e)<=3:
                pins[F(5,2),y2]=extra
        for palette in extra_palettes(pins,3,e):
            choices={p for p,ex in pins.items() if ex<=palette}
            families.setdefault(palette,set()).update(choices)
    for s,choices in families.items():
        signed=sorted((x,y2,sign) for x,y2 in choices for sign in (-1,1))
        original={(q,0,0) for q in old|s}
        pair_labels={(p,q):label(p,q) for p,q in combinations(signed,2)}
        for size in range(len(signed),max(0,best-1),-1):
            found=False
            for block in combinations(signed,size):
                if len(original|{pair_labels[p,q] for p,q in combinations(block,2)})<=8:
                    if size>best:
                        best=size;witnesses.clear()
                    witnesses.add(block);found=True
            if found:break
    return best,sorted(witnesses),len(families)


if __name__=='__main__':
    print(scan())
