"""Eight-distance extensions of fixed rational non-AP five-site line cores."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd

from five_ap import all_values


def interpolated(a,b,u,v,j):
    return F((b-j)*(u-a*a)+(j-a)*(v-b*b),b-a)+j*j


def all_pins(core,palette):
    a,b=core[:2];points=set()
    for u,v in product(palette,repeat=2):
        x=F(u-v+b*b-a*a,2*(b-a));h=u-(x-a)**2
        if h>0 and all((x-j)**2+h in palette for j in core[2:]):points.add((x,h))
    return points


def possible_unions(pins,cap):
    unions={frozenset()}
    for e in set(pins.values()):unions.update({s|e for s in unions if len(s|e)<=cap})
    return unions


def exceptional(core,old,cap):
    # A pin with zero old distances must lie on a core bisector. At cap<=3,
    # it has exactly 3 labels, consuming all available space.
    bis={F(a+b,2) for a,b in combinations(core,2)};palettes=set();accepted=0
    for base in bis:
        offsets=sorted({F(j*j)-2*j*base for j in core})
        if len(offsets)>cap:continue
        assert len(offsets)==cap==3
        accepted+=1
        template=tuple([(o,F(0)) for o in old]+[(c,F(1)) for c in offsets]);roots=set();generic=0
        a,b=core[:2]
        for u,v in product(template,repeat=2):
            if u[1]==v[1]==0:
                x=F(u[0]-v[0]+b*b-a*a,2*(b-a))
                if u[0]==(x-a)**2:continue
            needed=None
            for j in core[2:]:
                f=(interpolated(a,b,u[0],v[0],j),F((b-j)*u[1]+(j-a)*v[1],b-a))
                if f in template:continue
                row={F(g[0]-f[0],f[1]-g[1]) for g in template if f[1]!=g[1]}
                needed=row if needed is None else needed&row
            if needed is None:generic+=1
            else:roots.update(needed)
        assert 2*generic<12,(core,base,generic)
        for t in roots:
            P=frozenset(v+s*t for v,s in template)
            if len(P)==8 and min(P)>0:palettes.add(P)
    return palettes,accepted


def six_or_more_block(core):
    old=frozenset(F((b-a)**2) for a,b in combinations(core,2));cap=8-len(old)
    assert 0<=cap<=3
    # Every old-hitting pin with at most 3 new labels has either two old hits
    # or a repeated core observation: otherwise the remaining four would be new.
    pins=set()
    for a,b in combinations(core,2):
        for u,v in product(old,repeat=2):
            x=F(u-v+b*b-a*a,2*(b-a));h=u-(x-a)**2
            if h>0:pins.add((x,h))
        x=F(a+b,2)
        for j,u in product(core,old):
            h=u-(x-j)**2
            if h>0:pins.add((x,h))
    seeds={p:frozenset((p[0]-j)**2+p[1] for j in core)-old for p in pins}
    seeds={p:e for p,e in seeds.items() if len(e)<=cap}
    full,weak=exceptional(core,old,cap)
    tests=[];max_candidates=0
    for p in full:
        pts=all_pins(core,p)
        max_candidates=max(max_candidates,2*len(pts))
        if len(pts)>=6:tests.append((p,pts))
    for e in possible_unions(seeds,cap):
        pts={p for p,v in seeds.items() if v<=e}
        max_candidates=max(max_candidates,2*len(pts))
        if len(pts)>=6:tests.append((old|e,pts))
    solutions=0
    for P,pts in tests:
        signed=sorted((x,h,s) for x,h in pts for s in (-1,1));max_candidates=max(max_candidates,len(signed))
        pair={ij:all_values(signed[ij[0]],signed[ij[1]]) for ij in combinations(range(len(signed)),2)}
        for subset in combinations(range(len(signed)),12):
            new=set()
            for ij in combinations(subset,2):
                if pair[ij] not in P:
                    new.add(pair[ij])
                    if len(P)+len(new)>8:break
            else:solutions+=1
    return (len(old),len(seeds),weak,len(full),len(tests),max_candidates,solutions)


def normalized_integer_cores(limit,old_count):
    for m in range(4,limit):
        for middle in combinations(range(1,m),3):
            A=(0,*middle,m)
            if gcd(*A)>1 or A>tuple(m-i for i in reversed(A)):continue
            if len({b-a for a,b in combinations(A,2)})==old_count:yield A


if __name__=='__main__':
    five=list(normalized_integer_cores(7,5))
    assert len(five)==3
    for core in five+[(0,1,2,3,6),(0,1,2,4,6),(0,2,3,4,7)]:
        record=six_or_more_block(core)
        print(core,record)
        assert record[-1]==0
