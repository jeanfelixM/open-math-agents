"""Exhaustive exact trilateration for the five finite-hexagon palettes."""

from fractions import Fraction as Q
from itertools import combinations, product


def scalar(n):return Q(n),Q(0)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def scale(a,k):return a[0]*k,a[1]*k


def check(d,R,S):
    def mul(a,b):return a[0]*b[0]+d*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    def dist(p,q):
        x,y=sub(p[0],q[0]),sub(p[1],q[1])
        return add(add(mul(x,x),mul(x,y)),mul(y,y))
    one=scalar(1)
    assert mul(S,S)==scale(R,3)
    A=add(one,R)
    palette={one,scalar(3),scalar(4),A,add(A,S),sub(A,S),R,scale(R,3),scale(R,4)}
    assert len(palette)==8
    core=[(scalar(x),scalar(y)) for x,y in [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]]
    candidates=[]
    for L0,L1,L2 in product(palette,repeat=3):
        x=scale(sub(L2,L0),Q(1,3));y=sub(x,sub(L1,L0));p=x,y
        if dist(p,core[0])==L0 and all(dist(p,a) in palette for a in core[1:]):candidates.append(p)
    assert len(candidates)==len(set(candidates))
    field=[x[1]==y[1]==0 for x,y in candidates]
    adjacent={i:set() for i in range(len(candidates))}
    for (i,p),(j,q) in combinations(enumerate(candidates),2):
        if dist(p,q) in palette:adjacent[i].add(j);adjacent[j].add(i)
    best=[0,0]
    def search(n,nfield,rest):
        best[0]=max(best[0],n)
        if nfield<=2:best[1]=max(best[1],n)
        for i,k in enumerate(rest):
            if n+len(rest)-i<=best[0] and (nfield>2 or n+len(rest)-i<=best[1]):break
            search(n+1,nfield+field[k],[l for l in rest[i+1:] if l in adjacent[k]])
    search(0,0,list(range(len(candidates))))
    return len(candidates),sum(field),best


if __name__=='__main__':
    cases=[(6,scalar(2),(Q(0),Q(1)))]
    for d,constant,rad,shift in [(33,7,1,2),(5,9,3,3)]:
        for sign in (-1,1):
            R=Q(constant,2),Q(sign*rad,2)
            cases.append((d,R,sub(R,scalar(shift))))
    for d,R,S in cases:
        row=check(d,R,S)
        print('d',d,'R',*R,'candidate and field counts, maxima',row,flush=True)
        assert row==(7,1,[7,7])
