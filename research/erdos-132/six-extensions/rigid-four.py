"""Finite-observer and cyclotomic-field budgets for the four-chord rigid cores."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from pathlib import Path
import runpy

from sympy import QQ
from sympy.polys.rings import ring


base=runpy.run_path(str(Path(__file__).with_name('rigid-five.py')),run_name='arithmetic')
Host,rank=base['Host'],base['rank']


class Field:
    def __init__(self,m):
        self.m=m
        self.K=QQ.cyclotomic_field(m)
        self.z=[self.K.unit**i for i in range(m)]
        self.old=[2-self.z[i]-self.z[-i] for i in range(m)]
        self.ring,self.X=ring('X',self.K)
        self.square=lru_cache(None)(self._square)
        self.pair=lru_cache(None)(self._pair)
        self.axial=lru_cache(None)(self._axial)

    def _square(self,d):
        if not d:return True
        for f,_ in (self.X**2-d).factor_list()[1]:
            if f.degree()==1:
                root=-f[(0,)]/f.LC
                assert root**2==d
                return True
        return False

    def _pair(self,gap,k,l):
        D,A,B=self.old[gap],self.old[k],self.old[l]
        return self.square((A+D-B)**2-4*A*D)

    def _axial(self,j,k,l):
        d=self.z[k%self.m]+self.z[-(k%self.m)]-2+4*self.old[l]
        return self.square(self.z[j%2]*d)


def masks(m,k):
    result=set()
    for rest in combinations(range(1,m),5):
        sites=0,*rest
        if gcd(m,*rest)>1:continue
        idx={min(b-a,m-b+a) for a,b in combinations(sites,2)}
        if len(idx)==k:
            result.add(min(tuple(sorted((s*(v-b))%m for v in sites)) for b in sites for s in (1,-1)))
    return sorted(result)


def check(h,F,mask):
    m=F.m;idx={min(b-a,m-b+a) for a,b in combinations(mask,2)}
    old=[h.old[2*j] for j in idx];doubled=[2*j for j in mask]
    groups=[];field=[]
    def retain(p,ds,E):
        if len(h.labels([h.certainly_new(ds,old)])[0])>4:return
        assert h.tiny(p)
        for j,g in enumerate(groups):
            union=h.hull(g,p)
            if h.tiny(union):groups[j]=union;field[j]=field[j] and E;return
        groups.append(p);field.append(E)
    for a,b in combinations(doubled,2):
        offsets=[(c-a)%(2*m) for c in doubled]
        for k,l in product(idx,repeat=2):
            for p,ds in h.solutions(b-a,2*k,2*l):
                retain(h.complex_mul(h.verts[a],p),(ds[i] for i in offsets),F.pair((b-a)//2,k,l))
    for j in {(a+b)%m for a,b in combinations(mask,2)}:
        u=h.verts[j]
        for k,l in product({min((c-j)%(2*m),(j-c)%(2*m)) for c in doubled},idx):
            x=h.verts[k][0];disc=h.add(h.sub(h.old[2*l],h.one),h.sq(x))
            if disc[1]<0:continue
            side=h.sqrt(disc)
            for r in (h.add(x,side),h.sub(x,side)):
                p=h.mul(u[0],r),h.mul(u[1],r)
                if any(h.same(p,q) for q in (u,h.verts[j+m],h.origin)):continue
                retain(p,(h.dist(p,h.verts[i]) for i in doubled),F.axial(j,k,l))
    obs=[h.certainly_new((h.dist(p,h.verts[i]) for i in doubled),old) for p in groups]
    palettes=h.labels(obs);unions={frozenset()}
    for p in set(palettes):unions |= {s|p for s in unions if len(s|p)<=4}
    ensembles={tuple(i for i,p in enumerate(palettes) if p<=s) for s in unions}
    best=[0,0];unrestricted=0
    def search(chosen,rest,evidence,nfield):
        nonlocal unrestricted
        unrestricted=max(unrestricted,len(chosen))
        if nfield<=2:best[0]=max(best[0],len(chosen))
        if nfield<=1:
            centre=h.certainly_new([h.one]+[h.dist(h.origin,groups[i]) for i in chosen],old)
            if len(h.labels([evidence+centre])[0])<=4:best[1]=max(best[1],len(chosen)+1)
        for i,k in enumerate(rest):
            mutual=h.certainly_new((h.dist(groups[j],groups[k]) for j in chosen),old)
            data=evidence+obs[k]+mutual
            if len(h.labels([data])[0])<=4:search(chosen+(k,),rest[i+1:],data,nfield+field[k])
    for ids in ensembles:search((),ids,[],0)
    return unrestricted,best,len(groups),sum(field)


def hexagon_obstruction():
    points=[(x,y) for x,y in product(range(-2,3),repeat=2)
            if max(abs(x),abs(y),abs(x+y))<=2 and (x,y) not in ((0,0),(2,0))]
    pairs=list(combinations(points,2))
    lengths=Counter((a-c)**2+(a-c)*(b-d)+(b-d)**2 for (a,b),(c,d) in pairs)
    assert len(points)==17 and sum(x*x+x*y+y*y==1 for x,y in points)==6
    assert lengths=={1:33,3:22,4:19,7:32,9:11,12:7,13:10,16:2}
    assert max(sum((x-a)*(d-b)==(y-b)*(c-a) for x,y in points) for (a,b),(c,d) in pairs)==4


if __name__=='__main__':
    hexagon_obstruction()
    for m in (8,9):
        h=Host(2*m);F=Field(m)
        choices=masks(m,4);assert len(choices)=={8:4,9:7}[m]
        for mask in choices:
            row=check(h,F,mask)
            print(m,mask,row,flush=True)
            expected=[3,2] if m==9 and rank(mask,m)<5 else {8:[4,2],9:[2,2]}[m]
            assert row[1]==expected
