"""Finite-observer count with six heptagon vertices. Standard library only."""

from itertools import combinations, product
from pathlib import Path
import runpy

Host=runpy.run_path(str(Path(__file__).with_name('rigid-six-low.py')),run_name='arithmetic')['Host']


def main():
    h=Host(14);m=7;mask=tuple(range(6));vertices=tuple(2*i for i in mask)
    indices=1,2,3
    old=[h.old[2*j] for j in indices];groups=[]
    def retain(p,ds):
        if len(h.labels([h.certainly_new(ds,old)])[0])>5:return
        assert h.tiny(p)
        for i,g in enumerate(groups):
            union=h.hull(p,g)
            if h.tiny(union):groups[i]=union;return
        groups.append(p)
    for a,b in combinations(vertices,2):
        offsets=[(c-a)%14 for c in vertices]
        for k,l in product(indices,repeat=2):
            for p,ds in h.solutions(b-a,2*k,2*l):
                retain(h.complex_mul(h.verts[a],p),(ds[i] for i in offsets))
    projections=[]
    for j in sorted({(a+b)%m for a,b in combinations(mask,2)}):
        u=h.verts[j]
        levels={min((c-j)%14,(j-c)%14) for c in vertices};projections.append(len(levels))
        for k,l in product(levels,indices):
            x=h.verts[k][0];disc=h.add(h.sub(h.old[2*l],h.one),h.sq(x))
            if disc[1]<0:continue
            side=h.sqrt(disc)
            for r in (h.add(x,side),h.sub(x,side)):
                p=h.mul(u[0],r),h.mul(u[1],r)
                if any(h.same(p,q) for q in (u,h.verts[j+m],h.origin)):continue
                retain(p,(h.dist(p,h.verts[i]) for i in vertices))
    assert sorted(projections)==[3,4,4,4,4,4,4]
    observations=[h.certainly_new((h.dist(p,h.verts[i]) for i in vertices),old) for p in groups]
    palettes=h.labels(observations);unions={frozenset()}
    for p in set(palettes):unions |= {s|p for s in unions if len(s|p)<=5}
    ensembles={tuple(i for i,p in enumerate(palettes) if p<=s) for s in unions}
    best=[0,0]
    def search(chosen,rest,evidence):
        best[0]=max(best[0],len(chosen))
        centre=h.certainly_new([h.one]+[h.dist(h.origin,groups[i]) for i in chosen],old)
        if len(h.labels([evidence+centre])[0])<=5:best[1]=max(best[1],len(chosen)+1)
        for i,k in enumerate(rest):
            mutual=h.certainly_new((h.dist(groups[j],groups[k]) for j in chosen),old)
            data=evidence+observations[k]+mutual
            if len(h.labels([data])[0])<=5:search(chosen+(k,),rest[i+1:],data)
    for ids in ensembles:search((),ids,[])
    print('finite candidate boxes',len(groups),'max without centre',best[0],'max including centre',best[1])
    assert len(groups)==227 and best==[3,2]


if __name__=='__main__':main()
