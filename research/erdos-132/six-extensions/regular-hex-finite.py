"""Finite-observer and field budgets for a complete regular hexagon."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
import runpy

lib=runpy.run_path(str(Path(__file__).with_name('rigid-four.py')),run_name='arithmetic')
Field,Host=lib['Field'],lib['Host']


def main():
    m=6; F=Field(m);h=Host(2*m);mask=tuple(range(m))
    idx=(1,2,3);old=[h.old[2*j] for j in idx];vertices=tuple(2*i for i in mask)
    groups=[];field=[]
    def retain(p,ds,E):
        if len(h.labels([h.certainly_new(ds,old)])[0])>5:return
        assert h.tiny(p)
        for i,g in enumerate(groups):
            union=h.hull(g,p)
            if h.tiny(union):groups[i]=union;field[i]=field[i] and E;return
        groups.append(p);field.append(E)
    for a,b in combinations(vertices,2):
        offsets=[(c-a)%12 for c in vertices]
        for k,l in product(idx,repeat=2):
            for p,ds in h.solutions(b-a,2*k,2*l):
                retain(h.complex_mul(h.verts[a],p),(ds[i] for i in offsets),F.pair((b-a)//2,k,l))
    for j in range(m):
        u=h.verts[j]
        for k,l in product({min((c-j)%12,(j-c)%12) for c in vertices},idx):
            x=h.verts[k][0];disc=h.add(h.sub(h.old[2*l],h.one),h.sq(x))
            if disc[1]<0:continue
            side=h.sqrt(disc)
            for r in (h.add(x,side),h.sub(x,side)):
                p=h.mul(u[0],r),h.mul(u[1],r)
                if any(h.same(p,q) for q in (u,h.verts[j+m],h.origin)):continue
                retain(p,(h.dist(p,h.verts[i]) for i in vertices),F.axial(j,k,l))
    obs=[h.certainly_new((h.dist(p,h.verts[i]) for i in vertices),old) for p in groups]
    palettes=h.labels(obs);unions={frozenset()}
    for p in set(palettes):unions |= {s|p for s in unions if len(s|p)<=5}
    ensembles={tuple(i for i,p in enumerate(palettes) if p<=s) for s in unions}
    # best[centre present, total number of certified field-valued extra sites]
    best=Counter();checked={};large=set()
    def search(chosen,rest,evidence,nfield):
        if len(chosen)>=4:large.add(chosen)
        best[0,nfield]=max(best[0,nfield],len(chosen))
        if nfield<=1:
            centre=h.certainly_new([h.one]+[h.dist(h.origin,groups[i]) for i in chosen],old)
            if len(h.labels([evidence+centre])[0])<=5:
                best[1,nfield+1]=max(best[1,nfield+1],len(chosen)+1)
        for i,k in enumerate(rest):
            next_n=nfield+field[k]
            if next_n>2:continue
            pair_values=[]
            for j in chosen:
                pair=(j,k)
                if pair not in checked:checked[pair]=h.certainly_new([h.dist(groups[j],groups[k])],old)
                pair_values.extend(checked[pair])
            data=evidence+obs[k]+pair_values
            if len(h.labels([data])[0])<=5:search(chosen+(k,),rest[i+1:],data,next_n)
    for group in ensembles: search((),group,[],0)
    assert dict(best)=={(0,0):6,(0,1):3,(0,2):3,(1,1):7,(1,2):3}
    assert (len(groups),sum(field))==(156,30)
    radii2=[h.times(h.one,2)]
    for v,d,mult in [(7,33,1),(9,5,3)]:
        radical=h.times(h.sqrt(h.times(h.one,d)),mult)
        radii2.extend(h.divide_int(fn(h.times(h.one,v),radical),2) for fn in (h.sub,h.add))
    rings=[]
    for R in radii2:
        r=h.sqrt(R); ids=[]
        for j in range(1,12,2):
            u=h.verts[j];p=h.mul(r,u[0]),h.mul(r,u[1])
            hit=[k for k,g in enumerate(groups) if h.same(p,g)]
            assert len(hit)==1
            ids.append(hit[0])
        assert len(set(ids))==6
        rings.append(frozenset(ids))
    assert len(set(rings))==5 and len(set.union(*(set(x) for x in rings)))==30
    all_large={tuple(sorted(s)) for ring in rings for n in (4,5,6) for s in combinations(ring,n)}
    assert large==all_large
    print('four-, five-, six-pin subsets on the five certified rings',sorted(Counter(map(len,large)).items()))
    print('boxes',len(groups),'certified E',sum(field),'bounds by (centre, E sites)',sorted(best.items()),flush=True)
    return best


if __name__=='__main__':main()
