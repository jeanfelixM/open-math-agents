"""Certified five-chord small-host bounds; see rigid-five.md for the zero-old cases."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from math import gcd
import runpy
import sys

Host=runpy.run_path(str(Path(__file__).with_name('rigid-six-low.py')),run_name='arithmetic')['Host']


def rank(mask,m):
    pivot={}; first={}
    for i,j in permutations(range(6),2):
        delta=(mask[i]-mask[j])%m
        v=[int(k==i)-int(k==j) for k in range(1,6)]
        ref=first.setdefault(delta,v)
        row=[Fraction(x-y) for x,y in zip(v,ref)]
        for k,r in sorted(pivot.items()):
            if row[k]: row=[x-row[k]*y for x,y in zip(row,r)]
        if any(row):
            k=next(i for i,v in enumerate(row) if v)
            pivot[k]=[v/row[k] for v in row]
    return len(pivot)


def masks(m):
    result=set()
    for rest in combinations(range(1,m),5):
        sites=0,*rest
        if gcd(m,*rest)>1:continue
        idx={min(b-a,m-b+a) for a,b in combinations(sites,2)}
        if len(idx)==5:
            result.add(min(tuple(sorted((s*(v-b))%m for v in sites)) for b in sites for s in (1,-1)))
    return sorted(result)


def allowed_palettes(palettes):
    unions={frozenset()}
    for p in set(palettes):
        unions |= {s|p for s in unions if len(s|p)<=3}
    return unions


def test(host,mask):
    m=host.m//2
    idx={min(b-a,m-b+a) for a,b in combinations(mask,2)}
    old=[host.old[2*j] for j in idx]
    doubled=[2*j for j in mask]
    groups=[]
    def retain(p,ds):
        new=host.certainly_new(ds,old)
        if len(host.labels([new])[0])>3: return
        assert host.tiny(p)
        for j,g in enumerate(groups):
            union=host.hull(g,p)
            if host.tiny(union): groups[j]=union;return
        groups.append(p)

    for a,b in combinations(doubled,2):
        offsets=[(c-a)%(2*m) for c in doubled]
        for k,l in product(idx,repeat=2):
            for p,ds in host.solutions(b-a,2*k,2*l):
                z=host.complex_mul(host.verts[a],p)
                retain(z,(ds[i] for i in offsets))

    axes=sorted({(a+b)%m for a,b in combinations(mask,2)})
    free=[]
    for j in axes:
        u=host.verts[j]
        projections={min((c-j)%(2*m),(j-c)%(2*m)) for c in doubled}
        if len(projections)==3: free.append(j)
        for k,l in product(projections,idx):
            c=host.verts[k][0]
            disc=host.add(host.sub(host.old[2*l],host.one),host.sq(c))
            if disc[1]<0:continue
            side=host.sqrt(disc)
            for r in (host.add(c,side),host.sub(c,side)):
                p=host.mul(u[0],r),host.mul(u[1],r)
                if any(host.same(p,q) for q in (u,host.verts[j+m],host.origin)):continue
                retain(p,(host.dist(p,host.verts[x]) for x in doubled))

    obs=[host.certainly_new((host.dist(p,host.verts[i]) for i in doubled),old) for p in groups]
    palettes=host.labels(obs)
    ensembles={tuple(i for i,p in enumerate(palettes) if p<=s) for s in allowed_palettes(palettes)}
    initial=max(map(len,ensembles))
    # Branch on the finite observers. Necessary palette tests include every mutual pin distance.
    best=0
    def search(chosen,rest,evidence):
        nonlocal best
        best=max(best,len(chosen))
        if len(chosen)+len(rest)<=best:return
        for i,k in enumerate(rest):
            if len(chosen)+len(rest)-i<=best:break
            key=chosen+(k,)
            mutual=host.certainly_new((host.dist(groups[j],groups[k]) for j in chosen),old)
            data=evidence+obs[k]+mutual
            if len(host.labels([data])[0])<=3:search(key,rest[i+1:],data)
    for ids in sorted(ensembles,key=len,reverse=True):search((),ids,[])
    return initial,best,tuple(free)


if __name__=='__main__':
    for m in list(map(int,sys.argv[1:])) or range(6,33):
        choices=[s for s in masks(m) if rank(s,m)==5]
        assert len(choices)=={10:14,11:21,12:2}.get(m,0)
        if not choices:continue
        h=Host(2*m);stats=Counter();unresolved=[]
        for s in choices:
            initial,best,free=test(h,s);stats[best+2*len(free)]+=1
            if best+2*len(free)>=10:unresolved.append((s,initial,best,free))
        print(m,len(choices),'noncentral caps',sorted(stats.items()),'unresolved',unresolved,flush=True)
        assert not unresolved
        assert dict(stats)=={10:{2:3,3:4,4:3,5:4}, 11:{1:16,3:5}, 12:{4:1,8:1}}[m]
        h.solutions.cache_clear()
