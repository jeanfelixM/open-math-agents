"""Compatible extensions of seven vertices of a fixed regular polygon."""

import sys
from pathlib import Path
from itertools import product,permutations,combinations
from collections import Counter

from masks7 import masks
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'eight-regular'))
from regular import field, Arithmetic, max_extensions


def build(m,k):
    low=k<6
    p,g=field(m,low)
    ar=Arithmetic(p)
    angle=g*g%p if low else g
    w=[pow(angle,i,p) for i in range(m)]
    sites=[(v,pow(v,-1,p)) for v in w]
    chords=[(2-a-b)%p for a,b in sites]
    old=set(chords[1:])
    rotations={(0,0)}
    for j in range(1,m//2+1):
        A,B=(1-w[-j])%p,(1-w[j])%p
        inv=pow(2*A,-1,p)
        for a,b in product(old,repeat=2):
            e=(b-a-chords[j])%p
            disc=(e*e-4*a*chords[j])%p
            # A pin seeing seven different values has >=k-1 old hits. Only
            # k=3 can require the quadratic extension for an off-axis pin.
            sq=ar.sqrt2(disc) if k==3 else ar.sqrt(disc)
            if sq is None: continue
            for root in {sq,ar.scale(sq,-1)}:
                du=ar.scale(ar.add(e,root),inv)
                # The linear equation A*du+B*dv=e handles extension roots.
                dv=ar.scale(ar.sub(e,ar.scale(du,A)),pow(B,-1,p))
                z,y=ar.add(1,du),ar.add(1,dv)
                if ar.mul(z,y)==1: continue
                assert ar.mul(du,dv)==a
                if sum(ar.dist((z,y),v) in old for v in sites)>=max(2 if k==3 else 3,2*k-9):
                    rotations.add((z,y));rotations.add((y,z))
    pins={(ar.scale(z,a),ar.scale(y,b)) for z,y in rotations for a,b in sites}
    axes=[]
    if low:
        for j in range(m):
            u,v=pow(g,j,p),pow(g,-j,p)
            pr=[(u*y+v*x)%p for x,y in sites]
            axes.append((u,v,pr))
            for x,a in product(set(pr),old):
                for r in ar.quadratic(1,-x,1-a):
                    if r not in (0,1,p-1): pins.add((ar.scale(r,u),ar.scale(r,v)))
    return ar,sites,chords,pins,axes


def free_library(ar,axes,sites,core,old):
    p=ar.p;cap=8-len(old)
    axes=[(a,b,frozenset(proj[i] for i in core)) for a,b,proj in axes
          if len({proj[i] for i in core})<=cap]
    if not axes: return set()
    allU={U for a,b,U in axes}
    # Distinct absolute radii are fixed by two shared new labels.
    perU={U:set() for U in allU}
    for U,V in product(allU,repeat=2):
        for u,uu in permutations(U,2):
            A=(u-uu)%p
            for v,vv in permutations(V,2):
                B=(v-vv)%p
                den=(B*B-A*A)%p
                if den:
                    r=B*(B*u-A*v)*pow(den,-1,p)%p
                    perU[U].add(r)
    # Three points in the regular 14-gon already have two mutual lengths,
    # since three equally spaced vertices would require 3 to divide 14.
    phases={(a,b) for a,b,U in axes}|{((-a)%p,(-b)%p) for a,b,U in axes}
    gaps={ar.dist(u,v) for u,v in combinations(phases,2)}
    equal=set()
    for v in gaps:
        for label in old:
            equal.update(ar.quadratic(v,0,-label))
        for U in allU:
            for a in U:
                if v==1:
                    if a: equal.add(pow(a,-1,p))
                else: equal.update(ar.quadratic(v-1,a,-1))
    equal|={ar.scale(r,-1) for r in equal}
    return {(ar.scale(r,a),ar.scale(r,b)) for a,b,U in axes for r in perU[U]|equal
            if r not in (0,1,p-1)}


def run(m):
    shapes=masks(m)
    minimum=min(q.bit_count() for x,q in shapes)
    ar,sites,chord,base,axes=build(m,minimum)
    tables={pin:tuple(ar.dist(pin,v) for v in sites) for pin in base}
    hist=Counter()
    exceptions=[]
    for indices,bits in shapes:
        old={chord[j] for j in range(1,m//2+1) if bits>>j&1}
        cap=8-len(old)
        indexed=[(pin,frozenset(vals[i] for i in indices)-old) for pin,vals in tables.items()]
        data=[(w,e) for w,e in indexed if len(e)<=cap]
        def solve(data):
            return max_extensions(ar,[w for w,e in data],[e for w,e in data],old,cap)
        best=solve(data)
        if len(old)<=4:
            free=free_library(ar,axes,sites,indices,old)
            added=[]
            for w in free-base:
                e=frozenset(ar.dist(w,sites[i]) for i in indices)-old
                if len(e)<=cap: added.append((w,e))
            bounded=solve(data+added)
            extra=2 if cap==5 else 1
            assert cap!=5 or m==7
            # For cap four, even two equal-radius free pins determine a
            # finite candidate through their mutual length.
            exceptions.append((indices,best,bounded,len(added)))
            best=max(bounded,best+extra)
        hist[best]+=1
    print(m,'masks',len(shapes),'library',len(base),'extra upper histogram',sorted(hist.items()),
          'low-palette cases',exceptions,flush=True)
    expected=5 if m in (7,8,9,12) else 4 if m==10 else 2 if m in (18,24,30) else 1
    assert max(hist)==expected
    return max(hist)


if __name__=='__main__':
    for entry in sys.argv[1:] or range(7,33): run(int(entry))
