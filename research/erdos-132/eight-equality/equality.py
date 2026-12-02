"""List four extra points on regular eight-site cores modulo a certified prime."""

import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

from sympy import QQ
from sympy.polys.rings import ring

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"eight-regular"))
from regular import field,masks,pin_library


def compatible(ar,data,old,target):
    """Every compatible subset of the specified size and its extra palette."""
    def rec(selected,remaining,labels):
        if len(selected)==target:
            yield tuple(sorted(selected)),labels
            return
        for i,(p,L) in enumerate(remaining):
            if len(selected)+len(remaining)-i<target: break
            new=labels|L
            for q in selected: new|={ar.dist(p,q)}-old
            if len(new)>8-len(old): continue
            ahead=[(q,B) for q,B in remaining[i+1:]
                   if len((new|B|{ar.dist(p,q)})-old)<=8-len(old)]
            yield from rec(selected+(p,),ahead,new)
    yield from rec((),data,set())


def free_on_triples(ar,core,old,triples):
    p,g=field(8,True)
    axes=[]
    for j in (1,3,5,7):
        v,w=pow(g,j,p),pow(g,-j,p)
        doubled=[(v*b+w*a)%p for a,b in core]
        assert len(set(doubled))==4
        axes.append((v,w,set(doubled)))
    output=set()
    hist=Counter()
    for places,S in triples:
        hist[len(S)]+=1
        assert len(S)>=2
        l,k=list(S)[:2]
        for v,w,U in axes:
            for a in U:
                for b in U-{a}:
                    r=ar.scale(ar.sub(l,k),pow((b-a)%p,-1,p))
                    site=(ar.scale(r,v),ar.scale(r,w))
                    F={ar.dist(site,c) for c in core}
                    if not S<=F: continue
                    if all(ar.dist(site,q) in old|F for q in places):
                        output.add(tuple(sorted((*places,site))))
    print("single-free triple palette sizes",sorted(hist.items()),"completions",len(output),flush=True)
    assert hist=={3:16,4:160} and not output
    return output


def exact_lifts(m,ar,indices,mod_core,orbit,actual):
    p,g=field(m,m==8)
    half=g if m==8 else ar.sqrt(g)
    H=[pow(half,i,p) for i in range(2*m)]
    assert len(set(H))==2*m
    K=QQ.cyclotomic_field(2*m)
    V=[K.unit**i for i in range(2*m)]
    real_core=[(V[2*i],V[-2*i]) for i in indices]
    verified=[]
    rare_counts=[]
    def modular_site(r,a):
        return ar.scale(r,H[a]),ar.scale(r,H[-a])
    def exact_site(r,a):
        return r*V[a],r*V[-a]
    def check(exact_quad,mod_quad,tag):
        pts=real_core+exact_quad
        L=Counter((a-x)*(b-y) for (a,b),(x,y) in combinations(pts,2))
        assert len(L)==8 and K.zero not in L
        rare_counts.append(sum(v<=12 for v in L.values()))
        verified.append((min(orbit(tuple(sorted(mod_quad)))),tag))
    if m==8:
        sqrt2=V[2]+V[-2]
        sqrt2_mod=(H[2]+H[-2])%p
        for sign in (-1,1):
            for idx in ((0,1,2,3),(0,1,3,6),(0,2,4,6)):
                check([exact_site(sqrt2+sign,2*i) for i in idx],
                      [modular_site((sqrt2_mod+sign)%p,2*i) for i in idx],
                      ("vertex rays",sign,idx))
        # A square on edge-midpoint axes. For q=X²-U X-1, a signed real
        # root and its negative produce the same unordered square.
        R,X=ring("X",K)
        for j in (1,3):
            U=V[j]+V[-j]
            T=(H[j]+H[-j])%p
            q=X**2-X*U-1
            assert ar.sqrt((T*T+4)%p) is None
            # A square root of the integral discriminant in K would be
            # integral and reduce to a square at this split prime.
            pts=[(R.ground_new(a),R.ground_new(b)) for a,b in real_core]
            axes=(1,5,9,13)
            pts.extend((X*V[a],X*V[-a]) for a in axes)
            L=Counter(((a-x)*(b-y))%q for (a,b),(x,y) in combinations(pts,2))
            assert len(L)==8 and R.zero not in L
            roots=ar.quadratic(1,-T,-1)
            assert len(roots)==2
            for i,r in enumerate(sorted(roots)):
                mod_quad=[modular_site(r,a) for a in axes]
                verified.append((min(orbit(tuple(sorted(mod_quad)))),("edge square",j,i)))
                rare_counts.append(sum(v<=12 for v in L.values()))
    else:
        dodeca={
            (0,1,2,3,4,5,6,7): (1,((5,1),(7,1),(9,1))),
            (0,1,2,3,5,7,8,10): (5,((1,1),(3,-1),(5,1))),
        }
        j,pins=dodeca[indices]
        radius=V[j]+V[-j]
        code=(H[j]+H[-j])%p
        check([(K.zero,K.zero)]+[exact_site(e*radius,a) for a,e in pins],
              [(0,0)]+[modular_site(e*code%p,a) for a,e in pins],("punctured dodecagon",indices))
    projected=[q for q,tag in verified]
    assert len(set(projected))==len(projected) and set(projected)==actual
    print("verified exact lifts",len(verified),"rare-label counts",dict(Counter(rare_counts)),flush=True)
    return len(verified)


def run(m):
    ar,sites,chord,anchored,free=pin_library(m,4 if m==8 else 6)
    for indices,bits in masks(m):
        old={chord[j] for j in range(1,1+m//2) if (bits>>j)&1}
        core=[sites[i] for i in indices]
        data=[]
        for w in anchored|free:
            extra=frozenset(ar.dist(w,c) for c in core)-old
            if len(extra)<=8-len(old): data.append((w,extra))
        qs={a for a,L in compatible(ar,data,old,4)}
        if m==8:
            anchored_data=[item for item in data if item[0] in anchored]
            addition=free_on_triples(ar,core,old,compatible(ar,anchored_data,old,3))
            print("new outside original list",len(addition-qs),flush=True)
            qs.update(addition)
        if not qs: continue
        sym=[(e,b) for e in (1,-1) for b in range(m)
             if {(e*j+b)%m for j in indices}==set(indices)]
        def image(q,e,b):
            sites2=[w if e==1 else w[::-1] for w in q]
            u,v=sites[b]
            return tuple(sorted((ar.scale(x,u),ar.scale(y,v)) for x,y in sites2))
        orbit=lambda q:{image(q,e,b) for e,b in sym}
        reps={min(orbit(q)) for q in qs}
        assert set().union(*(orbit(q) for q in reps))==qs
        print("m",m,"indices",indices,"label count",len(old),"sets",len(qs),"orbits",len(reps),
              "old-hit patterns",Counter(tuple(sorted(sum(ar.dist(w,c) in old for c in core) for w in q))
                                         for q in reps),flush=True)
        yield exact_lifts(m,ar,indices,core,orbit,reps)


if __name__=="__main__":
    assert [sum(run(m)) for m in (8,12)]==[10,2]
