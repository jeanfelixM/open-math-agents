"""Exact one-parameter elimination for the 46 seven-site angle families."""

from collections import Counter
from functools import cache
from itertools import combinations,product
from pathlib import Path
import sys

from sympy import QQ
from sympy.polys.rings import ring


def read_patterns():
    p=Path(__file__).resolve().parents[1]/"eight-inverse"/"seven-families.txt"
    out=[]
    for row in p.read_text().splitlines()[2:]:
        d,*pairs=row.split()
        out.append((int(d),[tuple(map(int,a.split(":"))) for a in pairs]))
    return out


def symmetries(d,sites):
    actions=[]
    for sign in (-1,1):
        j=max(a for a,b in sites) if sign<0 else 0
        for b in range(d):
            image=[(j+sign*e,(b+sign*t)%d) for e,t in sites]
            if set(image)==set(sites): actions.append((sign,j,b,[sites.index(v) for v in image]))
    return actions


def select_masks(sites,actions,k,reflected_order=None):
    """Cover every possible set of n-2(8-k) old hits by a tested triple."""
    n=len(sites)
    needed=sorted(frozenset(S) for S in combinations(range(n),n-2*(8-k)))
    if reflected_order is not None:
        # A noncentral pin sees equal lengths at a pair iff the product of
        # the two anchor phases is p/conj(p). Every repeated pair uses that
        # same product. Distinct formal products remain distinct outside
        # the bounded finite hosts removed later.
        needed=[]
        for size in range(n-2*(8-k),n+1):
            for good in combinations(range(n),size):
                misses=[sites[i] for i in range(n) if i not in good]
                matches=Counter((a+b,(u+v)%reflected_order)
                                for (a,u),(b,v) in combinations(misses,2))
                if len(misses)-max(matches.values(),default=0)<=8-k:
                    needed.append(frozenset(good))
    masks={min(tuple(sorted(per[l] for l in ids)) for _,_,_,per in actions)
           for ids in combinations(range(n),3)}
    covered={ids:{i for i,S in enumerate(needed) if
                  any(all(per[a] in S for a in ids) for _,_,_,per in actions)} for ids in masks}
    todo=set(range(len(needed)))
    chosen=[]
    while todo:
        def score(ids):
            levels=[sites[i][0] for i in ids]
            return -len(covered[ids]&todo), max(levels)-min(levels), ids
        q=min(masks,key=score)
        assert todo&covered[q]
        chosen.append(q)
        todo-=covered[q]
    return chosen


def palette_rows(values,old,room):
    new=list(dict.fromkeys(u for u in values if u not in old))
    for entries in combinations(new,room+1):
        yield [a-b for a,b in combinations(entries,2)]+[a-b for a in entries for b in old]


def eliminate(F,forbidden,values,old,room,trivial,unit_factor):
    ringref=trivial.ring
    initial=[F] if F else next(palette_rows(values,old,room),None)
    if initial is None: return True,set()
    options=set()
    for first in initial:
        if not first or first.degree()<1: continue
        f=first.exquo(first.gcd(first.diff(ringref.gens[0]))).monic()
        for bad in (trivial,*forbidden):
            if f.degree()<1: break
            f=f.exquo(f.gcd(bad))
        if f.degree()<1: continue
        for row in palette_rows(values,old,room):
            rem=ringref.one
            for eq in row:
                rem=rem*(eq%f)%f
                if not rem: break
            f=f.gcd(rem)
            if f.degree()<1: break
        if f.degree()>0:
            for q,_ in f.factor_list()[1]:
                q=q.monic()
                if unit_factor(q): options.add(q)
    return False,options


def inverse(a,f):
    u,_,g=a.gcdex(f)
    assert g.degree()==0
    return u/g.LC


def max_extra(pins,core,old,dist):
    pins=list(pins)
    cap=8-len(old)
    unary=[{dist(p,c) for c in core}-old for p in pins]
    best=0
    def search(selected,available,used):
        nonlocal best
        best=max(best,len(selected))
        for j,i in enumerate(available):
            if len(selected)+len(available)-j<=best: break
            palette=used|unary[i]|({dist(pins[i],pins[t]) for t in selected}-old)
            if len(palette)>cap: continue
            future=[n for n in available[j+1:] if len((palette|unary[n]|{dist(pins[i],pins[n])})-old)<=cap]
            search(selected+[i],future,palette)
    search([],list(range(len(pins))),set())
    return best


def compute(n,full_masks=False):
    d,sites=read_patterns()[n]
    K=QQ if d<=2 else QQ.cyclotomic_field(d)
    omega=K.one if d==1 else (-K.one if d==2 else K.unit)
    R,z=ring("z",K)
    w=max(a for a,b in sites); mon=z**w
    phase=lambda a,b:z**(w+a)*omega**(b%d)
    P=[phase(a,b) for a,b in sites]
    Q=[phase(-a,-b) for a,b in sites]
    labels=list(dict.fromkeys(2*mon-phase(a-c,b-e)-phase(c-a,e-b)
                               for (a,b),(c,e) in combinations(sites,2)))
    k=len(labels); room=8-k
    actions=symmetries(d,sites)
    masks=select_masks(sites,actions,k,d if d==4 and k==6 and not full_masks else None)
    trivial=R.one
    for m in range(d,33,d):
        h=z**m-1
        trivial*=h.exquo(h.gcd(trivial))
    @cache
    def conjugate(c):
        if d<=2: return c
        ans=K.zero
        for u in c.to_list(): ans=ans*omega**(d-1)+K.convert(u)
        return ans
    @cache
    def unit_factor(q):
        reciprocal=R.from_dict({(q.degree()-j,):conjugate(c) for (j,),c in q.items()})
        return reciprocal.monic()==q.monic()
    survive={}
    for step,(i,j,h) in enumerate(masks,1):
        A,B=Q[i]-Q[j],P[i]-P[j]
        C,E=Q[i]-Q[h],P[i]-P[h]
        D=A*E-B*C;D2=D*D
        old={v*D for v in labels}
        for a,b,c in product(labels,repeat=3):
            x=(b-a)*E-(c-a)*B; y=A*(c-a)-C*(b-a)
            unit=x*y-D2
            if not x or not y or not unit: continue
            F=mon*(x*y+D2)-D*(x*Q[i]+y*P[i]+a*D)
            vals=[a*D+x*(Q[i]-e)+y*(P[i]-f) for e,f in zip(Q,P)]
            generic,qs=eliminate(F,(z,D,unit,x,y),vals,old,room,trivial,unit_factor)
            if generic: raise ValueError(("generic pin",n,i,j,h,a,b,c,x,y))
            for q in qs:
                inv=inverse(D%q,q)
                px,py=x*inv%q,y*inv%q
                pts=survive.setdefault(q,set())
                for sign,offset,t,_ in actions:
                    scale=(z**offset*omega**t)%q
                    dual=inverse(scale,q)
                    vx,vy=(px,py) if sign>0 else (py,px)
                    pts.add((vx*scale%q,vy*dual%q))
        print("progress",n,step,len(masks),"possible factors",len(survive),flush=True)
    bounds=Counter()
    for q,points in survive.items():
        inv=inverse(mon%q,q)
        core=[(a*inv%q,b*inv%q) for a,b in zip(P,Q)]
        chord={a*inv%q for a in labels}
        assert len(chord)==k and len(core)==len(set(core))==7
        distance=lambda u,v:(u[0]-v[0])*(u[1]-v[1])%q
        high=max_extra(points|{(R.zero,R.zero)},core,chord,distance)
        bounds[(q.degree(),len(points),high)]+=1
    print("summary",n,d,k,len(masks),len(survive),sorted(bounds.items()),flush=True)
    assert all(high<10 for _,_,high in bounds)
    return bounds


if __name__=="__main__":
    args=sys.argv[1:]
    for arg in args:
        if arg!="--full": compute(int(arg),"--full" in args)
