"""Trilateration and elimination for the triangular and square angular families."""

import sys
from collections import Counter
from itertools import combinations,product
from sympy import QQ
from sympy.polys.rings import ring


PATTERNS = [
    (3,((0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1))),
    (3,((0,0),(0,1),(0,2),(1,0),(1,1),(2,0),(2,1),(2,2))),
    (3,((0,0),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2),(3,0))),
    (3,((0,0),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2),(3,1))),
    (4,((0,0),(0,1),(0,2),(0,3),(1,0),(1,1),(1,2),(1,3))),
    (4,((0,0),(0,2),(1,0),(1,1),(1,2),(1,3),(2,0),(2,2))),
    (4,((0,0),(0,2),(1,0),(1,1),(1,2),(1,3),(2,1),(2,3))),
]


def compute(n):
    d,sites=PATTERNS[n]
    K=QQ.cyclotomic_field(d)
    R,z=ring('z',K)
    w=max(a for a,b in sites)
    mon=z**w
    phase=lambda a,b: z**(w+a)*K.unit**(b%d)
    P=[phase(a,b) for a,b in sites]
    Q=[phase(-a,-b) for a,b in sites]
    labels=list(dict.fromkeys(2*mon-phase(a-c,b-e)-phase(c-a,e-b)
                               for (a,b),(c,e) in combinations(sites,2)))
    k=len(labels); misses=8-k
    # Actual symmetries of the configuration at a fixed z. Reflections send
    # p to z^w * omega^b * conjugate(p). Keep one anchor triple per orbit.
    actions=[]
    for sign in (-1,1):
        j=w if sign<0 else 0
        for b in range(d):
            image=[(j+sign*e,(b+sign*t)%d) for e,t in sites]
            if set(image)==set(sites): actions.append((sign,j,b,[sites.index(v) for v in image]))
    masks=sorted({min(tuple(sorted(per[l] for l in ids)) for _,_,_,per in actions)
                  for ids in combinations(range(11-(2*k-8)),3)})
    print(n,'labels',k,'anchor triples',len(masks),flush=True)
    counts=[0,0,0];survive={}
    # All roots of z^l=1 with d|l and l<=32 already occur on regular hosts.
    trivial=R.one
    for l in range(d,33,d):
        h=z**l-1
        trivial*=h.exquo(h.gcd(trivial))
    def conjugate(c):
        ans=K.zero
        for u in c.to_list(): ans=ans*K.unit**(d-1)+K.convert(u)
        return ans
    def unit_factor(q):
        # If z is on the unit circle, q and its conjugate reciprocal vanish
        # there. Irreducibility forces the two polynomials to be proportional.
        reciprocal=R.from_dict({(q.degree()-j,):conjugate(c) for (j,),c in q.items()})
        return reciprocal.monic()==q.monic()
    def root_conditions(vals):
        nonold=list(dict.fromkeys(u for u in vals if u not in old))
        for choices in combinations(nonold,misses+1):
            eqs=[u-v for u,v in combinations(choices,2)]+[u-v for u in choices for v in old]
            yield eqs
    for ids in masks:
        i,j,h=ids
        A,B=Q[i]-Q[j],P[i]-P[j]
        C,E=Q[i]-Q[h],P[i]-P[h]
        D=A*E-B*C;D2=D*D
        old=[v*D for v in labels]
        for a,b,c in product(labels,repeat=3):
            counts[0]+=1
            x=(b-a)*E-(c-a)*B; y=A*(c-a)-C*(b-a)
            unit=x*y-D2
            if not x or not y or not unit: continue
            F=mon*(x*y+D2)-D*(x*Q[i]+y*P[i]+a*D)
            vals=[a*D+x*(Q[i]-e)+y*(P[i]-f) for e,f in zip(Q,P)]
            conditions=root_conditions(vals)
            if F: initial=[F]
            else:
                first=next(conditions,None)
                if first is None:
                    print('generic extra pin',n,ids,flush=True)
                    raise AssertionError('unhandled generic pin')
                initial=first
            for f in initial:
                if not f or f.degree()<1: continue
                f=f.exquo(f.gcd(f.diff(z))).monic()
                for bad in (trivial,z,D,unit,x,y):
                    if f.degree()<1: break
                    f=f.exquo(f.gcd(bad))
                if f.degree()<1: continue
                counts[1]+=1
                for row in root_conditions(vals):
                    rem=R.one
                    for eq in row:
                        rem=rem*(eq%f)%f
                        if not rem: break
                    f=f.gcd(rem)
                    if f.degree()<1: break
                if f.degree()>0:
                    counts[2]+=1
                    for q,_ in f.factor_list()[1]:
                        q=q.monic()
                        if not unit_factor(q): continue
                        dd=D%q
                        inv,_,g=dd.gcdex(q)
                        assert g.degree()==0
                        inv=inv/g.LC
                        px,py=x*inv%q,y*inv%q
                        pts=survive.setdefault(q,set())
                        for sign,j,b,_ in actions:
                            scale=(z**j*K.unit**b)%q
                            dual,_,const=scale.gcdex(q)
                            dual=dual/const.LC
                            a0,b0=(px,py) if sign>0 else (py,px)
                            pts.add((a0*scale%q,b0*dual%q))
        print('finished',n,ids,counts,'unit factors',len(survive),flush=True)
    bounds=[]
    for q,points in survive.items():
        inv,_,g=mon.gcdex(q)
        assert g.degree()==0
        inv=inv/g.LC
        core=[(a*inv%q,b*inv%q) for a,b in zip(P,Q)]
        chord={a*inv%q for a in labels}
        assert len(chord)==k and len(core)==len(set(core))==8
        def distance(u,v): return (u[0]-v[0])*(u[1]-v[1])%q
        pins=sorted(points,key=str)+[(R.zero,R.zero)]
        def best(chosen,available,used):
            high=len(chosen)
            for idx,a in enumerate(available):
                if len(chosen)+len(available)-idx<=high: break
                palette=used|{distance(a,b) for b in core+chosen}
                if len(palette)<=8:
                    high=max(high,best(chosen+[a],available[idx+1:],palette))
            return high
        bounds.append((q.degree(),len(points),best([],pins,chord)))
    print('final',n,counts,'(degree, pins, compatible including centre) frequencies:',
          sorted(Counter(bounds).items()),flush=True)
    assert all(size<9 for _,_,size in bounds)
    if n==4:
        assert len(bounds)==92 and sum(size==6 for _,_,size in bounds)==8
        assert all((degree,pins)==(1,12) if size>2 else True for degree,pins,size in bounds)
        assert all(size in (1,2,6) for _,_,size in bounds)
    if n==1:
        assert Counter(bounds)=={(2,1,1):6,(3,1,1):6}
    if n in (0,2,3,5,6):
        assert not bounds


if __name__=='__main__':
    for n in sys.argv[1:] or range(len(PATTERNS)): compute(int(n))
