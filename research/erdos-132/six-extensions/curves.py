"""Use two exact transversal slices to control all algebraic pin curves."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,product
from pathlib import Path
import sys

from sympy import QQ
from sympy.polys.rings import ring


R,z,w=ring("z,w",QQ)
U,t=ring("t",QQ)
families=[
    [(0,0,1),(0,0,-1),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)],
    [(0,0,1),(0,0,-1),(1,0,1),(0,1,1),(1,1,1),(1,1,-1)],
    [(i,j,1) for i in range(3) for j in range(2)],
    [(0,0,1),(1,0,1),(2,0,1),(3,0,1),(0,1,1),(1,1,1)],
    [(0,0,1),(1,0,1),(0,1,1),(1,1,1),(1,2,1),(2,1,1)],
    [(0,0,1),(0,1,1),(1,1,1),(2,1,1),(3,1,1),(3,2,1)],
]


def masks(sites,k):
    """Choose triangles covering every possible hit set, without symmetry."""
    good=list(map(set,combinations(range(6),6-2*(8-k))))
    triples=list(combinations(range(6),3))
    result=[]
    while good:
        def score(ids):
            spread=sum(max(sites[j][a] for j in ids)-min(sites[j][a] for j in ids) for a in (0,1))
            return -sum(set(ids)<=v for v in good),spread,ids
        h=min(triples,key=score)
        assert any(set(h)<=v for v in good)
        result.append(h)
        good=[v for v in good if not set(h)<=v]
    return result


def compute(n,swap,c):
    sites=[(j,i,s) if swap else (i,j,s) for i,j,s in families[n]]
    M=max(i for i,j,s in sites); N=max(j for i,j,s in sites)
    H=z**M*w**N
    phase=lambda i,j,s:s*z**(M+i)*w**(N+j)
    P=[phase(i,j,s) for i,j,s in sites];Q=[phase(-i,-j,s) for i,j,s in sites]
    L=list(dict.fromkeys(2*H-phase(i-a,j-b,s*r)-phase(a-i,b-j,s*r)
                         for (i,j,s),(a,b,r) in combinations(sites,2)))
    k=len(L); room=8-k
    @cache
    def at(f):
        coeff=defaultdict(int)
        for (i,j),val in f.items(): coeff[j]+=c**i*val
        return U.from_dict({(j,):v for j,v in coeff.items() if v})
    # The actual full-rank angular problem requires six distinct anchors
    # and k distinct nonzero old labels. These divisors may be discarded.
    fixed_bad=[z,w,*L,*[a-b for a,b in combinations(L,2)]]
    seen=defaultdict(set); generic=set(); seed_count=0
    tests=masks(sites,k)
    for tri in tests:
        i,j,h=tri
        A,B=Q[i]-Q[j],P[i]-P[j]
        C,E=Q[i]-Q[h],P[i]-P[h]
        D=A*E-B*C; D2=D*D
        old={v*D for v in L}
        for label_ids in product(range(k),repeat=3):
            seed=(tri,label_ids)
            a,b,e=[L[s] for s in label_ids]
            x=(b-a)*E-(e-a)*B; y=A*(e-a)-C*(b-a)
            unit=x*y-D2
            if not x or not y or not unit: continue
            F=H*(x*y+D2)-D*(x*Q[i]+y*P[i]+a*D)
            vals={a*D+x*(Q[i]-q)+y*(P[i]-p) for p,q in zip(P,Q)}
            new=vals-old
            gates=[]
            for S in combinations(new,room+1):
                gates.append([u-v for u,v in combinations(S,2)]+[u-v for u in S for v in old])
            if not F and not gates:
                generic.add(seed)
                continue
            seed_count+=1
            for initial in ([F] if F else gates[0]):
                if initial.degree(w)<1: continue
                first=at(initial)
                assert first.degree()==initial.degree(w),(n,swap,c,seed,"degree drop")
                g=first
                for gate in gates:
                    rem=U.one
                    for eq in gate:
                        rem=(rem*(at(eq)%g))%g
                        if not rem: break
                    g=g.gcd(rem)
                    if g.degree()<1: break
                if g.degree()<1: continue
                # Remove factors corresponding to globally inadmissible
                # curves from the INITIAL equation. Matching is done with
                # full multiplicities, so collisions on this slice cannot
                # accidentally remove an admissible dominant component.
                a0=initial; f0=first
                for bad in [*fixed_bad,D,x,y,unit]:
                    h0=g.gcd(at(bad))
                    if h0.degree()<1: continue
                    while h0.degree()>0 and g.degree()>0:
                        div=a0.gcd(bad)
                        if div.degree(w)<1: break
                        a0=a0.exquo(div)
                        evaluated=at(div)
                        assert evaluated.degree()==div.degree(w)
                        f0=f0.exquo(evaluated)
                        g=g.gcd(f0)
                        h0=g.gcd(at(bad))
                    if g.degree()<1: break
                if g.degree()<1: continue
                for q,_ in g.factor_list()[1]:
                    seen[q.monic()].add(seed)
        print("progress",n,"reverse",swap,"triple",tri,"factors",len(seen),"generic",len(generic),flush=True)
    cnt=Counter(len(seeds) for seeds in seen.values())
    print("summary",n,swap,c,k,len(tests),seed_count,"generic",len(generic),
          "factor-seed counts",sorted(cnt.items()),flush=True)
    if c==11:
        expected=[(8,8),(1,1),(3,9),(0,0),(0,0),(0,0)][n][int(swap)]
        assert not generic and max(cnt,default=0)==expected
    return generic,seen


if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for swap in (False,True): compute(n,swap,11)
