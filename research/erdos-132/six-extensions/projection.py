"""Eliminate one phase by exact rational resultants, retaining unit roots."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations,product
from pathlib import Path
from curves import R,z,w,families,masks
import sys


@cache
def primitive(f):
    """Make Laurent associates identical without losing a torus point."""
    if not f: return f
    a=min(i for i,j in f);b=min(j for i,j in f)
    if a or b: f=f.exquo(z**a*w**b)
    return f.monic()


@cache
def factors(f):
    return tuple(q.monic() for q,_ in f.factor_list()[1])


@cache
def trace_polynomial(q,f):
    rem=f%q
    if not rem: return None
    if rem.degree(z)<0: raise ValueError("zero residual")
    # Take the resultant of the original polynomial. Subtracting multivariate
    # multiples of q leaves the same possible common finite points.
    h=q.resultant(rem)
    assert h
    reverse=h.ring.from_dict({(h.degree()-j,):v for (j,),v in h.items()})
    return h.gcd(reverse)


@cache
def unit_factors(h):
    if h.degree()<=0: return set()
    out=set()
    for f,_ in h.factor_list()[1]:
        r=f.ring.from_dict({(f.degree()-j,):v for (j,),v in f.items()})
        if (0,) in f and r.monic()==f.monic(): out.add(f.monic())
    return out


@cache
def trace_factors(q,f):
    return unit_factors(trace_polynomial(q,f))


def project_intersection(q,gates):
    remaining=None
    for gate in gates:
        eqs={primitive(e) for e in gate}
        if any(not eq%q for eq in eqs): continue
        current={trace_polynomial(q,eq) for eq in eqs}
        current={h for h in current if h.degree()>0}
        if remaining is None: remaining=current
        else:
            remaining={c for a in remaining for b in current if (c:=a.gcd(b)).degree()>0}
        if not remaining: break
    if remaining is None: return None
    return {f for h in remaining for f in unit_factors(h)}


def build(n,swap,aligned=False):
    sites=[(j,i,s) if swap else (i,j,s) for i,j,s in families[n]]
    if aligned:
        original={3:(0,1,2),4:(2,3,5),5:(1,2,3)}[n]
        order=list(original)+[i for i in range(6) if i not in original]
        a,b,t=sites[order[0]]
        sites=[(sites[i][0]-a,sites[i][1]-b,t*sites[i][2]) for i in order]
    M=max(i for i,j,s in sites)-min(i for i,j,s in sites)
    N=max(j for i,j,s in sites)-min(j for i,j,s in sites)
    H=z**M*w**N
    phase=lambda i,j,s:s*z**(M+i)*w**(N+j)
    P=[phase(i,j,s) for i,j,s in sites];Q=[phase(-i,-j,s) for i,j,s in sites]
    L=list(dict.fromkeys(2*H-phase(i-a,j-b,s*r)-phase(a-i,b-j,s*r)
                         for (i,j,s),(a,b,r) in combinations(sites,2)))
    k=len(L);room=8-k
    taboo={q for f in [*L,*(a-b for a,b in combinations(L,2))] for q in factors(primitive(f))}
    return sites,H,P,Q,L,taboo


def records(n,swap,selected=None,aligned=False,partition=None):
    sites,H,P,Q,L,taboo=build(n,swap,aligned)
    k=len(L);room=8-k
    for tri in ([(0,1,2)] if aligned else masks(sites,k)):
        i,j,h=tri
        A,B=Q[i]-Q[j],P[i]-P[j]
        C,E=Q[i]-Q[h],P[i]-P[h]
        raw=A*E-B*C
        divisors=raw.factor_list()[1]
        for ids in product(range(k),repeat=3):
            if partition is not None and ids[0]!=partition: continue
            seed=tri,ids
            if selected is not None and seed not in selected: continue
            a,b,e=[L[s] for s in ids]
            x=(b-a)*E-(e-a)*B;y=A*(e-a)-C*(b-a)
            D=raw
            if not x or not y: continue
            for f,m in divisors:
                for _ in range(m):
                    if x%f or y%f: break
                    x=x.exquo(f); y=y.exquo(f); D=D.exquo(f)
            unit=x*y-D*D
            if not unit: continue
            F=H*(x*y+D*D)-D*(x*Q[i]+y*P[i]+a*D)
            vals=list(dict.fromkeys(a*D+x*(Q[i]-q)+y*(P[i]-p) for p,q in zip(P,Q)))
            old=[D*v for v in L]
            new=[t for t in vals if t not in old]
            gates=[]
            for subset in combinations(new,room+1):
                gates.append([u-v for u,v in combinations(subset,2)]+[u-v for u in subset for v in old])
            yield seed,F,gates,(D,x,y,unit),vals,old


def project(n,swap,late=False,aligned=False,partition=None):
    sites,H,P,Q,L,taboo=build(n,swap,aligned)
    potential=defaultdict(set);curves=defaultdict(set)
    num=0
    for seed,F,gates,bad,_,_ in records(n,swap,aligned=aligned,partition=partition):
        num+=1
        initial=[F] if F else gates[0] if gates else []
        assert initial,("generic pin",n,seed)
        polys={q for p in initial for q in factors(primitive(p))}-taboo
        for q in polys:
            if any(not f%q for f in bad): continue
            if q.degree(z)==0:
                h=q.drop(z).monic()
                reverse=h.ring.from_dict({(h.degree()-j,):v for (j,),v in h.items()})
                if reverse.monic()==h:
                    potential[h].add(seed)
                continue
            pr=None
            if late:
                pr=project_intersection(q,gates)
            else:
                for gate in gates:
                    eqs={primitive(e) for e in gate}
                    if any(not eq%q for eq in eqs): continue
                    vals=set()
                    for eq in eqs:
                        vals.update(trace_factors(q,eq))
                    pr=vals if pr is None else pr&vals
                    if not pr: break
            if pr is None: curves[q].add(seed)
            else:
                for h in pr: potential[h].add(seed)
        if num%64==0:print("projection progress",n,swap,num,len(potential),len(curves),flush=True)
    if partition is not None: return potential,curves
    universal=set().union(*curves.values()) if curves else set()
    critical={h:seeds|universal for h,seeds in potential.items() if len(seeds|universal)>=10}
    print("projection",n,swap,"curve seed total",len(universal),"factor frequencies",
          sorted(Counter(len(s|universal) for s in potential.values()).items()),
          "large",sorted((str(h),len(seeds)) for h,seeds in critical.items()),flush=True)
    if swap:
        output=Path(__file__).with_name(f"critical-{n}.txt")
        if output.exists():
            from fibers import read_poly
            assert {read_poly(str(h)).monic() for h in critical}=={
                read_poly(s).monic() for s in output.read_text().splitlines() if s}
    return potential,curves


if __name__=="__main__":
    for arg in sys.argv[1:]:
        if arg!="--late": project(int(arg),True,"--late" in sys.argv)
