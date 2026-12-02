"""Specialize the retained phase and bound simultaneous seeds at the other."""
from functools import cache
from itertools import combinations
from pathlib import Path
import sys
from sympy import QQ,Poly,Symbol
from sympy.polys.rings import ring
from curves import families
from projection import build,records


def has_unit(h):
    a=h.gens[0]
    if h.degree()==1: return abs(h.nth(0)/h.nth(1))==1
    d=h.degree()//2
    cos=[2,a]
    for j in range(2,d+1): cos.append((a*cos[-1]-cos[-2]).expand())
    trace=h.nth(d)+sum(h.nth(d+j)*cos[j] for j in range(1,d+1))
    return bool(Poly(trace,a).count_roots(-2,2))


def solve(n,swap,h,selected=None,aligned=False):
    if not has_unit(h): return 0
    if h.degree()==1:
        K=QQ; beta=QQ.convert(-h.nth(0)/h.nth(1))
    else:
        K=QQ.alg_field_from_poly(h,"b"); beta=K.unit
    V,T=ring("T",K)
    W=[K.one]
    @cache
    def at(f):
        coeff={}
        for (i,j),v in f.items():
            while len(W)<=j: W.append(W[-1]*beta)
            coeff[i]=coeff.get(i,K.zero)+W[j]*K.convert(v)
        return V.from_dict({(i,):a for i,a in coeff.items() if a})
    sites,H,P,Q,L,taboo=build(n,swap,aligned)
    fixed=[at(b) for b in taboo]
    if any(not v for v in fixed): return 0
    @cache
    def conj(a):
        if K==QQ: return a
        out=K.zero
        for c in a.to_list(): out=out/beta+K.convert(c)
        return out
    groups={}
    any_seed=set()
    possible={}
    for seed,norm,rows,bad,_,_ in records(n,swap,selected,aligned):
        banned=[T,*fixed,*[at(q) for q in bad]]
        if any(not q for q in banned): continue
        gates=[]
        for row in rows:
            row=[at(a) for a in row]
            if all(row): gates.append(row)
        F=at(norm)
        if not F and not gates:
            any_seed.add(seed); continue
        accept=V.one
        for f in ([F] if F else gates[0]):
            if f.degree()<1: continue
            f=f.exquo(f.gcd(f.diff(T))).monic()
            for b in banned:
                f=f.exquo(f.gcd(b))
                if f.degree()<1:break
            if f.degree()<1:continue
            mirrored=V.from_dict({(f.degree()-i,):conj(a) for (i,),a in f.items()})
            f=f.gcd(mirrored)
            if f.degree()<1:continue
            for gate in gates:
                rem=V.one
                for eq in gate:
                    rem=rem*(eq%f)%f
                    if not rem:break
                f=f.gcd(rem)
                if f.degree()<1:break
            if f.degree()>0: accept*=f.exquo(f.gcd(accept))
        if accept.degree()>0: possible[seed]=accept.monic()
    for seed,f in possible.items():
        fresh={}
        for g,S in groups.items():
            common=g.gcd(f)
            if common.degree()>0:
                fresh[common.monic()]=S|{seed}
                g=g.exquo(common)
                f=f.exquo(common)
            if g.degree()>0: fresh[g.monic()]=S
        if f.degree()>0: fresh[f.monic()]={seed}
        groups=fresh
    out=len(any_seed)+max(map(len,groups.values()),default=0)
    print("fiber",n,str(h.as_expr()),"generic",len(any_seed),"maximum pin seeds",out,flush=True)
    return out


def read_poly(s):
    w=Symbol("w")
    return Poly(s.replace("^","**"),w,domain=QQ)


if __name__=="__main__":
    n=int(sys.argv[1])
    H=Path(__file__).with_name(f"critical-{n}.txt").read_text().splitlines()
    for pos,p in enumerate(H):
        if len(sys.argv)>2 and pos not in set(map(int,sys.argv[2:])): continue
        assert solve(n,True,read_poly(p))<10
