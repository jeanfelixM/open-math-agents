"""Injective modular certificate for nine sites of a regular polygon."""

from itertools import combinations
from math import isqrt
from sympy import QQ


def prime(x): return x>1 and all(x%k for k in range(2,isqrt(x)+1))


def eval_coefficient(a,p,g):
    out=0
    for v in a.to_list():
        out=(out*g+int(v.numerator)*pow(int(v.denominator),-1,p))%p
    return out


def model(m):
    K=QQ.cyclotomic_field(2*m)
    z=K.unit
    U=[z**j+z**((-j)%(2*m)) for j in range(2*m)]
    labels=list(dict.fromkeys(2-U[2*j] for j in range(1,m)))
    polys=[(u,1-a) for u in set(U) for a in labels]
    tests=[u*u-4*c for u,c in polys]
    for (u,c),(v,d) in combinations(polys,2):
        if u!=v:
            N,D=c-d,u-v
            tests.append(N*N-u*N*D+c*D*D)
    # Distinct candidate roots of the monic quadratics stay distinct:
    # no distinct roots of one quadratic merge, and no new common root of
    # two different quadratics is created. Include 0,+1,-1 among tests.
    tests.extend(r*r-u*r+c for u,c in polys for r in (-1,0,1))
    for p in range(1000,50000):
        if (p-1)%(2*m) or not prime(p): continue
        g=next(x for x in range(2,p) if pow(x,2*m,p)==1
               and len({pow(x,k,p) for k in range(2*m)})==2*m)
        if all(not e or eval_coefficient(e,p,g) for e in tests):
            return p,g
    raise AssertionError('no good prime')


def run(m):
    p,g=model(m)
    # u+v*T in F_{p^2} is encoded u+p*v, with T^2 a nonsquare.
    nonsquare=next(x for x in range(2,p) if pow(x,(p-1)//2,p)==p-1)
    def add(a,b): return (a%p+b%p)%p+p*((a//p+b//p)%p)
    def sub(a,b): return (a%p-b%p)%p+p*((a//p-b//p)%p)
    def mul(a,b):
        return (a%p*(b%p)+nonsquare*(a//p)*(b//p))%p+p*((a%p*(b//p)+(a//p)*(b%p))%p)
    def scale(a,s): return mul(a,s%p)
    def dist(a,b): return mul(sub(a[0],b[0]),sub(a[1],b[1]))
    roots={i*i%p:i for i in range((p+1)//2)}
    roots.update({nonsquare*i*i%p:p*i for i in range(1,(p+1)//2)})
    assert len(roots)==p
    powg=[pow(g,i,p) for i in range(2*m)]
    sites=[(powg[2*i],powg[-2*i]) for i in range(m)]
    old={dist(sites[0],v) for v in sites[1:]}
    cap=8-len(old)
    candidates={(0,0)}
    for a in range(m):
        u={ (powg[(2*i-a)%(2*m)]+powg[(a-2*i)%(2*m)])%p for i in range(m)}
        for v in u:
            for h in old:
                w=roots[(v*v-4*(1-h))%p]
                for root in (w,sub(0,w)):
                    r=scale(add(v,root),pow(2,-1,p))
                    if r in (0,1,p-1): continue
                    candidates.add((scale(r,powg[a]),scale(r,powg[-a])))
    maximum=0
    holes=set()
    for lost in combinations(range(m),m-9):
        rep=min(tuple(sorted((s*i+j)%m for i in lost)) for s in (-1,1) for j in range(m))
        holes.add(rep)
    for lost in sorted(holes):
        core=[a for i,a in enumerate(sites) if i not in lost]
        initial=[(w,{dist(w,v) for v in core}-old) for w in candidates]
        initial=[x for x in initial if len(x[1])<=cap]
        points=[x[0] for x in initial]
        masks=[x[1] for x in initial]
        pairs=[[set() if i==j else {dist(u,v)}-old for i,u in enumerate(points)]
               for j,v in enumerate(points)]
        def grow(chosen,available,used):
            best=len(chosen)
            for k,i in enumerate(available):
                if len(chosen)+len(available)-k<=best: break
                palette=used|masks[i]
                for j in chosen: palette|=pairs[i][j]
                if len(palette)>cap: continue
                future=[j for j in available[k+1:] if len(palette|masks[j]|pairs[i][j])<=cap]
                best=max(best,grow(chosen+[i],future,palette))
            return best
        result=grow([],list(range(len(points))),set())
        print(m,p,lost,'candidate pins',len(points),'max offcircle',result,flush=True)
        maximum=max(maximum,result)
    assert maximum=={9:3,10:2,12:3}[m],(m,maximum)


if __name__=='__main__':
    for m in (9,10,12): run(m)
