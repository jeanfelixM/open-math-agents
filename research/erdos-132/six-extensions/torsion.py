"""Find concrete exceptional full-rank cores and certify their pins exactly."""
from functools import cache
from itertools import combinations,product
from math import gcd,isqrt
import sys
from sympy import QQ
from curves import families


@cache
def field(m):
    p=m*((100000//m)+1)+1
    while any(p%j==0 for j in range(2,isqrt(p)+1)): p+=m
    for a in range(2,p):
        g=pow(a,(p-1)//m,p)
        if len({pow(g,i,p) for i in range(m)})==m: return p,[pow(g,i,p) for i in range(m)]


def exact(m,S,ids,hit):
    K=QQ.cyclotomic_field(m)
    U=[K.unit**i for i in range(m)]
    core=[(U[i],U[-i]) for i in S]
    O={2-U[(a-b)%m]-U[(b-a)%m] for a,b in combinations(S,2)}
    a,b,c=[2-U[i]-U[-i] for i in hit]
    p,j,h=[core[i] for i in ids]
    A,B=p[1]-j[1],p[0]-j[0];C,E=p[1]-h[1],p[0]-h[0]
    D=A*E-B*C
    x=((b-a)*E-(c-a)*B)/D;y=(A*(c-a)-C*(b-a))/D
    if not x or not y or x*y==K.one:return None
    ds=[(x-v)*(y-w) for v,w in core]
    if ds[ids[0]]!=a or len(O|set(ds))>8:return None
    # Conjugation of the three real label equations fixes their unique
    # bilinear-coordinate pair after swapping its two entries.
    return x,y,len(O),len(O|set(ds))


def scan(n,limit=50):
    target=[14,16,15,17,17,17][n]
    T=families[n]
    for m in range(8,limit+1):
        if any(e<0 for _,_,e in T) and m%2:continue
        p,V=field(m)
        units=[u for u in range(1,m) if gcd(u,m)==1]
        seen=set()
        for r,s in product(range(m),repeat=2):
            S=tuple((a*r+b*s+(m//2 if e<0 else 0))%m for a,b,e in T)
            if len(set(S))<6 or gcd(m,*S)!=1:continue
            D={(i-j)%m for i in S for j in S}
            if len(D)!=target:continue
            key=min(tuple(sorted((u*i)%m for i in S)) for u in units)
            if key in seen:continue
            seen.add(key)
            core=[(V[i],V[-i]) for i in S]
            old={min(q,m-q):(2-V[q]-V[-q])%p for q in D if q}
            O=set(old.values())
            for ids in ((0,1,2),):
                (x0,y0),(x1,y1),(x2,y2)=[core[i] for i in ids]
                A,B=(y0-y1)%p,(x0-x1)%p
                C,E=(y0-y2)%p,(x0-x2)%p
                inv=pow((A*E-B*C)%p,-1,p)
                for hit in product(old,repeat=3):
                    a,b,c=[old[i] for i in hit]
                    x=((b-a)*E-(c-a)*B)*inv%p
                    y=(A*(c-a)-C*(b-a))*inv%p
                    if not x or not y or x*y%p==1 or (x-x0)*(y-y0)%p!=a:continue
                    vals={(x-u)*(y-v)%p for u,v in core}
                    if len(O|vals)>8:continue
                    out=exact(m,S,ids,hit)
                    if out is not None:
                        print("witness",n,"host",m,"phase exponents",r,s,"core",S,
                              "anchor chord indices",hit,"old/total",out[2:],flush=True)
                        return m,r,s,ids,hit
    print("no witness in search",n,limit,flush=True)


if __name__=="__main__":
    if not sys.argv[1:]:
        for m,S,hit,terms,expected in [(18,(0,1,3,4,6,7),(7,5,3),(3,4),7),
                                       (30,(0,3,5,7,9,12),(5,3,2),(0,12),8)]:
            p,q,k,n=exact(m,S,(0,1,2),hit)
            K=QQ.cyclotomic_field(m)
            assert p==sum((K.unit**i for i in terms),K.zero)
            assert q==sum((K.unit**((-i)%m) for i in terms),K.zero)
            assert k==n==expected
            print("verified exact exceptional pin",m,terms,k,flush=True)
    else:
        for n in map(int,sys.argv[1:]): scan(n)
