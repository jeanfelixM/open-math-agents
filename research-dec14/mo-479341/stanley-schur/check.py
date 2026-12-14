"""Exact coefficient checks. Run with Python 3.10+ and assertions on.

Two independent calculations of the meander sum use direct overlays and
face substitution. The characters use row-assignment coefficients of
Jacobi--Trudi. A separate finite calculation in the group algebra tests
the shortening identities involving three-cycles.
"""
from collections import Counter
from itertools import permutations
from functools import cache
from math import comb, factorial
from fractions import Fraction


def cat(n):
    return comb(2*n,n)//(n+1)


@cache
def nc(n):
    if n==0:
        return ((),)
    blocks=[]
    for i in range(n):
        for a in nc(i):
            for b in nc(n-i-1):
                blocks.append((2*i+1,)+tuple(x+1 for x in a)+(0,)+tuple(x+2*i+2 for x in b))
    return tuple(blocks)


def compose(g,h):
    return tuple(g[i] for i in h)


def ctype(p):
    unseen=set(range(len(p)))
    a=[]
    while unseen:
        x=next(iter(unseen))
        k=0
        while x in unseen:
            unseen.remove(x)
            k+=1
            x=p[x]
        a.append(k)
    return tuple(sorted(a,reverse=True))


def direct(n):
    # Input on odd slots, label the other parity by the nearest index.
    a=nc(n)
    assert len(set(a))==cat(n)
    fo=[tuple(j//2 for j in w[::2]) for w in a]
    fi=[tuple(j//2 for j in w[1::2]) for w in a]
    assert all(compose(f,g)==tuple(range(n)) for f,g in zip(fo,fi))
    return Counter(ctype(compose(f,g)) for f in fi for g in fo)


def multiplied(a,b,n):
    c=Counter()
    for x,u in a.items():
        for y,v in b.items():
            if sum(x)+sum(y)<=n:
                c[tuple(sorted(x+y,reverse=True))]+=u*v
    return c


def by_faces(n,no_common):
    f=Counter({():1})
    c=Counter()
    for m in range(n+1):
        f=multiplied(f,no_common,n)
        for t,value in f.items():
            if sum(t)==n-m:
                w,r=divmod(comb(2*n,m)*value,m+1)
                assert r==0
                c[t+(1,)*m]+=w
    return c


@cache
def shapes(n,limit):
    if n==0:
        return ((),)
    return tuple((i,)+u for i in range(1,min(n,limit)+1) for u in shapes(n-i,i))


@cache
def assign(mu,caps):
    if not mu:
        return int(not any(caps))
    return sum(assign(mu[1:],tuple(sorted(caps[:i]+(c-mu[0],)+caps[i+1:])))
               for i,c in enumerate(caps) if c>=mu[0])


@cache
def jt(lam):
    # det(h_(lambda_i-i+j)), discarding terms as soon as the index is negative.
    out=Counter()
    def f(i,left,caps,sign):
        if not i:
            out[tuple(sorted(x for x in caps if x>0))]+=sign
            return
        for t,j in enumerate(left):
            a=lam[i-1]-i+j
            if a>=0:
                f(i-1,left[:t]+left[t+1:],caps+(a,),sign*(-1)**(i-1-t))
    f(len(lam),tuple(range(1,1+len(lam))),(),1)
    return out


def char(lam,mu):
    return sum(sign*assign(mu,caps) for caps,sign in jt(lam).items() if sign)


def coefficients(n,D):
    deg=0
    mass=0
    missing=[]
    beta2=0
    for lam in shapes(n,n):
        dim=char(lam,(1,)*n)
        beta=sum(u*char(lam,mu) for mu,u in D.items())
        assert dim>0 and beta>=0
        deg+=dim**2
        mass+=dim*beta
        beta2+=beta**2
        if not beta:
            missing.append(lam)
    assert deg==factorial(n) and mass==cat(n)*factorial(n)
    if n>=2:
        assert D[(2,)+(1,)*(n-2)]*(n+2)==cat(n)*2*n*(n-1)
    if n>=3:
        assert D[(3,)+(1,)*(n-3)]*(n+2)*(n+3)==cat(n)*8*n*(n-1)*(n-2)
    return missing,Fraction(beta2,cat(n)**2*factorial(n))


def algebra(n):
    e=tuple(range(n))
    parts={i:[] for i in range(2,5)}
    for g in permutations(e):
        t=ctype(g)
        if 2<=t[0]<=4 and sum(x!=1 for x in t)==1:
            parts[t[0]].append(g)
    def mul(a,b):
        d=Counter()
        for x,c in a.items():
            for y,h in b.items():
                d[compose(x,y)]+=c*h
        return d
    def times(a,j):
        return Counter({x:c*j for x,c in a.items()})
    j2=Counter()
    j3=Counter()
    poly=Counter({e:1})
    for i in e:
        j=Counter(g for g in parts[2] if max(a for a in e if g[a]!=a)==i)
        jj=mul(j,j)
        j2+=jj
        j3+=mul(jj,j)
        poly+=times(mul(poly,j),4)
    assert j2==Counter({e:comb(n,2)})+Counter(parts[3])
    assert j3==times(Counter(parts[2]),2*n-3)+Counter(parts[4])
    assert len(poly)==factorial(n)
    assert all(x==4**(n-len(ctype(g))) for g,x in poly.items())
    shared=Counter(compose(g,h) for g in parts[3] for h in parts[2]
                   if any(g[i]!=i and h[i]!=i for i in e))
    assert shared==times(Counter(parts[2]),2*(n-2))+times(Counter(parts[4]),4)


if __name__=="__main__":
    assert __debug__
    F=Counter({():1})
    print("n pairs types zeros E_Pl[B^2]")
    for n in range(1,9):
        D=direct(n)
        F.update({t:v for t,v in D.items() if 1 not in t})
        assert D==by_faces(n,F)
        assert sum(D.values())==cat(n)**2
        zeros,ratio=coefficients(n,D)
        print(n,sum(D.values()),len(D),zeros,ratio,flush=True)
        if n<=7:
            algebra(n)
    assert (F[2,],F[3,],F[4,],F[2,2])==(2,8,42,20)
    print("Exact group algebra through 7 and all face and Schur checks through 8 passed.")

