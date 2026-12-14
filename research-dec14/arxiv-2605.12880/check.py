#!/usr/bin/env python3
"""Independent integer check from the R, P and tableau definitions. No quiver code."""
from collections import Counter
from functools import lru_cache, cached_property
from itertools import (product, combinations, combinations_with_replacement,
                       permutations, accumulate)
from math import comb

cache = lru_cache(None)
def polyadd(p, q, weight=1, shift=0):
    a = list(p) + [0]*max(0, len(q)+shift-len(p))
    for j,c in enumerate(q): a[j+shift] += c*weight
    while a and not a[-1]: a.pop()
    return tuple(a)

def mul(p,q):
    a = ()
    for j,c in enumerate(q):
        if c: a = polyadd(a,p,c,j)
    return a

@cache
def le(u,v):
    # Prefix entries in increasing order compare componentwise.
    return all(x<=y for k in range(1,len(u))
               for x,y in zip(sorted(u[:k]),sorted(v[:k])))

@cache
def inv(w):
    return sum(a>b for a,b in combinations(w,2))

def sw(w,i): return w[:i]+(w[i+1],w[i])+w[i+2:]
def longest(w): return tuple(len(w)-1-i for i in w)

@cache
def R(u,v):
    if u==v: return (1,)
    if not le(u,v): return ()
    i = next(i for i in range(len(v)-1) if v[i]>v[i+1])
    a,b = sw(u,i),sw(v,i)
    if inv(a)<inv(u): return R(a,b)
    return polyadd(polyadd((),R(u,b),-1),polyadd(R(u,b),R(a,b)),1,1)

@cache
def group(n):
    return sorted(permutations(range(n)),key=inv)

@cache
def interval_below(v):
    return [w for w in group(len(v)) if le(w,v)]

@cache
def P(u,v):
    if u==v: return (1,)
    if not le(u,v): return ()
    s = ()
    for z in interval_below(v):
        if z!=u and inv(z)>inv(u) and le(u,z):
            s = polyadd(s,mul(R(u,z),P(z,v)))
    d = inv(v)-inv(u)
    p = tuple(-x for x in s[:(d+1)//2])
    assert polyadd(s,p)==tuple(reversed(p+(0,)*(d+1-len(p))))
    assert p[0]==1 and min(p)>=0
    return p

@cache
def kl(n):
    G = group(n)
    out = {}
    for w in G:
        a = {v:sum(P(longest(w),longest(v)))*(-1)**(inv(w)-inv(v))
             for v in interval_below(w)}
        chk = Counter()
        for v,c in a.items():
            for u in interval_below(v): chk[u]+=c*sum(P(u,v))
        assert {k:v for k,v in chk.items() if v}=={w:1}
        out[w] = a
    print('order',n,'P entries',sum(len(a) for a in out.values()),
          'largest P(1)',max(abs(c) for a in out.values() for c in a.values()),flush=True)
    return out

@cache
def ribbons(a,b,U):
    if b<a: return {}
    if a==b: return {():1}
    ups = [c+1 for c in range(a,b-1) if c in U]
    r = Counter()
    for k in range(len(ups)+1):
        for cuts in combinations(ups,k):
            h = tuple(sorted((y-x for x,y in zip((a,)+cuts,cuts+(b,))),reverse=True))
            r[h] += (-1)**(len(ups)-k)
    return {h:c for h,c in r.items() if c}

@cache
def pieri(mu,k):
    if not mu: return ((k,),) if k else ((),)
    # mu interlaces nu, and nu/mu is horizontal.
    a = []
    for tail in product(*(range(y,x+1) for x,y in zip(mu,mu[1:]+(0,)))):
        head = sum(mu)+k-sum(tail)
        if head>=mu[0]: a.append((head,)+tuple(x for x in tail if x))
    return tuple(a)

@cache
def schur(h):
    if not h: return {():1}
    r=Counter()
    for mu,c in schur(h[:-1]).items():
        for lam in pieri(mu,h[-1]): r[lam]+=c
    return dict(r)

@cache
def entry_product(pairs,U):
    if not pairs: return {():1}
    r=Counter()
    u,v=pairs[0]
    for h,c in ribbons(u,v,U).items():
        for g,d in entry_product(pairs[1:],U).items():
            r[tuple(sorted(h+g, reverse=True))]+=c*d
    return {h:c for h,c in r.items() if c}

@cache
def moves(lam,sign):
    out=[]
    for i,j in combinations(range(len(lam)+1),2):
        a=list(lam)+( [0] )
        a[i]+=sign
        a[j]-=sign
        if a[-1]>=0 and all(x>=y for x,y in zip(a,a[1:])):
            out.append(tuple(x for x in a if x))
    return out

def maximal(A,B,w):
    m=len(w)
    return all(w[i]>w[i+1] or B[i]!=B[i+1] for i in range(m-1)) and all(
        w.index(i)>w.index(i+1) or A[i]!=A[i+1] for i in range(m-1))

def imms(A,B,U):
    mat=kl(len(A))
    r={v:Counter() for v in mat}
    for w,weights in mat.items():
        pairs=tuple(sorted((A[j],B[i]) for i,j in enumerate(w)))
        if any(a>b for a,b in pairs): continue
        for h,c in entry_product(pairs,U).items():
            for v,d in weights.items(): r[v][h]+=c*d
    S={}
    for v,ch in r.items():
        y=Counter()
        for h,c in ch.items():
            if c:
                for lam,d in schur(h).items(): y[lam]+=c*d
        S[v]={lam:c for lam,c in y.items() if c}
    return S

def paths(L,nlim,area):
    # Encompass all possible original single runs, up to translation.
    def go(intervals,U,active,c,used):
        if c==L:
            keys=sorted(intervals)
            yield (tuple(intervals[k][0] for k in keys),
                   tuple(intervals[k][1] for k in keys),U)
            return
        for s in (-1,1):
            for x,y in product((0,s),repeat=2):
                new=set(range(min(active)+x,max(active)+y+1))
                if not new or used+len(new)>area: continue
                if len(new|intervals.keys())>nlim: continue
                if (new-active)&intervals.keys(): continue
                t=intervals.copy()
                for k in new: t[k]=(t.get(k,(c,))[0],c+1)
                yield from go(t,U+((c-1,) if s==1 else ()),new,c+1,used+len(new))
    yield from go({0:(0,1)},(),{0},1,1)

def candidates():
    cases=set()
    for L in range(1,8):
        for A,B,U in paths(L,5,11):
            cases.add((A,B,U))
            if L>4: continue
            for m in range(1,5):
                for I,J in product(combinations_with_replacement(range(len(A)),m),repeat=2):
                    a,b=tuple(A[i] for i in I),tuple(B[j] for j in J)
                    if sum(b)-sum(a)>11: continue
                    cases.add((a,b,U))
    return sorted(cases, key=lambda x:(len(x[0]),x))

def run():
    assert ribbons(0,0,())=={():1} and ribbons(1,0,())=={}
    assert ribbons(0,2,(0,))=={(1,1):1,(2,):-1}
    assert schur((2,2))=={(4,):1,(3,1):1,(2,2):1}
    assert P((0,1,2,3),(2,3,0,1))==(1,1)
    assert imms((1,0),(3,2),())=={(0,1):{(2,2):1},(1,0):{(3,1):1,(4,):1}}
    stats=Counter()
    for A,B,U in candidates():
        stats['matrices']+=1
        stats['repeated']+=int(min(len(set(A)),len(set(B)))<len(A))
        for v,S in imms(A,B,U).items():
            args=A,B,U,v,S
            stats['immanants']+=1
            feasible=all(A[j]<=B[i] for i,j in enumerate(v))
            assert bool(S)==(feasible and maximal(A,B,v)), args
            if not S: continue
            stats['nonzero']+=1
            assert min(S.values())>0,args
            assert all(sum(l)==sum(B)-sum(A) for l in S),args
            if any(i>j>k for i,j,k in combinations(v,3)):
                stats['nonzero containing 321']+=1
            stats['supported terms']+=len(S)
            for s in (1,-1):
                stuck=[l for l in S if not any(t in S for t in moves(l,s))]
                assert len(stuck)==1 and S[stuck[0]]==1,args
    print('all checks passed',dict(stats))

if __name__=="__main__": run()

