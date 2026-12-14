"""Verify Newton polygon bounds and p-core polynomial residues by deletion."""
from check import *
from padic import vp,hlist,poly
from collections import Counter

def core(shape,p):
    n=len(shape)
    b=[v+n-j-1 for j,v in enumerate(shape)]
    by=Counter(x%p for x in b)
    packed=sorted((r+k*p for r,w in by.items() for k in range(w)),reverse=True)
    return tuple(a-n+i+1 for i,a in enumerate(packed) if a-n+i+1)

def check_power(shape,p,hooks,A):
    n=sum(shape)
    w={}
    q=p
    while q<=n:
        w[q]=sum(h%q==0 for h in hooks)
        assert q*w[q]==n-sum(core(shape,q))
        q*=p
    d={0,n}|{q*c for q,c in w.items()}
    for s,a in enumerate(A):
        bound=sum(max(0,c-s//q) for q,c in w.items())
        actual=vp(a,p)
        assert actual>=bound and (s not in d or actual==bound),(shape,p,s,w,actual,bound)
    c=core(shape,p)
    assert all((a-b)%p==0 for a,b in zip(A,[0]*(n-sum(c))+poly(c),strict=True))

if __name__=="__main__":
    count=diagrams=0
    for n in range(0,29):
        for s in chars.parts(n):
            diagrams+=1
            hooks=hlist(s)
            A=poly(s)
            for p in (2,3,5,7,11,13,17,19,23):
                check_power(s,p,hooks,A)
                count+=1
    print(f'{diagrams} diagrams through area {n}. Checked {count} diagram-prime pairs (all primes through 23).')
