from functools import lru_cache
from collections import Counter
from math import comb
import sys
@lru_cache(None)
def nc(n):
    if n==0:return ((),)
    def invert(p):return tuple(p.index(i) for i in range(len(p)))
    return tuple((i,)+invert(x)+tuple(j+i+1 for j in y)
        for i in range(n) for x in nc(i) for y in nc(n-i-1))
def cycle(p):
    u=list(range(len(p)))
    lengths=[]
    while u:
        i=u[0];j=0
        while i in u:
            u.remove(i);j+=1;i=p[i]
        lengths.append(j)
    return tuple(sorted(lengths,reverse=True))
@lru_cache(None)
def char(lam,mu):
    if not mu:return int(not lam)
    r=len(lam)
    ans=0
    for i,x in enumerate(lam):
        b=[a-j for j,a in enumerate(lam)]
        b[i]-=mu[0]
        if b[i] in b[i+1:] or b[i]<1-r:continue
        pos=i+sum(a>b[i] for a in b[i+1:])
        b.sort(reverse=True)
        nu=tuple(a+j for j,a in enumerate(b) if a+j>0)
        ans+=(-1)**(pos-i)*char(nu,mu[1:])
    return ans
@lru_cache(None)
def counts(n):
    L=nc(n)
    assert len(set(L))==len(L)==comb(2*n,n)//(n+1)
    return Counter(map(cycle,L))
def direct(lam):
    return sum(c*char(lam,t) for t,c in counts(sum(lam)).items())
def transpose(h): return tuple(sum(i>=j for i in h) for j in range(1,max(h)+1))
if __name__=="__main__":
    n=0
    for line in sys.stdin:
        typ,*d=line.split()
        assert typ=='sample'
        a,b,c,*cols=map(int,d)
        v=direct(transpose(cols))
        assert (v%163,v%167,v%173)==(a,b,c),(v,cols,a,b,c)
        n+=1
    assert n==271,n
    print("checked",n,"shapes by noncrossing matchings and rim hooks through n=12")

