"""Cross-check the three residual support inequalities against direct strip addition."""
from functools import lru_cache

@lru_cache(None)
def parts(n,m=None):
    if n==0: return ((),)
    if m is None:m=n
    return tuple((a,)+b for a in range(min(n,m),0,-1) for b in parts(n-a,a))

def single(mu):
    for i in range(len(mu)+1):
        a=mu+(0,)
        if i and a[i-1]<=a[i]:continue
        row=a[:i]+(a[i]+1,)+a[i+1:]
        yield row if row[-1] else row[:-1],i,a[i]

@lru_cache(None)
def support(a,j,k):
    if a+j+k==0:return {()}
    if a:return {x for mu in support(a-1,j,k) for x,i,b in single(mu)}
    if j:return {x for mu in support(a,j-1,k) for r,i,b in single(mu)
                 for x,u,v in single(r) if b!=v}
    return {x for mu in support(a,j,k-1) for r,i,b in single(mu)
            for x,u,v in single(r) if i!=u}

def criterion(lam,a,j,k):
    return sum(lam[:j])>=2*j and sum(min(t,k) for t in lam)>=2*k and sum(max(t-k,0) for t in lam[j:])<=a

if __name__=='__main__':
    total=0
    for degree in range(21):
        for r in range(degree//2+1):
            a=degree-2*r
            for j in range(r+1):
                k=r-j
                data=support(a,j,k)
                test={lam for lam in parts(degree) if criterion(lam,a,j,k)}
                assert data==test,(a,j,k,data^test)
                total+=len(parts(degree))
    print(total,'support tests passed through degree 20.')
