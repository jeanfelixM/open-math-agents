"""Exact checks for the formulas in two-orbits.md. Run with Python 3."""
from math import comb, factorial, prod, perm as falling
from fractions import Fraction
from functools import cache
from collections import Counter
import chars

def cycle(shape,r):
    n=sum(shape)
    h=len(shape)
    b=[v+h-i for i,v in enumerate(shape,1)]
    x=sum(falling(u,r)*prod(Fraction(u-r-v,u-v) for v in b if v!=u) for u in b)
    assert int(x)==x
    if r>n:assert x==0
    return int(x)

@cache
def down(shape):
    g=[0]*sum(shape)
    for i,w in enumerate(shape):
        if i+1<len(shape) and w==shape[i+1]:continue
        mu=shape[:i]+((w-1,) if w>=2 else ())+shape[i+1:]
        for j,c in enumerate(down(mu)):g[j]+=c
    return (1,*g)

def observations(shape):
    n=sum(shape)
    g=down(shape)
    inv=[1,1]
    for i in range(2,n+1):inv.append(inv[-1]+(i-1)*inv[-2])
    series=[]
    for i in range(n+1):
        a=Fraction(g[n-i],g[n])-sum(Fraction(inv[i-j],factorial(i-j))*series[j] for j in range(i))
        series.append(a)
    A=[v*falling(n,i) for i,v in enumerate(series)]
    assert all(v.denominator==1 for v in A)
    return A

def check_top(limit=30):
    count=0
    for m in range(8,limit+1,2):
        a=chars.obs(m-1,2)
        b=chars.obs(m,2)
        for j in range(2,m//2-1,2):
            k=m-2-j
            assert k>j
            assert a[m-1,]==Fraction(1,m-1)
            assert b[m-1,]==-(m//2-1)
            assert a[k,j]==-1
            assert b.get((k,j),0)==(k*k+k-2*j*k-3*j)//2
            assert b.get((k,j),0)+(m-1)*(m//2-1)*a[k,j]==-j*(j+4*k+4)//2
            if k==j+2: assert b[k,k]==Fraction(1,2*k)
            count+=1
    print(f'{count} coefficient tables checked through weight {limit}',flush=True)

def check_all(limit=13):
    count=0
    for n in range(0,limit+1):
        for shape in chars.parts(n):
            A=observations(shape)
            X=[1]+[cycle(shape,a) for a in range(1,limit+1)]
            for m in range(0,limit+1):
                expected=A[m] if m<=n else 0
                actual=sum(v*prod(X[j] for j in p) for p,v in chars.obs(m).items())
                assert expected==actual,(shape,m,expected,actual)
            check_hooks(shape,6)
            count+=1
    print(f'{count} diagrams through area {limit}, including all observation identities through weight {limit} and the hook series through order 12',flush=True)

def check_hooks(shape,maxb):
    hooks=[v-j+sum(r>=j for r in shape[i:])+1 for i,v in enumerate(shape,1) for j in range(1,v+1)]
    content=[j-i for i,v in enumerate(shape,1) for j in range(1,v+1)]
    p=[sum(Fraction(2*(v-i)+1,2)**a-Fraction(-2*i+1,2)**a for i,v in enumerate(shape,1)) for a in range(2*maxb+1)]
    for a in range(0,2*maxb+1,2):
        assert 2*sum(u**a for u in hooks)==2*sum(v**a for v in content)-sum((-1)**i*comb(a,i)*p[i]*p[a-i] for i in range(a+1))

if __name__=="__main__":
    check_top()
    check_all()
