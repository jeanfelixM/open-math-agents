"""Read the modular coefficients produced by small.cpp, check orders 7..11."""
from math import comb, gcd, isqrt
from itertools import product
from sys import stdin
from functools import lru_cache

@lru_cache(None)
def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))

def cases():
    for n in range(7,12):
        k=(n-1)//2
        for s in product('012', repeat=k):
            total=sum(map(int,s))
            if n%2==1 and total%2:continue
            m=(total+1)//2
            if m<=2:continue
            orbit=set()
            for h in range(1,n):
                if gcd(h,n)!=1:continue
                orbit.add(''.join(s[min(i*h%n,-i*h%n)-1] for i in range(1,k+1)))
            if min(orbit)!=''.join(s):continue
            C=comb(2*m,m)//(m+1)
            B=sum((m-2*i)*(comb(m,i)-(comb(m,i-1) if i else 0))**2 for i in range(m//2+1))
            branches=2**s.count('1')
            yield (n,min(orbit)),(len(orbit),B*branches*len(orbit),(8*B+m*C)*branches*len(orbit))

def sign(f,u,v):
    # Evaluate f(-u / 2**v) exactly with positive scale factor.
    acc=0
    for j,c in enumerate(reversed(f)):
        acc=(c<<(v*j))-acc*u
    return (acc>0)-(acc<0)

def test(F):
    assert min(F)>0
    d=len(F)-1
    assert d>=1
    E,O=F[::2],F[1::2]
    for h in range(max(1,d.bit_length()-4),13):
        pts=[(0,0)]
        a,b=1,1
        for j in range(-32,33):
            for m in range(2**h,2**(h+1)):
                if len(pts)>=d:break
                u,v=m<<max(j-h,0),max(0,h-j)
                k=len(pts)
                if k%2:
                    if sign(E,u,v)!=-a or sign(O,u,v)!=b:continue
                    a=-a
                else:
                    if sign(O,u,v)!=-b or sign(E,u,v)!=a:continue
                    b=-b
                pts.append((u,v))
            if len(pts)>=d:break
        if len(pts)==d:
            for j,(u,v) in enumerate(pts):
                if j:assert u<<pts[j-1][1] > pts[j-1][0]<<v
                assert sign(E,u,v)==(-1)**((j+1)//2)
                assert sign(O,u,v)==(-1)**(j//2)
            return h
    raise AssertionError('No complete sign sequence')

def main(lines):
    expected=dict(cases())
    data={}
    for line in lines:
        n,s,p,*values=line.split()
        n,p=int(n),int(p)
        key=n,s
        labels,d,bits=expected[key]
        assert len(values)==d+1 and 2**29<p<2**30 and p%n==1 and prime(p)
        V=list(map(int,values))
        assert min(V)>=0 and max(V)<p
        N,A=data.get(key,(1,[0]*(d+1)))
        k=pow(N,-1,p)
        data[key]=N*p,[a+N*((r-a)*k%p) for a,r in zip(A,V)]
    assert set(data)==set(expected)
    totals={n:[0]*5 for n in range(7,12)}
    for key,(labels,d,bits) in expected.items():
        n,s=key
        N,F=data[key]
        assert N>2**(bits+1)
        F=[f-N if 2*f>N else f for f in F]
        assert max(map(abs,F))<=2**bits
        while F[-1]==0:F.pop()
        g=gcd(*F)
        F=[f//g for f in F]
        h=test(F)
        x=totals[n]
        x[0]+=labels
        x[1]+=1
        x[2]+=len(F)-1
        x[3]=max(x[3],len(F)-1)
        x[4]=max(x[4],h)
    print('order, patterns, orbits, degree sum, largest degree, maximum grid precision')
    for n,x in totals.items():print(n,*x)

if __name__=='__main__':
    assert __debug__
    main(stdin)
