"""Exact number-field and Hurwitz checks for the 14th-order hook specialization."""
from collections import defaultdict
from functools import reduce,lru_cache
from itertools import product,combinations
from math import gcd,comb
from pathlib import Path
import json
base=Path(__file__).with_suffix('')
N=7
K=3
CAP=[0,1,2,7,22,78,268]

@lru_cache(None)
def links(m):
    if not m:return ((),)
    return tuple(((0,2*j+1),)+tuple((a+1,b+1) for a,b in l)+tuple((a+2*j+2,b+2*j+2) for a,b in r)
            for j in range(m) for l in links(j) for r in links(m-j-1))

def max_weight(m):
    L=links(m)
    R=[]
    for s in combinations(range(2*m),m):
        row={i:1 for i,M in enumerate(L) if all((a in s)!=(b in s) for a,b in M)}
        R.append((s,row))
    ans=[]
    for k in range(m+1):
        piv={}
        h=0
        for w,I in sorted(((2*sum(x<k for x in s)-k,i) for i,(s,_) in enumerate(R)),reverse=True):
            r=R[I][1].copy()
            while r:
                x=min(r)
                if x not in piv:
                    piv[x]=r
                    h+=w
                    break
                a=piv[x]; u=r[x]; v=a[x]
                r={j:r.get(j,0)*v-a.get(j,0)*u for j in r.keys()|a.keys()}
                r={j:c for j,c in r.items() if c}
                if r:
                    g=reduce(gcd,r.values())
                    r={j:c//g for j,c in r.items()}
            if len(piv)==len(L):break
        assert len(piv)==len(L)
        ans.append(h)
    assert max(ans)==CAP[m]
    return ans

def cases():
    for mask in product('012',repeat=6):
        k=sum(map(int,mask)); m=(k+1)//2
        if not k:continue
        C=comb(2*m,m)//(m+1)
        s=mask.count('1')
        b=1<<max(0,s-int(C%2==0))
        d=b*CAP[m]
        bits=m*C*b+8*d+1
        yield ''.join(mask),m,d,bits

def ix(i):
    i%=N
    return min(i,N-i)-1

def permute(key,v):
    if v%2==0:v=N-v
    ans=['']*6
    for i,d in enumerate(key,1):
        m=i*v%14
        ans[min(m,14-m)-1]=d
    return ''.join(ans)

def parts():
    p=None
    for line in base.with_suffix('.mod').open():
        key,*a=line.split()
        if key=='P':
            if p is not None:yield p,X,group
            p,*X=map(int,a)
            group={}
        else:group[key]=list(map(int,a))
    if p is not None:yield p,X,group

def recover():
    masks={key for key,*_ in cases()}
    reps={k for k in masks if k==min(permute(k,i) for i in range(1,K+1))}
    data={}
    for p,X,group in parts():
        assert 2**29<p<2**30 and p%28==27
        assert len(X)==K and len(set(X))==K and (1+sum(X))%p==0
        assert all((X[j-1]*X[0]-(X[j-2] if j>1 else 2)-X[ix(j+1)])%p==0 for j in range(1,K+1))
        T=[[((X[ix(i*j)]-2)*pow(N,-1,p))%p for j in range(1,K+1)] for i in range(1,K+1)]
        for key in group.keys() & reps:
            polys=[group[permute(key,j)] for j in range(1,K+1)]
            d=len(polys[0])
            prod,coeff=data.get(key,(1,[[0]*d for _ in range(K)]))
            inv=pow(prod,-1,p)
            for r,t in enumerate(T):
                row=coeff[r]
                for a,v in enumerate(zip(*polys)):
                    y=sum(x*z for x,z in zip(t,v))%p
                    row[a]+=prod*((y-row[a])*inv%p)
            data[key]=prod*p,coeff
    result={}
    for key,m,d,bits in cases():
        if key not in reps:continue
        prod,c=data[key]
        assert prod>2**(bits+1) and len(c[0])==d+1
        a=[[v if 2*v<=prod else v-prod for v in row] for row in c]
        assert max(abs(v) for row in a for v in row)<=1<<bits
        g=reduce(gcd,(v for row in a for v in row))
        a=[[v//g for v in row] for row in a]
        while all(row[-1]==0 for row in a):
            for row in a:row.pop()
        assert len(set(row[0] for row in a))==1 and a[0][0]<0
        for v in range(1,K+1):
            t=permute(key,v)
            out=[None]*K
            for i,row in enumerate(a,1):out[ix(i*v)]=row
            if t in result:assert result[t]==out
            result[t]=out
    assert set(result)==masks
    return result

def polysign(x,b):
    # sign of 1+sum_{i=1}^3 (zeta^i+zeta^-i) at X=x/2^b
    u,v=2,x
    t=x+(1<<b)
    for j in range(2,K+1):
        u,v=v,x*v-(u<<(2*b))
        t=(t<<b)+v
    return (t>0)-(t<0)

@lru_cache(None)
def isolate(h):
    ends=[]
    for j in range(-32,32):
        a,b=j,j+1
        s=polysign(a,4)
        if s==polysign(b,4):continue
        for r in range(5,h+1):
            a*=2;b*=2
            mid=(a+b)//2
            if s==polysign(mid,r):a=mid
            else:b=mid
        assert b==a+1 and polysign(a,h)*polysign(b,h)==-1
        ends.append(a)
    assert len(ends)==K
    return tuple(ends[::-1])

def bounds(c,h):
    X=isolate(h)
    result=[]
    for row in zip(*c):
        low=sum(a*x+min(0,a) for a,x in zip(row,X))
        high=low+sum(abs(a) for a in row)
        result.append((low,high))
    return result

def sign_at(c,u,b,parity,target):
    # sign of one polynomial component after outward rounding of all coefficients
    if b<0:u<<=-b;b=0
    x=0
    shift=0
    for i in reversed(range(parity,len(c),2)):
        t=target*(-1 if i%4>=2 else 1)
        y=c[i][0] if t>0 else -c[i][1]
        x=x*u+(y<<shift)
        shift+=b
    return x>0

def checkpair(c,u,b,k):
    return sign_at(c,u,b,0,(-1)**((k+1)//2)) and sign_at(c,u,b,1,(-1)**(k//2))

def search(c,h):
    d=len(c)-1
    out=[]
    k=1
    for j in range(-36,37):
        for v in range(1<<h,2<<h):
            if k>=d:return out
            b=h-j
            i=(k-1)%2
            if not sign_at(c,v,b,i,(-1)**((k+1)//2)):continue
            if checkpair(c,v,b,k):
                out.append((v,b))
                k+=1
    return out

def verify(c,points):
    d=len(c)-1
    assert len(points)==d-1
    assert c[0][0]>0 and c[1][0]>0 and c[-1][0]>0
    u0,b0=0,0
    for k,(u,b) in enumerate(points,1):
        assert u>0 and (u<<max(b0-b,0))>(u0<<max(b-b0,0))
        assert checkpair(c,u,b,k)
        u0,b0=u,b

def main():
    for m in range(1,7):print('m',m,'weights',max_weight(m),flush=True)
    data=recover()
    summary=defaultdict(list)
    for name,m,d,bits in cases():
        summary[m].append(len(data[name][0])-1)
    for m,ds in summary.items():print(m,len(ds),sum(ds),max(ds),flush=True)
    failures=[]
    witnesses={}
    for name,m,d,bits in sorted(cases(),key=lambda x:x[2]):
        raw=data[name]
        for prec in (512,1536):
            c=bounds(raw,prec)
            if any(l<=0 for l,h in c):continue
            for h in range(1,10):
                pts=search(c,h)
                if len(pts)==len(c)-2:
                    verify(c,pts)
                    witnesses[name]=[prec,pts]
                    break
            if name in witnesses:break
        else:
            failures.append(name)
            print('not certified',name,len(c)-1,flush=True)
    print('certified',len(witnesses),'unresolved',failures,flush=True)
    assert not failures
    base.with_suffix('.json').write_text(json.dumps(witnesses,sort_keys=True,separators=(',',':')))
if __name__=='__main__':main()
