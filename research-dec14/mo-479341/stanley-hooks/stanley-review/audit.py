"""Independent validation of the 12--14 stored modular coefficient files and sign witnesses.

Run from anywhere with python3 -B audit.py. No code is imported from the original proofs.
The modular streams themselves must be justified by the paper's generators and degree bounds.
"""
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path
import json

root=Path(__file__).resolve().parent.parent

def prescribed(n):
    k=(n-1)//2
    for digits in product('012',repeat=k):
        d=''.join(digits)
        t=sum(map(int,d))
        if not t or n%2 and t%2:continue
        if n==12 and d[0]>d[4]:continue
        m=(t+1)//2
        C=comb(2*m,m)//(m+1)
        b=2**max(d.count('1')-(C%2==0),0)
        if n==12:
            b*=1+(d[0]!=d[4])
            assert b*C*t%2==0
            deg=b*C*t//2
            bits=m*C*b+6*deg
        else:
            B=sum((m-2*i)*(comb(m,i)-(comb(m,i-1) if i else 0))**2 for i in range(m//2+1))
            deg=b*B
            bits=m*C*b+8*deg+1
        yield d,(deg,bits)

@lru_cache(None)
def prime(p):
    return 2**29<p<2**30 and all(p%k for k in range(2,isqrt(p)+1))

def inverse(M,p):
    k=len(M)
    A=[row+[int(i==j) for j in range(k)] for i,row in enumerate(M)]
    for j in range(k):
        a=next(i for i in range(j,k) if A[i][j])
        A[a],A[j]=A[j],A[a]
        t=pow(A[j][j],-1,p)
        A[j]=[t*x%p for x in A[j]]
        for i in range(k):
            if i!=j:
                A[i]=[(x-A[i][j]*y)%p for x,y in zip(A[i],A[j])]
    return [row[k:] for row in A]

def blocks(n,file):
    p=None
    for line in file.open():
        k,*rest=line.split()
        if n==12:
            m,b,p,*data=map(int,rest)
            assert p%12==11
            yield p,[1],{k:data}
        elif k=='P':
            if p is not None:yield p,X,group
            p,*X=map(int,rest)
            group={}
        else:
            assert k not in group
            group[k]=list(map(int,rest))
    if n!=12:yield p,X,group

@lru_cache(None)
def action(n,key):
    if n==12:return (key,)
    q=13 if n==13 else 7
    out=[]
    for j in range(1,(q+1)//2):
        multiplier=j if n==13 or j%2 else j+7
        word=['?']*len(key)
        for i,v in enumerate(key,1):
            t=i*multiplier%n
            word[min(t,n-t)-1]=v
        assert '?' not in word
        out.append(''.join(word))
    return tuple(out)

def recover(n,path):
    needed=dict(prescribed(n))
    table={}
    for p,X,group in blocks(n,path):
        assert prime(p)
        if n!=12:
            q=13 if n==13 else 7
            assert p%(4*q)==4*q-1 and len(X)==(q-1)//2
            # The recurrence also checks the input's order of field coordinates.
            powers=[2,X[0]]
            for j in range(2,q+1):powers.append((powers[-1]*X[0]-powers[-2])%p)
            assert powers[q]==2 and powers[1:(q+1)//2]==X and X[0]!=2
            assert (1+sum(X))%p==0
            T=inverse([[powers[i*j%q] for j in range(1,len(X)+1)] for i in range(1,len(X)+1)],p)
        else:T=[[1]]
        for key,row in group.items():
            assert key in needed
            d,bits=needed[key]
            assert len(row)==d+1 and min(row)>=0 and max(row)<p
            choices=action(n,key)
            if min(choices)!=key:continue
            polys=[group[w] for w in choices]
            assert all(len(w)==d+1 for w in polys)
            N,rows=table.get(key,(1,[[0]*(d+1) for _ in X]))
            # Reverse CRT update, combining new residues with the previous integer.
            u=pow(p,-1,N)
            for coefs,old in zip(T,rows):
                for i,t in enumerate(zip(*polys)):
                    v=sum(a*b for a,b in zip(coefs,t))%p
                    old[i]=v+p*((old[i]-v)*u%N)
            table[key]=N*p,rows
    recovered={}
    for key,(N,rows) in table.items():
        d,bits=needed[key]
        assert N>2**(bits+1)
        A=[[c if 2*c<N else c-N for c in r] for r in rows]
        assert max(abs(c) for r in A for c in r)<=2**bits
        g=gcd(*(c for r in A for c in r))
        while all(not r[-1] for r in A):
            for r in A:r.pop()
        A=[[c//g for c in r] for r in A]
        for j,w in enumerate(action(n,key),1):
            if n==12:target=A
            else:
                q=13 if n==13 else 7
                target=[None]*len(A)
                for i,r in enumerate(A,1):
                    t=i*j%q
                    target[min(t,q-t)-1]=r
            if w in recovered:assert recovered[w]==target
            recovered[w]=target
    assert set(recovered)==set(needed)
    return recovered

def exact_horner(coeffs,u,v):
    # Positive scaling of the value at u/2**v.
    a=0
    for j,c in enumerate(reversed(coeffs)):a=a*u+(c<<(v*j))
    return a

def brackets(n,prec=600):
    if n==12:return [(1,1)]
    f=[-1,-2,1,1] if n==14 else [-1,3,6,-4,-5,1,1]
    result=[]
    for x in range(32,-32,-1):
        a,b=x-1,x
        s=exact_horner(f,a,4)
        if s*exact_horner(f,b,4)>=0:continue
        for j in range(5,prec+1):
            a*=2;b*=2
            if exact_horner(f,a+1,j)*s>0:a+=1
            else:b-=1
        assert b-a==1 and exact_horner(f,a,prec)*exact_horner(f,b,prec)<0
        result.append((a,b))
    assert len(result)==len(f)-1
    return result

def signed(A,I,sign):
    assert len(A)==len(I)
    return sum(min(sign*c*a,sign*c*b) for c,(a,b) in zip(A,I))>0

def check(n,file):
    data=recover(n,file.with_suffix('.mod'))
    proofs=json.loads(file.with_suffix('.json').read_text())
    assert set(data)==set(proofs)
    I=brackets(n)
    count=0
    for key,rows in data.items():
        points=proofs[key] if n==12 else proofs[key][1]
        assert len(points)==len(rows[0])-2
        assert all(signed(col,I,1) for col in zip(*rows))
        prev,denom=0,0
        for j,(u,v) in enumerate(points,1):
            u,v=u<<max(0,-v),max(0,v)
            assert u<<denom > prev<<v
            prev,denom=u,v
            for parity in [0,1]:
                # Evaluate the integer coordinates first, then bound the linear form once.
                values=[exact_horner(row[parity::2],-u,v) for row in rows]
                assert signed(values,I,(-1)**((j+1-parity)//2))
            count+=1
    print(n,len(data),'polynomials',count,'strict sign pairs',sum(len(R[0])-1 for R in data.values()),'total degree',flush=True)

if __name__=='__main__':
    assert __debug__
    for n,name in enumerate(['hurwitz','thirteen','fourteen'],12):
        check(n,root/('stanley-analytic-'+name))
