"""Reconstruct local integer polynomials and prove their Hurwitz property."""
from pathlib import Path
from math import gcd, comb
from collections import defaultdict
from itertools import product
from functools import reduce
from sys import argv
import json
base=Path(__file__).with_suffix('')
def cases():
    for mask in product('012',repeat=5):
        if mask[0]>mask[4] or mask==tuple('00000'): continue
        k=sum(map(int,mask)); m=(k+1)//2
        C=comb(2*m,m)//(m+1)
        s=mask.count('1')
        b=1<<max(0,s-int(C%2==0))
        c=1+int(mask[0]!=mask[4])
        d=c*b*C*k//2
        bits=m*C*b*c+6*d
        yield ''.join(mask),m,d,bits

def recover(path):
    results={}
    for line in path.open():
        x=line.split()
        name=x[0];m,bits,p=map(int,x[1:4])
        a=list(map(int,x[4:]))
        prod,coeff=results.get(name,(1,[0]*len(a)))
        assert len(a)==len(coeff) and p>2**29 and p%12==11
        inv=pow(prod,-1,p)
        results[name]=(prod*p,[u+prod*((v-u)*inv%p) for u,v in zip(coeff,a)])
    values={}
    for name,m,d,bits in cases():
        prod,c=results[name]
        assert len(c)==d+1 and prod>2**(bits+1)
        c=[u if u<=prod//2 else u-prod for u in c]
        assert max(map(abs,c)) <= (1<<bits)
        while c[-1]==0:c.pop()
        assert c[0]>0
        g=reduce(gcd,c)
        values[name]=[x//g for x in c]
    return values

def split(c):
    return [[x*(-1)**i for i,x in enumerate(c[j::2])] for j in (0,1)]

def sign_at(a,u,b):
    # Evaluate at the rational number u / 2**b.
    if b<0: u<<=-b;b=0
    x=a[-1];delta=b
    for v in reversed(a[:-1]):
        x=u*x+(v<<delta)
        delta+=b
    return (x>0)-(x<0)

def signs(c,h):
    d=len(c)-1
    a=split(c)
    assert c[0]>0 and c[1]>0 and c[-1]>0
    out=[]
    k=1
    for j in range(-32,33):
        for v in range(1<<h,2<<h):
            if k>=d:return out
            b=h-j
            i=(k-1)%2
            target=(-1)**((k+1)//2)
            if sign_at(a[i],v,b)==target and sign_at(a[1-i],v,b)==(-1)**(k//2):
                out.append((v,b))
                k+=1
    return out

def verify(c,points):
    a=split(c)
    d=len(c)-1
    assert len(points)==d-1
    assert c[0]>0 and c[1]>0 and c[-1]>0
    u0,b0=0,0
    for k,(u,b) in enumerate(points,1):
        assert u>0 and (u<<max(b0-b,0))>(u0<<max(b-b0,0))
        i=(k-1)%2
        target=(-1)**((k+1)//2)
        assert sign_at(a[i],u,b)==target
        assert sign_at(a[1-i],u,b)==(-1)**(k//2)
        u0,b0=u,b

def main():
    values=recover(base.with_suffix('.mod'))
    summary=defaultdict(list)
    for name,m,d,bits in cases():
        c=values[name]
        summary[m].append(len(c)-1)
        if min(c)<0:print('negative',name,len(c)-1,flush=True)
    for m,ds in summary.items():print(m,len(ds),sum(ds),max(ds),flush=True)
    failures=[]
    witnesses={}
    for name,m,d,bits in sorted(cases(),key=lambda x:x[2]):
        c=values[name]
        for h in range(1,11):
            pts=signs(c,h)
            if len(pts)==len(c)-2:
                verify(c,pts)
                witnesses[name]=pts
                break
        else:
            failures.append(name)
            print('not certified',name,len(c)-1,len(pts),flush=True)
    print('certified',len(witnesses),'unresolved',failures,flush=True)
    base.with_suffix('.json').write_text(json.dumps(witnesses,sort_keys=True,separators=(',',':')))
if __name__=='__main__':main()
