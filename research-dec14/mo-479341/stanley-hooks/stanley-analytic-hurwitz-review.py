"""Cross-check the order-12 certificate by the original add/remove operators."""
from functools import lru_cache, reduce
from itertools import combinations, product
from pathlib import Path
from math import gcd
import json
base=Path(__file__).with_name('stanley-analytic-hurwitz')

def rows():
    out={}
    for line in base.with_suffix('.mod').read_text().splitlines():
        a,m,b,p,*rest=line.split()
        p=int(p)
        arr=list(map(int,rest))
        N,rec=out.get(a,(1,[0]*len(arr)))
        c=pow(p,-1,N)
        out[a]=(N*p,[v+p*((u-v)*c%N) for u,v in zip(rec,arr)])
    for key,(prod,co) in out.items():
        co=[v-prod if 2*v>prod else v for v in co]
        while not co[-1]: co.pop()
        out[key]=co
    return out

def verify_quadrants(polys):
    pts=json.loads(base.with_suffix('.json').read_text())
    assert len(pts)==len(polys)==161 and set(pts)==set(polys)
    for key,poly in polys.items():
        assert len(pts[key])==len(poly)-2
        assert min(poly)>0
        u0,d0=0,1
        for j,(u,b) in enumerate(pts[key],1):
            u,d=u<<max(-b,0),1<<max(b,0)
            assert u*d0>u0*d
            # Homogeneous integer Horner evaluation by pairs of coefficients.
            for parity in [0,1]:
                a=poly[parity::2]
                val=0
                t=1
                for h in a[::-1]:
                    val=h*t-u*val
                    t*=d
                assert val*(-1)**((j+1-parity)//2)>0
            u0,d0=u,d

def det(M,p):
    val=1
    for i in range(len(M)):
        j=next((r for r in range(i,len(M)) if M[r][i]),None)
        if j==None:return 0
        if i!=j:
            M[i],M[j]=M[j],M[i]
            val=-val
        val=val*M[i][i]%p
        inv=pow(M[i][i],-1,p)
        v=M[i][i+1:]
        for j in range(i+1,len(M)):
            a=M[j][i]*inv%p
            if a:
                M[j][i+1:]=[(x-a*y)%p for x,y in zip(M[j][i+1:],v)]
    return val%p

@lru_cache(None)
def operator(labels,p):
    n=len(labels)
    L=[frozenset(s) for s in combinations(range(n),n//2-1)]
    idx={s:i for i,s in enumerate(L)}
    M=[[0]*len(L) for _ in L]
    for j,S in enumerate(L):
        for a in range(n):
            if a in S:continue
            R=S|{a}
            for b in R:
                i=idx[R-{b}]
                M[i][j]=(M[i][j]+labels[b])%p
    return det(M,p)

def elementary_check(polys,p):
    # A different prime from those used for interpolation.
    assert all(p%d!=0 for d in range(2,int(p**.5)+1))
    square={i*i%p:i for i in range(p)}
    C=(21+12*square[3],9,3,1,21-12*square[3])
    for u in range(2,p):
        w=[(2+c*u)%p for c in C]
        disc=[(a*a-4)%p for a in w]
        if all(d and d in square for d in disc):break
    else: raise AssertionError('No split sample')
    Y=[((a+square[d])*pow(2,-1,p))%p for a,d in zip(w,disc)]
    roots=[(v,pow(v,-1,p)) for v in Y]
    assert all((v+r-2-c*u)%p==0 for (v,r),c in zip(roots,C))
    for key,coeffs in polys.items():
        answer=0
        for c in reversed(coeffs):answer=(answer*u+c)%p
        target=pow(answer,2,p)
        pattern=tuple(map(int,key))
        swap=(pattern[4],*pattern[1:4],pattern[0])
        value=1
        for mask in {pattern,swap}:
            m=(sum(mask)+1)//2
            Cnum=(1,1,2,5,14,42)[m]
            options=[[(a,b)] if digit==2 else [(a,),(b,)] if digit else [()] for digit,(a,b) in zip(mask,roots)]
            block=1
            for pick in product(*options):
                labels=sum(pick,()) + (1,)*(sum(mask)%2)
                den=operator((1,)*len(labels),p)
                test=operator(tuple(sorted(labels)),p)*pow(den,-1,p)%p
                block=block*test%p
            if mask.count(1)==0 or Cnum%2: block=block*block%p
            value=value*block%p
        assert target==value*pow(coeffs[0],2,p)%p,(key,p,u)
    print(f'All {len(polys)} add/remove orbit ratios verified modulo {p}, u={u}.',flush=True)

if __name__=='__main__':
    A=rows()
    verify_quadrants(A)
    print('All strict quadrant tests passed.',flush=True)
    for p in (10009,12011): elementary_check(A,p)
