"""Alternative add/remove-operator evaluations of the order thirteen orbit polynomials."""
from functools import lru_cache
from itertools import combinations,product
from math import comb
from pathlib import Path
import runpy
import json
root=Path(__file__).parent
ops=runpy.run_path(str(root/'stanley-analytic-hurwitz-review.py'))
mod=runpy.run_path(str(root/'stanley-analytic-thirteen.py'))
operator=ops['operator']
def check_polys(data,p):
    assert all(p%d!=0 for d in range(2,int(p**.5)+1)) and p%13==1
    zeta=next(x for x in range(2,p) if pow(x,13,p)==1)
    X=[(pow(zeta,i,p)+pow(zeta,13-i,p))%p for i in range(1,7)]
    C=[13*(2+x)*pow(2-x,-1,p)%p for x in X]
    square={i*i%p:i for i in range(p)}
    for u in range(2,p):
        w=[(2+c*u)%p for c in C]
        disc=[(a*a-4)%p for a in w]
        if all(d and d in square for d in disc):break
    else: raise AssertionError('No split sample')
    Y=[((a+square[d])*pow(2,-1,p))%p for a,d in zip(w,disc)]
    roots=[(v,pow(v,-1,p)) for v in Y]
    assert all((v+r-2-c*u)%p==0 for (v,r),c in zip(roots,C))
    for key,rows in data.items():
        poly=[sum(v*x for v,x in zip(t,X))%p for t in zip(*rows)]
        answer=0
        for c in reversed(poly):answer=(answer*u+c)%p
        mask=list(map(int,key))
        m=sum(mask)//2
        Cnum=comb(2*m,m)//(m+1)
        options=[[(a,b)] if digit==2 else [(a,),(b,)] if digit else [()] for digit,(a,b) in zip(mask,roots)]
        block=1
        den=operator((1,)*(2*m),p)
        for pick in product(*options):
            labels=sum(pick,())
            test=operator(tuple(sorted(labels)),p)*pow(den,-1,p)%p
            block=block*test%p
        if mask.count(1)==0 or Cnum%2:block=block*block%p
        assert answer**2%p==block*poly[0]**2%p,(key,p,u)
    print(f'{len(data)} add/remove polynomial ratios pass at p={p}, u={u}.',flush=True)

if __name__=='__main__':
    data=mod['recover']()
    pts=json.loads(mod['base'].with_suffix('.json').read_text())
    assert len(pts)==364 and set(pts)==set(data)
    for k,(b,w) in pts.items():
        mod['verify'](mod['bounds'](data[k],b),w)
    print('All strict signs pass.',flush=True)
    p=next(x for x in range(20000,21000) if x%13==1 and all(x%d for d in range(2,int(x**.5)+1)))
    check_polys(data,p)
