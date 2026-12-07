"""Verify Schur-positive irreducible factors for order seven by exact specialization."""
import json
from itertools import product
from math import prod
from pathlib import Path
import sys

import sympy as sp
from sympy.polys.matrices import DomainMatrix

SERIES = Path(__file__).resolve().parent
sys.path.insert(0,str(SERIES.parent/'stanley-six'))
from build_blocks import matchings, image, loop_type
from specialize import interpolate
from verify_irreducible import allowed_degrees, degree_signature

N = 14
PVALS = (2,3,5,7,11,13)

def action():
    words = matchings(N//2)
    index = {v:i for i,v in enumerate(words)}
    assert len(words)==len(index)==429
    rotation=[index[image(v,1,1)] for v in words]
    reflection=[index[image(v,0,-1)] for v in words]
    return words,rotation,reflection

def basis(rotation,reflection,r,s):
    """Signed orbit sums, normalized to +1 at the orbit representative."""
    seen=set()
    accepted=[]
    for a in range(len(rotation)):
        if a in seen:continue
        row={}
        consistent=True
        v=a
        for k in range(N):
            for w,h in ((v,r**k),(reflection[v],s*r**k)):
                if w in row and row[w]!=h:consistent=False
                row[w]=h
            v=rotation[v]
        assert v==a and not seen.intersection(row)
        seen.update(row)
        if consistent:
            assert row[a]==1
            accepted.append((a,row))
    assert len(seen)==429
    return accepted

def get_polynomial(words,b,values):
    # Entry of A on orbit-sum coordinates is (A times column)[representative].
    coefs=[[[0]*len(b) for _ in b] for _ in range(8)]
    for i,(u,_) in enumerate(b):
        for j,(_,orbit) in enumerate(b):
            for v,sgn in orbit.items():
                shape=loop_type(words[u],words[v])
                coefs[shape.count(1)][i][j]+=sgn*prod(values[k-2] for k in shape if k>1)
    assert coefs[-1]==sp.eye(len(b)).tolist()
    samples=[]
    for t in range(7*len(b)+1):
        m=[[sum(coefs[k][i][j]*t**k for k in range(8)) for j in range(len(b))] for i in range(len(b))]
        samples.append(int(DomainMatrix.from_list(m,sp.ZZ).det()))
    f=interpolate(samples)
    assert f[-1]==1 and len(f)==7*len(b)+1
    return f

def certify(f):
    possible=set(range(1,len(f)//2+1))
    records={}
    for p in sp.primerange(2,1500):
        degrees=degree_signature(f,p)
        if degrees is None:continue
        remains=possible.intersection(allowed_degrees(degrees))
        if remains!=possible:
            records[str(p)]=degrees
            possible=remains
        if not possible:break
    return records,sorted(possible)

def main():
    words,r,j=action()
    signed={key:basis(r,j,*key) for key in product((1,-1),repeat=2)}
    print('dimensions', {key:len(b) for key,b in signed.items()},flush=True)
    records={}
    for key in ((1,-1),(-1,1),(-1,-1),(1,1)):
        f=get_polynomial(words,signed[key],PVALS)
        print('spectrum',key,'start',flush=True)
        s,rem=certify(f)
        print(key,s,'remaining degrees',rem,flush=True)
        records[str(key)]={'specialized_low_first':f,'prime_signatures':s,'remaining_degrees':rem}
    assert len(set(tuple(r['specialized_low_first']) for r in records.values()))==4
    assert all(not r['remaining_degrees'] for r in records.values())
    path=SERIES/'seven-certificates.json'
    path.write_text(json.dumps({'p2_through_p7':PVALS,'blocks':records},indent=2)+'\n')

if __name__=='__main__':main()
