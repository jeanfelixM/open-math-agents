"""Finite-field certificates for the two nonreal-rotation sectors at order 7."""
import json
from math import prod
from pathlib import Path

import numpy as np
import sympy as sp

from certify_seven import action, loop_type, PVALS, allowed_degrees, degree_signature

def orbit_lists(rotation):
    seen=set()
    cycles=[]
    for first in range(len(rotation)):
        if first in seen:continue
        row=[]
        u=first
        while u not in seen:
            row.append(u)
            seen.add(u)
            u=rotation[u]
        assert u==first
        cycles.append(row)
    return cycles

def template(words,orbits,d):
    cycles=[c for c in orbits if len(c)%d==0]
    dim=len(cycles)
    m=np.zeros((d,8,dim,dim),dtype=np.int64)
    for i,c in enumerate(cycles):
        for j,h in enumerate(cycles):
            for k,v in enumerate(h):
                a=loop_type(words[c[0]],words[v])
                m[k%d,a.count(1),i,j]+=prod(PVALS[l-2] for l in a if l>1)
    return m

def determinant_batch(mat,p):
    """Gaussian elimination modulo p for all evaluations, with independent pivoting."""
    mat=mat.copy()%p
    count,dim,_=mat.shape
    det=np.ones(count,dtype=np.int64)
    which=np.arange(count)
    for i in range(dim):
        nz=mat[:,i:,i]!=0
        pivot=nz.argmax(axis=1)+i
        zero=~nz.any(axis=1)
        det[zero]=0
        # These matrices are already singular and need no further determinant data.
        mat[zero,i,i]=1
        rows=mat[which,pivot,:].copy()
        mat[which,pivot,:]=mat[:,i,:]
        mat[:,i,:]=rows
        det=np.where(pivot==i,det,-det)
        diag=mat[:,i,i]
        det=det*diag%p
        inv=np.array([pow(int(v),-1,p) for v in diag],dtype=np.int64)
        multipliers=mat[:,i+1:,i]*inv[:,None]%p
        mat[:,i+1:,i+1:]=(mat[:,i+1:,i+1:]-multipliers[:,:,None]*mat[:,None,i,i+1:])%p
    return det

def coefficients(m,d,p,zeta):
    _,_,dim,_=m.shape
    D=7*dim
    assert D<p and pow(zeta,d,p)==1 and sp.n_order(zeta,p)==d
    # Bound every unreduced int64 operation, including the two einsum contractions.
    limit=np.iinfo(np.int64).max
    assert d*(p-1)*int(np.abs(m).max()) < limit
    assert max(8*(p-1)**2,(D+1)*p*p) < limit
    # The entries of the rotation-eigenvector on its orbit are zeta^k.
    block=np.einsum('r,rkij->kij',np.array([pow(zeta,k,p) for k in range(d)],dtype=np.int64),m)%p
    assert np.array_equal(block[-1],np.eye(dim,dtype=np.int64))
    pts=np.arange(D+1,dtype=np.int64)
    weights=np.stack([np.array([pow(int(t),k,p) for t in pts],dtype=np.int64) for k in range(8)],axis=1)
    matrices=np.einsum('tk,kij->tij',weights,block)%p
    vals=determinant_batch(matrices,p)
    # Newton forward interpolation over F_p. Accumulate in monomial coordinates.
    poly=np.zeros(D+1,dtype=np.int64)
    base=np.array([1],dtype=np.int64)
    for k in range(D+1):
        poly[:len(base)]=(poly[:len(base)]+int(vals[0])*base)%p
        vals=(vals[1:]-vals[:-1])%p
        if k<D:
            adj=np.r_[0,base]-k*np.r_[base,0]
            base=(adj%p)*pow(k+1,-1,p)%p
    assert poly[-1]==1
    return list(map(int,poly))

def main():
    words,r,_=action()
    cycles=orbit_lists(r)
    result={}
    for d in (7,14):
        m=template(words,cycles,d)
        dim=m.shape[-1]
        possible=set(range(1,7*dim//2+1))
        cert={}
        distinct=None
        for p in sp.primerange(max(257,7*dim+1),4000):
            if (p-1)%14:continue
            zeta=pow(int(sp.primitive_root(p)),(p-1)//d,p)
            f=coefficients(m,d,p,zeta)
            if distinct is None:
                orbit=[coefficients(m,d,p,pow(zeta,k,p)) for k in range(1,d//2+1) if sp.gcd(k,d)==1]
                for k in range(7*dim):
                    vals=[g[k] for g in orbit]
                    if len(set(vals))==3:
                        distinct=[p,zeta,k,vals];break
            sig=degree_signature(f,p)
            if sig is None:continue
            remaining=possible & allowed_degrees(sig)
            if remaining!=possible:
                cert[str(p)]=[zeta,sig]
                possible=remaining
                print(d,p,sig,'candidates',len(remaining),flush=True)
            if not possible and distinct is not None:break
        assert not possible and distinct is not None
        result[str(d)]={'dimension':dim,'proper_degree_exclusions':cert,'conjugate_distinction':distinct}
    path=Path(__file__).with_name('cyclotomic-certificates.json')
    path.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
