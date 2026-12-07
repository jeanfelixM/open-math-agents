"""Rebuild all order-eight witnesses from the 8! odd-to-even bijections.

Requires NumPy and python-flint. Nothing is imported from the certificate generator.
"""
import json
from ast import literal_eval
from itertools import permutations
from math import gcd, prod
from pathlib import Path

import numpy as np
from flint import nmod_mat, nmod_poly

BASE = Path(__file__).parent
N = 8


def noncrossing(pi):
    endpoints = sorted((min(2*i,2*j+1),max(2*i,2*j+1)) for i,j in enumerate(pi))
    return not any(a<c<b<d for i,(a,b) in enumerate(endpoints) for c,d in endpoints[i+1:])


def parts(pi):
    used = set()
    a = []
    for i in range(N):
        if i not in used:
            u, size = i, 0
            while u not in used:
                used.add(u)
                size += 1
                u = pi[u]
            a.append(size)
    return tuple(sorted(a))


def model():
    words = []
    shapes = {}
    shape_id = np.zeros(8**8, dtype=np.uint8)
    keys = 8**np.arange(8,dtype=np.int64)
    for pi in permutations(range(N)):
        shape = parts(pi)
        label = shapes.setdefault(shape,len(shapes))
        shape_id[sum(x * 8**i for i,x in enumerate(pi))] = label
        if noncrossing(pi):
            words.append(pi)
    assert len(words)==1430 and len(shapes)==22
    index = {x:i for i,x in enumerate(words)}
    arr = np.array(words, dtype=np.int64)
    # Overlay type is the cycle type of pi_u^{-1} pi_v.
    shapes_at = np.empty((len(words),len(words)), dtype=np.uint8)
    rot, refl = [], []
    for k,pi in enumerate(words):
        inv = np.argsort(pi)
        shapes_at[k] = shape_id[inv[arr] @ keys]
        rot.append(index[tuple(inv[(i-1)%N] for i in range(N))])
        refl.append(index[tuple((-pi[-i%N]-1)%N for i in range(N))])
    assert np.array_equal(shapes_at,shapes_at.T)
    for perm in (rot,refl):
        assert np.array_equal(shapes_at[np.ix_(perm,perm)],shapes_at)
    return list(shapes),shapes_at,rot,refl


def support_basis(rot,refl,d,sign,root,p):
    seen = set()
    picks,columns = [], []
    for u in range(len(rot)):
        if u in seen:
            continue
        row = {}
        consistent = True
        v, val = u, 1
        for _ in range(16):
            terms = [(v,val)]
            if sign:
                terms.append((refl[v], sign*val%p))
            for w,h in terms:
                if w in row and row[w]!=h:
                    consistent = False
                row[w] = h
            v, val = rot[v], val*root%p
        assert v==u and not seen.intersection(row)
        seen.update(row)
        if consistent:
            assert row[u]==1
            picks.append(u)
            columns.append((list(row),np.array(list(row.values()),dtype=np.int64)))
    return picks,columns


def coefficients(shapes,shapes_at,basis,pvalues,p):
    rows,cols = basis
    d = len(rows)
    out = np.zeros((9,d,d),dtype=np.int64)
    # For each source coordinate we accumulate the type contribution on
    # every support, without reusing the phase template of the main calculation.
    counts = np.array([s.count(1) for s in shapes])
    monomials = np.array([prod(pvalues[l-2] for l in s if l>1) for s in shapes])
    row_types = shapes_at[rows]
    for j,(col,weights) in enumerate(cols):
        local = row_types[:,col]
        c = counts[local]
        val = monomials[local] * weights
        for degree in range(9):
            out[degree,:,j] = np.where(c==degree,val,0).sum(axis=1)%p
    assert np.array_equal(out[-1],np.eye(d,dtype=np.int64))
    return out


def evaluate(b,t,p):
    v=np.zeros_like(b[0])
    for coefficient in reversed(b):
        v=(t*v+coefficient)%p
    return int(nmod_mat(v.tolist(),p).det())


def interpolate(b,p):
    # Lagrange interpolation at -1,-2,...,-(D+1), via exact division.
    degree = 8*len(b[0])
    assert p>degree
    pts = [(-i-1)%p for i in range(degree+1)]
    x = nmod_poly([0,1],p)
    each = [x-t for t in pts]
    G = prod(each,start=nmod_poly([1],p))
    deriv = G.derivative()
    f = nmod_poly([],p)
    for t,linear in zip(pts,each):
        c = evaluate(b,t,p)*pow(int(deriv(t)),-1,p)%p
        f += c*(G//linear)
    assert f.degree()==degree and int(f[degree])==1
    return f


def distinct_degrees(f,p):
    # The gcd of the remaining product with X^(p^j)-X detects all
    # degree-j irreducibles after smaller degrees have been removed.
    assert f.gcd(f.derivative()).degree()==0
    x=nmod_poly([0,1],p)
    h=x
    out=[]
    j=1
    while 2*j<=f.degree():
        h=h.pow_mod(p,f)
        g=f.gcd(h-x)
        assert g.degree()%j==0
        out.extend([j]*(g.degree()//j))
        if g.degree():
            f=f//g
            if f.degree():
                h=h%f
        j+=1
    if f.degree():
        out.append(f.degree())
    return out


def main():
    data=json.loads((BASE/'factor-certificates.json').read_text())
    pvals=data['specialization']
    shapes,raw,rot,refl=model()
    probes=[(769,11),(881,19),(929,23)]
    expected = [1]*len(probes)
    sector_marks = []
    for name,rec in data['sectors'].items():
        d,s=literal_eval(name)
        def block(p,r):
            if d==2:r=p-1
            basis=support_basis(rot,refl,d,s,r,p)
            assert len(basis[0])==rec['dimension']
            return coefficients(shapes,raw,basis,pvals,p)
        survivors = set(range(1,rec['degree']//2+1))
        for pp,(z,witness) in rec['prime_signatures'].items():
            p=int(pp)
            if d>2:assert pow(z,d,p)==1 and pow(z,d//2,p)!=1
            f=interpolate(block(p,z),p)
            degrees=distinct_degrees(f,p)
            assert degrees==witness,(name,p,degrees,witness)
            sums={0}
            for h in degrees:sums|={v+h for v in sums}
            survivors &= sums
        assert not survivors
        p,z,powers,constants=rec['constant_witness']
        vals=[evaluate(block(p,pow(z,a,p)),0,p) for a in powers]
        assert vals==constants and len(set(vals))==len(vals)
        # Re-evaluate the independent blocks at fixed whole-matrix probes.
        key=[]
        for j,(p,t) in enumerate(probes):
            root=next(v for v in range(2,p) if pow(v,16,p)==1 and pow(v,8,p)!=1)
            kroot=pow(root,16//d,p)
            zetas=[kroot] if d<=2 else [pow(kroot,a,p) for a in range(1,d) if gcd(a,d)==1]
            values=[evaluate(block(p,r),t,p) for r in zetas]
            expected[j]=expected[j]*prod(values)%p
            key.append(prod(values)%p)
        sector_marks.append((rec['degree'],tuple(key)))
        print(name,'all',len(rec['prime_signatures']),'prime signatures and distinct conjugates verified', flush=True)
    assert len(set(sector_marks))==len(sector_marks)
    for j,(p,t) in enumerate(probes):
        vals=np.array([prod(t if l==1 else pvals[l-2] for l in s)%p for s in shapes])
        full=int(nmod_mat(vals[raw].tolist(),p).det())
        assert full==expected[j] and full!=0
        print(p,t,full,'independent full 1430x1430 determinant and product agree',flush=True)


if __name__=='__main__':
    main()
