"""Absolute irreducibility by finite-field fibers. Run with assertions enabled.

Usage: python -B fiber_certificate.py 10 [output.json]
Dependencies: NumPy, SymPy, python-flint, and the adjacent order-eight sources.
"""
from math import comb, gcd
from pathlib import Path
import json
import sys

import numpy as np
import sympy
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stanley-eight'))
from three_shape import image, loop_type, matchings, orbit_basis


def run(n, p):
    assert sympy.isprime(p) and (p-1) % (2*n) == 0
    root = pow(int(sympy.primitive_root(p)), (p-1)//(2*n), p)
    words = matchings(n)
    count = len(words)
    assert count == comb(2*n, n)//(n+1)
    index = {w:i for i,w in enumerate(words)}
    rot = [index[image(w,1,1)] for w in words]
    refl = [index[image(w,0,-1)] for w in words]
    # Row u compares the two even-to-odd permutations on their n even sites.
    perm = np.array(words, dtype=np.int16)[:,::2]//2
    labels = {}
    def overlay_row(u):
        if u not in labels:
            rel = np.argsort(perm[u])[perm]
            moved = rel != np.arange(n)
            fixed = n-moved.sum(axis=1)
            first = moved.argmax(axis=1)
            v = first.copy()
            length = np.zeros(count, dtype=np.int16)
            for i in range(1,n+1):
                v = rel[np.arange(count),v]
                length[(v==first) & (length==0)] = i
            row = np.where((fixed+length==n) & (fixed<=2), fixed, -1).astype(np.int8)
            shapes = {(n,):0, (1,n-1):1, (1,1,n-2):2}
            for j in (0, count//9, count//2, count-1):
                assert row[j] == shapes.get(loop_type(words[u],words[j]), -1)
            labels[u] = row
        return labels[u]

    def matrices(k, s):
        basis = orbit_basis(rot,refl,pow(root,k,p),s,p,2*n)
        d = len(basis)
        col = np.full(count,-1)
        weight = np.zeros(count,dtype=np.int64)
        for j,(_,v) in enumerate(basis):
            for idx,w in v.items():
                assert col[idx] < 0
                col[idx],weight[idx] = j,w
        mats = np.zeros((3,d,d),dtype=np.int64)
        for i,(u,_) in enumerate(basis):
            row = overlay_row(u)
            mask = (row>=0) & (col>=0)
            np.add.at(mats[:,i,:],(row[mask],col[mask]),weight[mask])
        return mats % p

    tests = []
    seen_orders = set()
    fingerprints = set()
    total = 0
    for k,s in [(k,s) for k in (0,n) for s in (1,-1)] + [(k,None) for k in range(1,n)]:
        a,b,c = matrices(k,s)
        d = len(a)
        if not d:
            continue
        total += d*(2 if s is None else 1)
        order = 2*n//gcd(k,2*n)
        # Single pencil in the three-shape section. The trace and value at x=0
        # distinguish equal-dimensional blocks without comparing their bases.
        u,v = (a+2*c)%p, (b+3*c)%p
        def fiber(t):
            assert (abs(t)+1)*p < 2**63
            return nmod_mat(((t*u+v)%p).tolist(),p).charpoly()
        g0 = fiber(7)
        fp = (d,int(g0[0]),int(g0[d-1]))
        assert fp not in fingerprints, ('coincident fingerprints',k,s,fp)
        fingerprints.add(fp)
        rec = {'k':k,'reflection':s,'dimension':d,'fingerprint':fp}
        if s is not None or order not in seen_orders:
            witnesses = []
            possible = (1 << (d+1))-1
            smooth = None
            for t in range(1,151):
                poly = fiber(t)
                if poly.gcd(poly.derivative()).degree() > 0:
                    continue
                factors = poly.factor()[1]
                degrees = sorted(f.degree() for f,e in factors if e==1)
                assert sum(degrees)==d
                bits = 1
                for h in degrees:
                    bits |= bits << h
                new = possible & bits
                if new != possible or (smooth is None and 1 in degrees):
                    witnesses.append([t,degrees])
                if smooth is None and 1 in degrees:
                    f = next(f for f,e in factors if f.degree()==1)
                    x = int(-f[0]/f[1])%p
                    assert poly(x)==0 and poly.derivative()(x)!=0
                    smooth = [t,x]
                possible = new
                if possible == 1+(1<<d) and smooth is not None:
                    break
            assert possible == 1+(1<<d) and smooth is not None, (k,s,possible,smooth)
            rec.update(witnesses=witnesses,smooth=smooth)
            seen_orders.add(order)
        print(n,k,s,d,fp,'fibers',len(rec.get('witnesses',[])),flush=True)
        tests.append(rec)
    assert total == count
    return {'order':n,'prime':p,'root':root,'sectors':tests}


if __name__ == '__main__':
    n = int(sys.argv[1])
    p = int(sympy.nextprime(4000))
    while (p-1) % (2*n):
        p = int(sympy.nextprime(p))
    result = run(n,p)
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
