"""Check the tangent cone at the parity-forced point of the three-shape surface.

Usage: python -B parity_tangent.py 9 [k [reflection-sign]]
Requires NumPy, SymPy, python-flint and the neighboring order-eight scripts.
"""
from functools import lru_cache
from math import gcd
from pathlib import Path
import sys

import numpy as np
from flint import nmod_mat, nmod_poly
from sympy import isprime, primitive_root

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'stanley-eight'))
from three_shape import image, matchings, orbit_basis


def first_columns(a, n, p):
    return nmod_mat(a.nrows(), n, [a[i,j] for i in range(a.nrows()) for j in range(n)], p)


def interpolate(values, p):
    polynomial = nmod_poly([], p)
    basis = nmod_poly([1], p)
    diff = list(values)
    denom = 1
    for k in range(len(values)):
        polynomial += basis * (diff[0] * pow(denom, -1, p) % p)
        basis *= nmod_poly([-k, 1], p)
        denom = denom * (k+1) % p
        diff = [(b-a) % p for a,b in zip(diff,diff[1:])]
    return polynomial


def cone_discriminant(a, c, p):
    h = a.nrows()
    degree = h*(h-1)
    assert p > degree + 4
    def value(t):
        f = (a*t+c).charpoly()
        return int(f.resultant(f.derivative()))
    g = interpolate([value(t) for t in range(degree+1)], p)
    assert all(int(g(t)) == value(t) for t in (-1,-2))
    return (g.degree(), g.gcd(g.derivative()).degree(), int(g[degree]), int(g[0]))


def check(n, chosen=None):
    assert n%2==1 and n>=5
    period = 2*n
    p = next(p for p in range(60001,90000,2) if (p-1)%period==0 and isprime(p))
    zeta = pow(int(primitive_root(p)),(p-1)//period,p)
    words = matchings(n)
    index = {u:i for i,u in enumerate(words)}
    rot = [index[image(u,1,1)] for u in words]
    refl = [index[image(u,0,-1)] for u in words]
    perms = np.asarray(words,dtype=np.int16)[:,::2]//2
    sign = np.ones(len(words),dtype=np.int8)
    for i in range(n):
        for j in range(i):
            sign[perms[:,j]>perms[:,i]] *= -1
    assert np.array_equal(sign,sign[rot]) and np.array_equal(sign,sign[refl])
    coords = np.arange(n)
    rows = np.arange(len(perms))
    @lru_cache(maxsize=400 if n<=9 else 4)
    def shape_row(u):
        rel = np.argsort(perms[u])[perms]
        moved = rel != coords
        support = moved.sum(axis=1)
        start = moved.argmax(axis=1)
        pos = start.copy()
        labels = np.full(len(rows),-1,dtype=np.int8)
        for length in range(1,n+1):
            pos = rel[rows,pos]
            # Checking only a return at length would mistake a smaller orbit
            # dividing that length for the desired single long cycle.
            if length == 1:
                live = pos != start
            else:
                done = live & (pos==start)
                if length >= n-2:
                    labels[done & (support==length)] = n-length
                live &= ~done
        return labels
    sectors = [(0,1),(0,-1),(n,1),(n,-1)]
    used = set()
    for k in range(1,n):
        order = period//gcd(k,period)
        if order not in used:
            used.add(order)
            sectors.append((k,None))
    if chosen is not None:
        sectors = [chosen]
    for k,eps in sectors:
        basis = orbit_basis(rot,refl,pow(zeta,k,p),eps,p,period)
        d=len(basis)
        if not d:
            continue
        h = abs(sum(int(sign[u]) for u,_ in basis))
        flat = [(v,j,w) for j,(_,col) in enumerate(basis) for v,w in col.items()]
        members, cols, weights = np.array(flat,dtype=np.int64).T
        assert len(flat)*p < 2**53
        vals=np.empty((3,d,d),dtype=np.int64)
        for i,(u,_) in enumerate(basis):
            lab=shape_row(u)[members]
            for s in range(3):
                select=lab==s
                vals[s,i] = np.bincount(cols[select],weights=weights[select],minlength=d).astype(np.int64)%p
        A,B,C=[nmod_mat(m.tolist(),p) for m in vals]
        null,hn = B.nullspace()
        print('order sector dimension, sign imbalance, modular nullity:',n,k,eps,d,h,hn,'prime',p,flush=True)
        if hn!=h:
            raise AssertionError(('parity rank bound not attained',n,k,eps,h,hn))
        if h<=1:
            print('smooth point' if h else 'point off surface',flush=True)
            continue
        right = first_columns(null,h,p)
        leftnull,hl = B.transpose().nullspace()
        assert hl==h
        left = first_columns(leftnull,h,p).transpose()
        g=left*right
        assert g.det()
        q=g.inv()*left
        cert=cone_discriminant(q*A*right,q*C*right,p)
        print('discriminant degree, gcd degree, leading and constant coefficients:',*cert,flush=True)
        assert cert[0] == h*(h-1) and cert[1] == 0, (n,k,eps,cert)
        print('ordinary isolated point',flush=True)


if __name__=='__main__':
    args=[int(a) for a in sys.argv[1:]]
    check(args[0] if args else 9,(args[1],args[2] if len(args)>2 else None) if len(args)>1 else None)
