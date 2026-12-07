"""Smooth three-shape plane sections in finite Catalan orders.

Requires NumPy, SymPy, python-flint and the neighboring stanley-six code.
The default checks orders five through eight; a single order may be specified.
"""
from functools import lru_cache
from itertools import product
from math import gcd
import sys

import numpy as np
from flint import nmod_mat, nmod_poly
from sympy import isprime, primitive_root

from commutant import image, loop_type, matchings
from sparse_pencil import inverse_transform

PRIMES = {5:40961,6:147457,7:86017,8:65537}


def orbit_basis(rot, refl, root, sign, p, period):
    seen = set()
    basis = []
    for first in range(len(rot)):
        if first in seen:
            continue
        col = {}
        u = first
        good = True
        weight = 1
        for _ in range(period):
            choices = [(u,weight)]
            if sign is not None:
                choices.append((refl[u], sign * weight % p))
            for v,w in choices:
                if v in col and col[v] != w:
                    good = False
                col[v] = w
            u = rot[u]
            weight = weight * root % p
        assert u == first and not seen.intersection(col)
        seen.update(col)
        if good:
            assert col[first] == 1
            basis.append((first,col))
    return basis


def discriminate(a,b,p,primitive):
    d=len(a)
    degree=d*(d-1)
    count=1<<degree.bit_length()
    assert (p-1)%count==0 and 4*p*p<2**63
    root=pow(primitive,(p-1)//count,p)
    def value(t):
        mat=nmod_mat(((t*a+b)%p).tolist(),p)
        g=mat.charpoly()
        return int(g.resultant(g.derivative()))
    vals=[value(pow(root,i,p)) for i in range(count)]
    disc=nmod_poly(inverse_transform(vals,root,p).tolist(),p)
    assert disc.degree()==degree and disc.gcd(disc.derivative()).degree()==0
    assert disc(0)==value(0) and disc(3)==value(3)
    return degree


def check(n):
    period = 2*n
    p = PRIMES[n]
    assert isprime(p) and (p-1) % period==0
    gen = int(primitive_root(p))
    root = pow(gen,(p-1)//period,p)
    words=matchings(n)
    index={w:i for i,w in enumerate(words)}
    rot=[index[image(w,1,1)] for w in words]
    refl=[index[image(w,0,-1)] for w in words]
    selected={(n,):0,(1,n-1):1,(1,1,n-2):2}
    @lru_cache(maxsize=None)
    def typ(u,v):
        return selected.get(loop_type(words[u],words[v]))
    # One representative for each nonreal Galois orbit, along with all signs.
    sectors=list(product((0,n),(1,-1)))
    seen=set()
    for k in range(1,n):
        order=period//gcd(k,period)
        if order not in seen:
            sectors.append((k,None))
            seen.add(order)
    for k,sign in sectors:
        basis=orbit_basis(rot,refl,pow(root,k,p),sign,p,period)
        d=len(basis)
        if d<=1:
            print(n,k,sign,d,'empty or linear')
            continue
        mats=np.zeros((3,d,d),dtype=np.int64)
        for i,(u,_) in enumerate(basis):
            for j,(_,col) in enumerate(basis):
                for v,weight in col.items():
                    label=typ(u,v)
                    if label is not None:
                        mats[label,i,j] += weight
        A,B,C=mats % p
        degree=discriminate((A+2*C)%p,(B+3*C)%p,p,gen)
        print(f'n={n} prime={p} k={k} sign={sign}: dimension={d} '
              f'discriminant degree={degree} gcd degree=0',flush=True)


if __name__=='__main__':
    for n in ([int(sys.argv[1])] if len(sys.argv)>1 else [5,6,7,8]):
        check(n)
