"""Reproduce the order-eight meander determinant finite-field certificates.

Requires numpy, sympy, and python-flint. Run with assertions enabled.
"""
import json
from itertools import product
from math import gcd, prod
from pathlib import Path
import sys

import numpy as np
import sympy as sp
from flint import nmod_mat, nmod_poly

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stanley-six"))
from build_blocks import image, loop_type, matchings

N = 16
PVALUES = (2, 3, 5, 7, 11, 13, 17)
CERT = HERE / "factor-certificates.json"


def orbits():
    words = matchings(8)
    index = {x:i for i,x in enumerate(words)}
    assert len(index) == 1430
    rotation = [index[image(w, 1, 1)] for w in words]
    reflection = [index[image(w, 0, -1)] for w in words]
    cycles = []
    visited = set()
    for i in range(len(words)):
        if i in visited:
            continue
        cycle = []
        j = i
        while j not in visited:
            cycle.append(j)
            visited.add(j)
            j = rotation[j]
        assert i == j and N % len(cycle) == 0
        cycles.append(cycle)
    return words, cycles, reflection


def signed_basis(cycles, reflection, r, sign):
    visited = set()
    basis = []
    for c in cycles:
        if c[0] in visited:
            continue
        row = {}
        consistent = r ** len(c) == 1
        for k, u in enumerate(c):
            for v, val in [(u, r**k), (reflection[u], sign * r**k)]:
                if v in row and row[v] != val:
                    consistent = False
                row[v] = val
        assert not visited.intersection(row)
        visited.update(row)
        if consistent:
            assert row[c[0]] == 1
            basis.append((c[0], row))
    assert len(visited) == 1430
    return basis


def make_template(words, cycles, reflection, sector):
    """Integer coefficient matrices indexed by phase power and p1 degree."""
    d, sign = sector
    if d <= 2:
        basis = signed_basis(cycles, reflection, 1 if d == 1 else -1, sign)
        rows = [u for u, _ in basis]
        cols = [[(v, 0, s) for v,s in col.items()] for _, col in basis]
        order = 1
    else:
        orbit_basis = [c for c in cycles if len(c) % d == 0]
        rows = [c[0] for c in orbit_basis]
        cols = [[(v, k % d, 1) for k,v in enumerate(c)] for c in orbit_basis]
        order = d
    dim = len(rows)
    template = np.zeros((order,9,dim,dim), dtype=np.int64)
    for i,u in enumerate(rows):
        for j,col in enumerate(cols):
            for v,k,sgn in col:
                shape = loop_type(words[u], words[v])
                weight = prod(PVALUES[x-2] for x in shape if x > 1)
                template[k,shape.count(1),i,j] += sgn * weight
    return template


def reduce_template(template, root, p):
    order = template.shape[0]
    assert int(np.abs(template).max()) * order * p < 2**63
    powers = np.array([pow(root,j,p) for j in range(order)], dtype=np.int64)
    reduced = np.einsum("r,rkij->kij",powers,template) % p
    dim = reduced.shape[-1]
    assert np.array_equal(reduced[8], np.eye(dim, dtype=np.int64))
    return reduced


def polynomial(template, root, p):
    block = reduce_template(template, root, p)
    dim = block.shape[-1]
    degree = 8*dim
    assert degree < p and 9 * p**2 < 2**63 and degree*p**2 < 2**63
    values = []
    for t in range(degree+1):
        powers = np.array([pow(t,j,p) for j in range(9)], dtype=np.int64)
        mat = np.einsum("k,kij->ij", powers, block) % p
        values.append(int(nmod_mat(mat.tolist(), p).det()))

    # Newton forward interpolation at arguments 0,1,...,degree.
    diffs = np.array(values, dtype=np.int64)
    coeffs = np.zeros(degree+1,dtype=np.int64)
    basis = np.array([1],dtype=np.int64)
    for j in range(degree+1):
        coeffs[:j+1] = (coeffs[:j+1] + int(diffs[0]) * basis) % p
        if j != degree:
            diffs = (diffs[1:]-diffs[:-1]) % p
            basis = (np.r_[0,basis] - j*np.r_[basis,0]) % p
            basis = basis * pow(j+1,-1,p) % p
    assert coeffs[-1] == 1
    return nmod_poly(coeffs.tolist(),p)


def signatures(template, sector):
    d,s = sector
    remaining = set(range(1,4*template.shape[-1]+1))
    records = {}
    distinction = None
    for p in sp.primerange(max(743,8*template.shape[-1]+1),5000):
        if (p-1) % 16:
            continue
        root = pow(int(sp.primitive_root(p)), (p-1)//d, p) if d>2 else 1
        if d>2:
            assert int(sp.n_order(root,p)) == d
        if distinction is None:
            orders = [a for a in range(1,max(2,d//2)) if gcd(a,d)==1] if d>2 else [1]
            constants = []
            for a in orders:
                block = reduce_template(template,pow(root,a,p),p)
                constants.append(int(nmod_mat(block[0].tolist(),p).det()))
            if len(set(constants)) == len(orders):
                distinction = [p,root,orders,constants]
        poly = polynomial(template,root,p)
        _, factors = poly.factor()
        if any(m != 1 for f,m in factors):
            print(sector,p,"non-squarefree",flush=True)
            continue
        # The library's complete factorization is checked again by product and
        # separate Frobenius tests in the independent verification.
        sig = sorted(f.degree() for f,m in factors)
        sums = {0}
        for v in sig:
            sums |= {i+v for i in sums}
        candidates = remaining & sums
        if candidates != remaining:
            records[str(p)] = [root,sig]
            remaining = candidates
            print(sector,p,sig,"candidates",len(remaining),flush=True)
        if not remaining and distinction is not None:
            break
    assert not remaining and distinction is not None
    return {"dimension":template.shape[-1],"degree":8*template.shape[-1],
            "prime_signatures":records,"constant_witness":distinction}


def main():
    words,cycles,reflection = orbits()
    sectors = [(d,s) for d,s in product((1,2),(1,-1))]+[(d,0) for d in (4,8,16)]
    records = {}
    for sector in sectors:
        template = make_template(words,cycles,reflection,sector)
        print("starting",sector,"dim",template.shape[-1],flush=True)
        records[str(sector)] = signatures(template,sector)
        CERT.write_text(json.dumps({"specialization":PVALUES,"sectors":records},indent=2)+"\n")
    dim = sum(rec["dimension"]*(int(sp.totient(d)) if d>2 else 1) for (d,s),rec in zip(sectors,records.values()))
    assert dim == 1430


if __name__ == "__main__":
    main()
