"""Locate the hook octic in the seven rational order-eight factors.

This finite calculation supplies the upper multiplicity bounds in factor-hook-octic.md.
It uses the independent permutation enumeration from review_eight.py.
"""
from math import gcd

import numpy as np
from flint import nmod_mat, nmod_poly

from review_eight import model, support_basis

OCTIC = [14, 208, 1181, 3232, 4526, 3232, 1181, 208, 14]


def hook_weights(shapes, t, p):
    x = nmod_poly([0,1],p)
    values, derivs = [], []
    for shape in shapes:
        entry = nmod_poly([1],p)
        for j in shape:
            entry *= 1-(-x)**j
        reduced, rem = divmod(entry,1+x)
        assert not rem
        values.append(int(reduced(t)))
        derivs.append(int(reduced.derivative()(t)))
    return np.array(values), np.array(derivs)


def compress(matrix, basis, p):
    rows, columns = basis
    return np.column_stack([matrix[np.ix_(rows,sites)] @ weights % p
                            for sites, weights in columns])


def main():
    p, t = 769, 675
    octic = nmod_poly(OCTIC,p)
    assert octic(t)==0 and octic.derivative()(t)!=0
    assert [f.degree() for f,e in nmod_poly(OCTIC,19).factor()[1]] == [8]
    shapes, types, rotation, reflection = model()
    w, dw = hook_weights(shapes,t,p)
    ranks = []
    sectors = [(1,1),(1,-1),(2,1),(2,-1),(4,0),(8,0),(16,0)]
    primitive16 = 136
    assert pow(primitive16,16,p)==1 and pow(primitive16,8,p)==p-1
    for d,sign in sectors:
        roots = [pow(primitive16,16*k//d,p)
                 for k in range(1,max(2,d//2)) if gcd(k,d)==1]
        losses = []
        for root in roots:
            basis = support_basis(rotation,reflection,d,sign,root,p)
            value = compress(w[types],basis,p)
            deriv = compress(dw[types],basis,p)
            dim = len(value)
            loss = dim - nmod_mat(value.tolist(),p).rank()
            doubled = np.block([[value,deriv],[np.zeros_like(value),value]])
            double_loss = 2*dim - nmod_mat(doubled.tolist(),p).rank()
            assert double_loss == loss
            losses.append(loss)
        ranks.append(losses)
        print(f'order {d}, sign {sign:+}: zero multiplicities {losses}')
    assert ranks==[[0],[0],[0],[0],[4],[2,2],[0,0,0,0]]


if __name__ == '__main__':
    main()
