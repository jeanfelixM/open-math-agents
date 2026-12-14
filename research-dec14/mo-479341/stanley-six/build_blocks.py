"""Compute rational dihedral blocks for the order-six refined meander matrix."""
from functools import lru_cache
import json
from pathlib import Path

import sympy as sp


@lru_cache(maxsize=None)
def matchings(n):
    if n == 0:
        return ((),)
    return tuple(
        (2 * j + 1,) + tuple(x + 1 for x in a) + (0,)
        + tuple(x + 2 * j + 2 for x in b)
        for j in range(n) for a in matchings(j) for b in matchings(n-j-1)
    )


def image(m, offset, sign):
    N = len(m)
    return tuple((offset + sign*m[(sign*(i-offset)) % N]) % N for i in range(N))


def loop_type(m, w):
    unseen = set(range(0, len(m), 2))
    lengths = []
    while unseen:
        j = next(iter(unseen))
        k = 0
        while j in unseen:
            unseen.remove(j)
            j = m[w[j]]
            k += 1
        lengths.append(k)
    return tuple(sorted(lengths))


def main():
    n = 6
    N = 2*n
    match = matchings(n)
    C = len(match)
    index = {m: j for j, m in enumerate(match)}
    assert C == len(index) == 132
    rotate = [index[image(m, 1, 1)] for m in match]
    reflect = [index[image(m, 0, -1)] for m in match]
    shapes = [[loop_type(m, w) for w in match] for m in match]
    for i in range(C):
        for j in range(C):
            assert shapes[i][j] == shapes[rotate[i]][rotate[j]]
            assert shapes[i][j] == shapes[reflect[i]][reflect[j]]
    masks = {
        t: sp.Matrix([[int(u == t) for u in row] for row in shapes])
        for t in sorted(set(t for row in shapes for t in row))
    }

    data = {}
    for d in sp.divisors(N):
        weights = [
            sum(h * sp.mobius(d//h) for h in sp.divisors(sp.gcd(d, k)))
            for k in range(N)
        ]
        for sign in [1, -1]:
            projector = sp.zeros(C)
            for j in range(C):
                i = j
                for weight in weights:
                    projector[i, j] += weight
                    projector[reflect[i], j] += sign * weight
                    i = rotate[i]
            assert projector == projector.T and projector**2 == 2*N*projector
            basis_cols = projector.rref()[1]
            dim = len(basis_cols)
            print(d, sign, dim, flush=True)
            if dim == 0 or (d > 2 and sign < 0):
                continue
            basis = projector[:, basis_cols]
            rows = basis.T.rref()[1]
            to_basis = basis[rows, :].inv()
            blocks = []
            for shape, mask in masks.items():
                mapped = mask*basis
                block = to_basis*mapped[rows, :]
                assert basis*block == mapped
                den, numerator = block.to_DM().clear_denoms(convert=True)
                blocks.append([shape, int(den.to_sympy()), [[int(c) for c in row] for row in numerator.to_list()]])
            data[f'{d},{sign}'] = blocks
    Path(__file__).with_name('blocks.json').write_text(json.dumps(data))


if __name__ == '__main__':
    main()
