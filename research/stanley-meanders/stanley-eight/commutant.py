"""Exact modular commutant certificate for the order-eight meander type matrices."""
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stanley-six"))
from build_blocks import matchings, image, loop_type

N = 16
P = 65537
# Fermat prime, primitive 16th root (verified below).
ROOT = pow(3, (P - 1) // N, P)


def partitions(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n + 1):
        for rest in partitions(n - i, i):
            yield (i,) + rest


def orbit_basis(rotation, reflection, char, sign=None):
    """Coordinates of an eigenspace via its disjoint orbit supports."""
    seen = set()
    basis = []
    for u in range(len(rotation)):
        if u in seen:
            continue
        row = {}
        consistent = True
        v, weight = u, 1
        for _ in range(N):
            pairs = [(v, weight)]
            if sign is not None:
                pairs.append((reflection[v], sign * weight % P))
            for w, h in pairs:
                if w in row and row[w] != h:
                    consistent = False
                row[w] = h
            v, weight = rotation[v], weight * char % P
        assert v == u and not seen.intersection(row)
        seen.update(row)
        if consistent:
            assert row[u] == 1
            basis.append((u, row))
    return basis


def independent_pivots(mat):
    """Indices of pivot columns and an invertible row minor, over the prime field."""
    mat = np.asarray(mat, dtype=np.int64).copy() % P
    labels = list(range(mat.shape[0]))
    rows, cols = [], []
    for col in range(mat.shape[1]):
        k = len(rows)
        nz = np.flatnonzero(mat[k:, col])
        if not len(nz):
            continue
        pos = k + int(nz[0])
        mat[[k, pos]] = mat[[pos, k]]
        labels[k], labels[pos] = labels[pos], labels[k]
        factor = mat[k+1:, col] * pow(int(mat[k,col]), -1, P) % P
        mat[k+1:, col:] = (mat[k+1:, col:] - factor[:,None] * mat[k,col:]) % P
        rows.append(labels[k])
        cols.append(col)
    return rows, cols


def krylov(mat, vec, dim):
    columns = []
    for _ in range(dim):
        columns.append(vec)
        vec = mat @ vec % P
    return np.stack(columns, axis=1)


def sector_matrices(basis, types):
    dim = len(basis)
    mats = np.zeros((len(SHAPES), dim, dim), dtype=np.int64)
    for i, (u, _) in enumerate(basis):
        for j, (_, column) in enumerate(basis):
            for v, weight in column.items():
                mats[types(u, v),i,j] += weight
    return mats % P


SHAPES = tuple(partitions(8))

def main():
    assert P == 2**16 + 1 and all(P % a for a in range(2,257))
    assert pow(ROOT,8,P) == P-1
    words = matchings(8)
    index = {v:i for i,v in enumerate(words)}
    assert len(index) == len(words) == 1430
    rotation = [index[image(v,1,1)] for v in words]
    reflection = [index[image(v,0,-1)] for v in words]
    shape_ids = {t:i for i,t in enumerate(SHAPES)}
    assert len(shape_ids) == 22
    @lru_cache(maxsize=None)
    def types(u,v):
        return shape_ids[loop_type(words[u],words[v])]
    sectors = [(k,s) for k,s in product((0,8),(1,-1))]+[(k,None) for k in range(1,8)]
    fingerprints = set()
    trace_values = []
    dimensions = []
    for k,s in sectors:
        b = orbit_basis(rotation,reflection,pow(ROOT,k,P),s)
        d = len(b)
        m = sector_matrices(b,types)
        assert np.array_equal(m[0],np.eye(d,dtype=np.int64))
        traces = tuple(int(np.trace(x)) % P for x in m)
        fingerprint = (d, traces)
        duplicate = fingerprint in fingerprints
        fingerprints.add(fingerprint)
        dimensions.append(d * (1 if s is not None else 2))
        # These two fixed linear combinations and this vector certify all 11 blocks.
        acoef = np.array([prod([2,3,5,7,11,13,17,19][i-1] for i in part)%P for part in SHAPES], dtype=np.int64)
        bcoef = np.array([prod([3,5,7,11,13,17,19,23][i-1] for i in part)%P for part in SHAPES], dtype=np.int64)
        A = np.einsum("i,ijk->jk", acoef, m) % P
        B = np.einsum("i,ijk->jk", bcoef, m) % P
        v = np.arange(1,d+1,dtype=np.int64)
        V = krylov(A,v,d)
        rank1 = len(independent_pivots(V)[1])
        T = (krylov(A,B@v%P,d)-B@V) % P
        rank2 = len(independent_pivots(T[:,1:])[1])
        trace_A = int(np.trace(A)) % P
        trace_values.append(trace_A)
        print(f"k={k:2}, sign={str(s):4}, dimension={d:2}, "
              f"Krylov ranks={rank1},{rank2}, trace(A)={trace_A}", flush=True)
        assert (rank1,rank2)==(d,d-1)
    assert sum(dimensions)==1430
    assert len(fingerprints)==11
    assert len(set(trace_values)) == 11


if __name__ == '__main__':
    main()
