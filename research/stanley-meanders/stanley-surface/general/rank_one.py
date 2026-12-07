"""True high-cycle, rank-one irreducibility section in the invariant sector.
Run with assertion checking enabled. Requires NumPy and python-flint.
"""
from ctypes import CDLL, c_int, c_void_p
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from math import comb
import sys
import numpy as np
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'stanley-eight'))
from commutant import matchings, image


def certify(n, lib):
    p = 65537
    words = matchings(n)
    N = len(words)
    assert 5 <= n < 31 and N == comb(2*n,n)//(n+1)
    index = {x:i for i,x in enumerate(words)}
    owner = np.full(N, -1, dtype=np.int32)
    reps = []
    for i, w in enumerate(words):
        if owner[i] >= 0:
            continue
        orbit = {index[image(w,a,s)] for a in range(2*n) for s in (-1,1)}
        assert all(owner[j] < 0 for j in orbit)
        owner[list(orbit)] = len(reps)
        reps.append(i)
    reps = np.array(reps,dtype=np.int32)
    d = len(reps)
    perm = np.ascontiguousarray(np.array(words,dtype=np.uint8)[:,::2]//2)
    assert np.all(np.sort(perm,axis=1)==np.arange(n))
    A = np.zeros((d,d),dtype=np.int64)
    B = A.copy()
    lib.long_cycle_rows(n,N,d,*(c_void_p(x.ctypes.data) for x in (perm,reps,owner,A,B)))
    size = np.bincount(owner)
    assert sum(size) == N
    assert np.array_equal(size[:,None]*A,(size[:,None]*A).T)
    assert np.array_equal(size[:,None]*B,(size[:,None]*B).T)
    # Compare every element of four representative rows against direct iteration.
    for i in sorted({0,d//3,2*d//3,d-1}):
        ca = np.zeros(d,dtype=np.int64)
        cb = ca.copy()
        base = np.argsort(perm[reps[i]])
        for j,sigma in enumerate(perm):
            v = base[sigma]
            todo = set(range(n)); lens = []
            while todo:
                h = next(iter(todo)); q = 0
                while h in todo:
                    todo.remove(h); h = v[h]; q += 1
                lens.append(q)
            m = max(lens)
            if m == n: ca[owner[j]] += 1
            elif 2*m > n: cb[owner[j]] += (n-m)**2 + (n-m) + 1
        assert np.array_equal(ca,A[i]) and np.array_equal(cb,B[i])
    Am = nmod_mat(A.tolist(),p)
    invA = Am.inv()
    v = np.array((invA*nmod_mat([[1]]*d,p)).tolist(), dtype=np.int64).ravel()
    K = np.array((invA*nmod_mat(B.tolist(),p)).tolist(), dtype=np.int64)
    assert d*(p-1)**2 < 2**63
    columns = np.empty((d,d),dtype=np.int64)
    for i in range(d):
        columns[:,i] = v
        v = (K@v)%p
    witness = int(nmod_mat(columns.tolist(),p).det())
    print(n,N,d,int(Am.det()),witness,flush=True)
    assert witness != 0


if __name__ == '__main__':
    with TemporaryDirectory() as work:
        libpath = Path(work)/'long_cycle_rows.so'
        run(['c++','-O3','-std=c++14','-shared','-fPIC',str(Path(__file__).with_name('long_cycle_rows.cpp')),'-o',str(libpath)],check=True)
        lib = CDLL(str(libpath)); lib.long_cycle_rows.restype = None
        lib.long_cycle_rows.argtypes = [c_int]*3+[c_void_p]*5
        for n in [int(s) for s in sys.argv[1:]] or range(5,12):
            certify(n,lib)
