"""Independent exact two-characteristic-polynomial gcd test in the trivial sector."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from math import comb
import sys
import numpy as np
from flint import nmod_mat

n=int(sys.argv[1]) if len(sys.argv)>1 else 11
p=1009
with TemporaryDirectory() as work:
    exe=Path(work)/'review'; out=Path(work)/'orbit.txt'
    run(['c++','-O3','-std=c++14',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
    run([str(exe),str(n),str(out)],check=True)
    with out.open() as f:
        count,d=map(int,f.readline().split())
        arr=np.loadtxt(f,dtype=np.int64,ndmin=2)
assert arr.shape==(d,1+2*d)
size,A,N=arr[:,0],arr[:,1:d+1],arr[:,d+1:]
assert sum(size)==count==comb(2*n,n)//(n+1)
for matrix in (A,N):
    weighted=size[:,None]*matrix
    assert np.array_equal(weighted,weighted.T)
M=nmod_mat(A.tolist(),p); inv=M.inv()
P=(inv*nmod_mat(N.tolist(),p)).charpoly()
P1=(inv*nmod_mat((N+size[None,:]).tolist(),p)).charpoly()
assert P.degree()==P1.degree()==d and P.gcd(P1).degree()==0
print(n,count,d,p,int(M.det()),int(P[0]),int(P1[0]),P.gcd(P1).degree())
