"""Order-ten nonreal sectors, bounded-memory discriminants on multiplicative cosets.
Python 3 with NumPy, SymPy and python-flint. E.g. python -B nonreal_ten_surface.py 1 2 5.
Uses at most four worker processes; each transforms a 1024 by d+1 coefficient array.
"""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from multiprocessing import get_context
from os import environ
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    environ[name]='1'
import numpy as np
import sympy
from flint import nmod_mat, nmod_poly

sys.path.insert(0,str(Path(__file__).resolve().parent/'nine'))
import sector_nine as nine

P,GEN,L,Q=737281,11,1024,720
NGRID=L*Q
assert sympy.isprime(P) and NGRID==P-1 and (P-1)%20==0
assert all(pow(GEN,(P-1)//q,P)!=1 for q in (2,3,5))
assert 45*P**2<2**63


def order_ten_sector(k):
    n=10;words=nine.matchings(n);assert len(words)==16796
    idx={w:i for i,w in enumerate(words)}
    rot=[idx[nine.image(w,1,1)] for w in words]
    refl=[idx[nine.image(w,0,-1)] for w in words]
    root=pow(GEN,(P-1)//20,P)
    basis=nine.orbit_basis(rot,refl,pow(root,k,P),None,P,20)
    d=len(basis); assert d=={1:827,2:852,5:828}[k]
    col=np.full(len(words),-1,dtype=np.int32);wgt=np.zeros(len(words),dtype=np.int64)
    for j,(_,v) in enumerate(basis):
        for a,b in v.items():col[a]=j;wgt[a]=b
    pi=np.array(words,dtype=np.int16)[:,::2]//2;rows=np.arange(len(words)); base=np.arange(n)
    a=np.zeros((d,d),dtype=np.int64); b=np.zeros_like(a)
    for i,(u,_) in enumerate(basis):
        rel=np.argsort(pi[u])[pi];moved=rel!=base;fixed=n-moved.sum(axis=1)
        first=moved.argmax(axis=1);cur=first.copy();length=np.zeros(len(rows),dtype=np.int16)
        for j in range(1,n+1):
            cur=rel[rows,cur];length[(length==0)&(cur==first)]=j
        valid=(fixed+length==n)&(col>=0)
        for j,(ac,bc) in enumerate([(1,0),(0,1),(2,3)]):
            mask=valid&(fixed==j)
            if ac:np.add.at(a[i],col[mask],ac*wgt[mask])
            if bc:np.add.at(b[i],col[mask],bc*wgt[mask])
    return a%P,b%P


def setup(directory):
    global DIR,SMALL,A,B,C
    DIR=Path(directory);SMALL=nine.Fourier(L,P,GEN)
    A=np.load(DIR/'a.npy',mmap_mode='r');B=np.load(DIR/'b.npy',mmap_mode='r');C=None


def characteristic(t):
    return nmod_mat(((t*A+B)%P).tolist(),P).charpoly()


def char_row(j):
    return [int(x) for x in characteristic(pow(SMALL.root,j,P)).coeffs()]


def coset_resultants(j):
    global C
    if C is None:C=np.load(DIR/'coeff.npy',mmap_mode='r')
    point=pow(GEN,j,P)
    powers=np.empty(L,dtype=np.int64);x=1
    for i in range(L):powers[i]=x;x=x*point%P
    grid=SMALL.transform((powers[:,None]*C)%P)
    out=np.empty(L,dtype=np.int32)
    for i,row in enumerate(grid):
        h=nmod_poly(row.tolist(),P);out[i]=int(h.resultant(h.derivative()))
    return out


def inverse_resultant_grid(vals):
    # With h=2^14 and 45*h=P-1, recover coefficient sums with k fixed mod h.
    # A final inverse 45th-root transform separates the 45 entries in each sum.
    radix,h=45,16384
    assert len(vals)==radix*h and pow(GEN,radix,P)==pow(GEN,NGRID//h,P)
    fft=nine.Fourier(h,P,GEN)
    grouped=fft.transform(vals.reshape(h,radix),inverse=True).T
    twist=np.array([pow(GEN,-k,P) for k in range(h)],dtype=np.int64)
    factors=np.ones(h,dtype=np.int64)
    for s in range(radix):
        grouped[s]=(grouped[s]*factors)%P;factors=(factors*twist)%P
    last=np.array([[pow(GEN,-h*s*j,P) for s in range(radix)] for j in range(radix)],dtype=np.int64)
    return ((last@grouped)%P*pow(radix,-1,P)%P).ravel()


def run(k):
    a,b=order_ten_sector(k);d=len(a);expected=d*(d-1)
    assert expected<NGRID and d<L
    with TemporaryDirectory() as tmp:
        wd=Path(tmp); np.save(wd/'a.npy',a);np.save(wd/'b.npy',b)
        small=nine.Fourier(L,P,GEN); v=np.empty(NGRID,dtype=np.int32)
        with ProcessPoolExecutor(4,mp_context=get_context('spawn'),initializer=setup,initargs=(tmp,)) as pool:
            vals=np.array(list(pool.map(char_row,range(L),chunksize=2)),dtype=np.int64)
            coeff=small.transform(vals,inverse=True)
            assert all(not coeff[d-i+1:,i].any() for i in range(d+1))
            np.save(wd/'coeff.npy',coeff);print('k',k,'bivariate coefficients recovered',flush=True)
            for j,arr in enumerate(pool.map(coset_resultants,range(Q),chunksize=1)):
                v[j::Q]=arr
                if j%180==179:print('k',k,'cosets',j+1,flush=True)
        co=inverse_resultant_grid(v);disc=nmod_poly(co.tolist(),P)
        for t in (0,3,11,19):
            poly=nmod_mat(((t*a+b)%P).tolist(),P).charpoly();assert disc(t)==poly.resultant(poly.derivative())
        g=disc.gcd(disc.derivative()).degree()
        print(f'k={k} d={d} p={P} degree={disc.degree()} gcd={g} leading={int(disc.leading_coefficient())} constant={int(disc(0))} sha256={sha256(co[:expected+1].astype("<u4").tobytes()).hexdigest()}',flush=True)
        assert disc.degree()==expected and g==0

if __name__=='__main__':
    for k in map(int,sys.argv[1:] or [1,2,5]):run(k)
