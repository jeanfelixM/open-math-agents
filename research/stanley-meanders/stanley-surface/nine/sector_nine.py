"""Order-nine three-shape surface certificates. Python 3, NumPy, SymPy, python-flint.
Run from any directory; optional sector names match the KEYS below.
"""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from flint import nmod_mat, nmod_poly
from sympy import isprime

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'stanley-eight'))
from three_shape import image, loop_type, matchings, orbit_basis

N, P, GEN = 9, 1179649, 19
KEYS = {'0-':(0,-1), '9+':(9,1), '9-':(9,-1), '0+':(0,1),
        '1':(1,None), '2':(2,None), '3':(3,None), '6':(6,None)}
assert isprime(P) and P-1 == 9 * 2**17
assert all(pow(GEN,(P-1)//q,P)!=1 for q in (2,3)) and 2*P**2<2**63


class Fourier:
    """Finite Fourier transform along the first axis (forward has positive exponent)."""
    def __init__(self, size, prime, generator):
        self.prime=prime
        assert size>1 and size & (size-1)==0 and (prime-1)%size==0
        self.size = size
        self.root = pow(generator, (prime-1)//size, prime)
        idx = np.arange(size,dtype=np.int64)
        rev = np.zeros(size,dtype=np.int64)
        for bit in range(size.bit_length()-1):
            rev = 2*rev+((idx >> bit)&1)
        self.rev=rev
        self.steps=[]
        for width_power in range(1,size.bit_length()):
            width = 2**width_power
            step = pow(self.root,size//width,self.prime)
            forward=np.array([pow(step,i,self.prime) for i in range(width//2)],dtype=np.int64)
            backward=np.array([pow(step,-i,self.prime) for i in range(width//2)],dtype=np.int64)
            self.steps.append((width,forward,backward))

    def transform(self,v,inverse=False):
        a=np.asarray(v,dtype=np.int64)[self.rev,:].copy()
        size,cols=a.shape
        assert size==self.size
        for width,fwd,back in self.steps:
            h=width//2
            blocks=a.reshape(-1,width,cols)
            left=blocks[:,:h,:].copy()
            right=(blocks[:,h:,:]*(back if inverse else fwd)[None,:,None])%self.prime
            blocks[:,:h,:]=(left+right)%self.prime
            blocks[:,h:,:]=(left-right)%self.prime
        if inverse:
            a = a*pow(size,-1,self.prime)%self.prime
        return a


class Sectors:
    def __init__(self):
        self.words=matchings(N)
        assert len(self.words)==4862
        index={m:i for i,m in enumerate(self.words)}
        self.rot=[index[image(m,1,1)] for m in self.words]
        self.refl=[index[image(m,0,-1)] for m in self.words]
        self.perms=np.asarray(self.words)[:,::2]//2
        self.pos=np.arange(N)
        self.rows=np.arange(len(self.words))
        self.cache={}

    def labels(self,u):
        if u not in self.cache:
            rel=np.argsort(self.perms[u])[self.perms]
            moved=rel!=self.pos
            fixed=N-moved.sum(axis=1)
            first=np.argmax(moved,axis=1)
            cur=first.copy()
            length=np.zeros(len(cur),dtype=np.int32)
            for i in range(1,N+1):
                cur=rel[self.rows,cur]
                length[(length==0)&(cur==first)]=i
            labels=np.where((fixed+length==N)&(fixed<=2),fixed,-1).astype(np.int8)
            for v in (0,1,11,101,1031,4861):
                typ=loop_type(self.words[u],self.words[v]); j={(9,):0,(1,8):1,(1,1,7):2}.get(typ,-1)
                assert j==labels[v]
            self.cache[u]=labels
        return self.cache[u]

    def matrices(self,k,sign):
        root=pow(GEN,(P-1)//18,P)
        basis=orbit_basis(self.rot,self.refl,pow(root,k,P),sign,P,18)
        d=len(basis)
        block=np.zeros((3,d,d),dtype=np.int64)
        ids=np.full(len(self.words),-1,dtype=np.int64)
        weights=np.zeros(len(ids),dtype=np.int64)
        for j,(_,col) in enumerate(basis):
            for v,w in col.items():
                assert ids[v]==-1
                ids[v]=j;weights[v]=w
        for i,(u,_) in enumerate(basis):
            labels=self.labels(u)
            valid=(ids>=0)&(labels>=0)
            np.add.at(block[:,i,:],(labels[valid],ids[valid]),weights[valid])
        return block%P


def certify(mats,prime=P,generator=GEN):
    A,B,C=mats
    a=(A+2*C)%prime; b=(B+3*C)%prime
    d=len(a); expected=d*(d-1)
    def char(t):
        return nmod_mat(((t*a+b)%prime).tolist(),prime).charpoly()
    small=Fourier(1<<d.bit_length(),prime,generator)
    chars=[char(pow(small.root,j,prime)) for j in range(small.size)]
    rows=np.array([[int(v) for v in h.coeffs()] for h in chars],dtype=np.int64)
    coeff=small.transform(rows,inverse=True)
    for i in range(d+1):
        assert not coeff[d-i+1:,i].any()
    large=Fourier(1<<expected.bit_length(),prime,generator)
    # Use the known degree bound on the characteristic coefficients, then
    # evaluate those short polynomials on the resultant grid in small batches.
    values=np.empty((large.size,d+1),dtype=np.int32)
    for lo in range(0,d+1,8):
        hi=min(d+1,lo+8)
        pad=np.zeros((large.size,hi-lo),dtype=np.int64)
        pad[:small.size,:]=coeff[:,lo:hi]
        values[:,lo:hi]=large.transform(pad).astype(np.int32)
    res=[]
    for row in values:
        h=nmod_poly(row.tolist(),prime)
        res.append(int(h.resultant(h.derivative())))
    disc_coeff=large.transform(np.array(res).reshape(-1,1),inverse=True)[:,0]
    disc=nmod_poly(disc_coeff.tolist(),prime)
    for t in (0,3,11):
        h=char(t)
        assert disc(t)==h.resultant(h.derivative())
    gcd=disc.gcd(disc.derivative()).degree()
    print(f'd={d} degree={disc.degree()} gcd={gcd} leading={int(disc.leading_coefficient())} '
          f'constant={int(disc(0))} sha256={sha256(disc_coeff[:expected+1].astype("<u4").tobytes()).hexdigest()}',flush=True)
    assert disc.degree()==expected and gcd==0


if __name__=='__main__':
    sectors=Sectors()
    for key in sys.argv[1:] or KEYS:
        print(f'sector {key}',flush=True)
        certify(sectors.matrices(*KEYS[key]))
