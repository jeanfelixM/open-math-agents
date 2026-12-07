"""Odd-order parity-plane Sylvester tests in the rational signed sectors at n=5,7.
Requires NumPy, SymPy, python-flint and the neighboring order-eight sources.
"""
from pathlib import Path
import sys
import numpy as np
from flint import nmod_mat

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stanley-eight'))
from three_shape import matchings, image, loop_type, orbit_basis, discriminate
from sympy import primitive_root


def test(n,p):
    g=int(primitive_root(p));words=matchings(n);idx={w:i for i,w in enumerate(words)}
    rot=[idx[image(w,1,1)] for w in words];ref=[idx[image(w,0,-1)] for w in words]
    def parity(u):
        v=[j//2 for j in u[::2]]
        return (-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])
    for r,s in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        basis=orbit_basis(rot,ref,r%p,s,p,2*n);d=len(basis)
        plus=[i for i,(u,_) in enumerate(basis) if parity(words[u])==1]
        minus=[i for i in range(d) if i not in plus];a,b=len(plus),len(minus)
        if a*b==0:continue
        labels={(n,):0,(1,n-1):1,(1,1,n-2):2}
        T=np.zeros((3,d,d),dtype=np.int64)
        for i,(u,_) in enumerate(basis):
            for j,(_,col) in enumerate(basis):
                for v,w in col.items():
                    shape=labels.get(loop_type(words[u],words[v]));
                    if shape is not None:T[shape,i,j]+=w
        A,B,C=T%p;weights=np.array([len(col) for _,col in basis])
        for mat in (A,B,C):assert np.array_equal((weights[:,None]*mat)%p,(mat.T*weights)%p)
        if (n,r,s)==(5,-1,-1):
            import sympy as sp
            x,y,z,w=sp.symbols('x y z w')
            ai,bi,ci=[sp.Matrix(np.where(mat<p//2,mat,mat-p)) for mat in (A,B,C)]
            linear=x*sp.eye(d)-y*ai-w*ci
            hp=linear.extract(plus,plus).det()
            hm=linear.extract(minus,minus).det()
            assert sp.expand(hp-(x+y)**2+5*w**2)==0
            assert sp.expand(hm-(x**2+6*x*y+4*y**2-w*x+12*w*y-11*w**2))==0
            f=sp.Poly((linear-z*bi).det(method='domain-ge'),z)
            assert sp.expand(f.nth(2)+5*(-9*w+3*x+14*y)*(-2*w+x+y))==0 and f.nth(4)==5
            numerator=sp.expand(f.as_expr().subs({y:1,x:-1-55*z**2/2,w:-11*z**2}))
            assert numerator.coeff(z,4)==sp.Rational(625,4)
        def restrict(h,idx):return h[np.ix_(idx,idx)]
        def syl(h):
            return (np.kron(restrict(h,plus),np.eye(b,dtype=np.int64))-np.kron(np.eye(a,dtype=np.int64),restrict(h,minus)))%p
        # This is the coordinate vector of the bilinear pairing under the
        # product metric diag(weights_plus) tensor diag(weights_minus).
        cross=B[np.ix_(plus,minus)]*np.array([pow(int(x),-1,p) for x in weights[minus]])[None,:]%p
        L=nmod_mat(syl(A).tolist(),p);L0=nmod_mat(syl(C).tolist(),p)
        if not L.det():
            print('inconclusive: choose another projection',n,r,s,flush=True);continue
        L1=L.inv();M=np.asarray((L1*L0).tolist(),dtype=np.int64)
        v=np.asarray((L1*nmod_mat(cross.reshape(-1,1).tolist(),p)).tolist(),dtype=np.int64).ravel()
        seq=np.empty((a*b,a*b),dtype=np.int64)
        assert a*b*p**2 < 2**63
        for j in range(a*b):seq[:,j]=v;v=(M@v)%p
        kry=nmod_mat(seq.tolist(),p); print(n,r,s,'grades',a,b,'Sylvester leading det',int(L.det()),'Krylov rank',kry.rank(),'of',a*b,flush=True)
        for ix in [plus,minus]:
            if len(ix)>1:
                try: print(' sign-curve discriminant degree',discriminate(restrict(A,ix),restrict(C,ix),p,g),flush=True)
                except AssertionError: print(' sign-curve discriminant test inconclusive',flush=True)


if __name__=='__main__':
    test(5,40961);test(7,86017)
