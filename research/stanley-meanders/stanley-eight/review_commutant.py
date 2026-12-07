"""Direct Kronecker rank check on the two signed order-eight spaces of dimension 30."""
import numpy as np
from flint import nmod_mat

from review_eight import coefficients, model, support_basis

P = 65537


def matrix(shapes, raw, basis, values):
    mats = coefficients(shapes, raw, basis, values[1:], P)
    ans = np.zeros_like(mats[0])
    for m in reversed(mats):
        ans = (ans*values[0]+m)%P
    return ans


def main():
    shapes,raw,rot,refl=model()
    for r,s in ((1,-1),(-1,1)):
        basis=support_basis(rot,refl,1 if r==1 else 2,s,r%P,P)
        d=len(basis[0])
        assert d==30
        eye=np.eye(d,dtype=np.int64)
        constraints=[]
        for values in ((2,3,5,7,11,13,17,19),(3,5,7,11,13,17,19,23)):
            m=matrix(shapes,raw,basis,values)
            constraints.append((np.kron(eye,m)-np.kron(m.T,eye))%P)
        system=np.concatenate(constraints)
        rank=nmod_mat(system.tolist(),P).rank()
        assert rank==d*d-1
        print(f'R={r}, J={s}: rank of direct {2*d*d}x{d*d} system is {rank}')


if __name__=='__main__':
    main()
