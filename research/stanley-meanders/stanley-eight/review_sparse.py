"""Independent squarefree-discriminant certificate for the signed (+,-) sector.

Parity permutations parameterize the matchings. The interpolation uses 871
negative integer arguments modulo an independently chosen prime.
"""
import numpy as np
from flint import nmod_mat, nmod_poly
from review_eight import model, support_basis


def indicator(shapes, raw, rows, columns, shape, p):
    wanted = shapes.index(shape)
    rowtypes = raw[rows]
    block = np.stack([(rowtypes[:,indices] == wanted) @ weights
                      for indices,weights in columns], axis=1)
    return block % p


def check(p):
    shapes,raw,rot,refl=model()
    rows,cols=support_basis(rot,refl,1,-1,1,p)
    A=indicator(shapes,raw,rows,cols,(8,),p)
    B=indicator(shapes,raw,rows,cols,(1,7),p)
    d=len(rows)
    assert d==30
    degree=d*(d-1)
    assert p>degree
    pts=[(-1-j)%p for j in range(degree+1)]
    vals=[]
    for t in pts:
        g=nmod_mat(((t*A+B)%p).tolist(),p).charpoly()
        vals.append(int(g.resultant(g.derivative())))
    # Newton interpolation, adding (value-P(t))/basis(t) times the current basis.
    x=nmod_poly([0,1],p)
    f=nmod_poly([],p)
    phi=nmod_poly([1],p)
    for t,v in zip(pts,vals):
        a=(v-int(f(t)))*pow(int(phi(t)),-1,p)%p
        f+=a*phi
        phi*=x-t
    assert f.degree()==degree
    gA=nmod_mat(A.tolist(),p).charpoly()
    assert int(f[degree])==int(gA.resultant(gA.derivative()))
    g0=nmod_mat(B.tolist(),p).charpoly()
    assert int(f(0))==int(g0.resultant(g0.derivative()))
    common=f.gcd(f.derivative()).degree()
    print(p,degree,common,'leading/constant',int(f[degree]),int(f(0)))
    return common


if __name__=='__main__':
    assert check(1009)==0
