"""Independent finite-field spot checks of the hook divisor and its quartic discriminant."""
from math import prod

import sympy as sp
from flint import nmod_mat

from review_eight import model


def main():
    z, t = sp.symbols("z t")
    a = 2 + z
    b = 2 + (3 + 2 * sp.sqrt(2)) * z
    c = 2 + (3 - 2 * sp.sqrt(2)) * z
    quartic = 14*z**4 + 96*z**3 + 213*z**2 + 156*z + 36
    elimination = (2*a**2 + 2*a*(b+c) + b*c - 4)**2 - (b**2-4)*(c**2-4)
    assert sp.expand(elimination) == 16*quartic
    assert sp.discriminant(quartic,z) == -29735424
    octic = sp.Poly(sp.cancel(t**4 * quartic.subs(z,(1+t)**2/t)),t)
    assert octic.set_modulus(19).is_irreducible
    print("Predicted divisor:", octic.as_expr(), flush=True)

    shapes, types, _, _ = model()
    import numpy as np
    for p, roots in [(157, (7,45)), (163,(76,148))]:
        for x in (*roots,2):
            weights = np.array([prod(1-(-x)**k for k in s)*pow(1+x,-1,p)%p for s in shapes])
            matrix = nmod_mat(weights[types].tolist(), p)
            rank = matrix.rank()
            print(f"p={p}, t={x}: rank(K_8)={rank} of 1430", flush=True)
            if (p,x)==(157,7):
                # K is symmetric. Nondegeneracy of its derivative on its kernel
                # gives an exact vanishing order at this root over the prime field.
                kernel, nullity = matrix.nullspace()
                assert nullity == 16
                basis = nmod_mat([[int(kernel[i,j]) for j in range(nullity)]
                                  for i in range(matrix.nrows())],p)
                polynomials = [sp.Poly(sp.cancel(prod(1-(-t)**k for k in s)/(1+t)), t)
                               for s in shapes]
                slopes = np.array([int(f.diff().eval(x))%p for f in polynomials])
                tangent = nmod_mat(slopes[types].tolist(), p)
                residue = int((basis.transpose()*tangent*basis).det())
                print(f"Kernel derivative determinant = {residue} modulo {p}",flush=True)
                assert residue and octic.diff().eval(x)%p
            if x in roots:
                assert octic.eval(x)%p == 0 and rank < 1430
            else:
                assert octic.eval(x)%p and rank == 1430


if __name__ == "__main__":
    main()
