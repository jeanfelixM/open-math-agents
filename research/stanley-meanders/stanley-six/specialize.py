"""Specialize five power sums, and reconstruct monic determinants over Z[t]."""
from fractions import Fraction
import json
from math import lcm, prod
from pathlib import Path
import sys

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def interpolate(values):
    """Newton interpolation on integer points 0,1,...,D."""
    D = len(values)-1
    result = [Fraction(0)]*(D+1)
    basis = [Fraction(1)]
    while values:
        for i, b in enumerate(basis):
            result[i] += b*values[0]
        degree = len(basis)
        basis = [((basis[i-1] if i else 0) - (degree-1)*(basis[i] if i<degree else 0))/degree
                 for i in range(degree+1)]
        values = [b-a for a,b in zip(values, values[1:])]
    assert all(v.denominator==1 for v in result)
    return [int(v) for v in result]


def get_poly(block, y):
    dim = len(block[0][2])
    D = 6*dim
    den = lcm(*(den for _, den, _ in block))
    coefficients = [[[0]*dim for _ in range(dim)] for _ in range(7)]
    for shape, divisor, matrix in block:
        factor = den//divisor*prod(y[i-2] for i in shape if i>1)
        coeff = coefficients[shape.count(1)]
        for i,row in enumerate(matrix):
            for j,value in enumerate(row):
                coeff[i][j] += value*factor
    values = []
    for t in range(D+1):
        M = [[sum(t**d * coef[i][j] for d,coef in enumerate(coefficients)) for j in range(dim)]
             for i in range(dim)]
        det = int(DomainMatrix.from_list(M, sp.ZZ).det())
        assert det%den**dim == 0
        values.append(det//den**dim)
    f = interpolate(values)
    assert len(f) == D+1 and f[-1] == 1
    return f


def main():
    base = Path(__file__).parent
    y = [int(arg) for arg in sys.argv[1:]] or [2,3,5,7,11]
    assert len(y) == 5
    blocks = json.loads((base/'blocks.json').read_text())
    polys = {}
    x = sp.symbols('x')
    for key, block in blocks.items():
        f = get_poly(block, y)
        polys[key] = f
        print(key, len(f)-1, 'factor degrees:', [(p.degree(),e) for p,e in sp.Poly.from_list(f[::-1],x,domain=sp.ZZ).factor_list()[1]], flush=True)
    (base/('specialization-'+'-'.join(map(str,y))+'.json')).write_text(json.dumps(polys))


if __name__ == '__main__':
    main()
