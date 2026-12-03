"""Eliminate two complete six-direction cross-distance spectra over Q."""
from functools import cache
from itertools import product
from sympy import Poly, QQ, factor_list, resultant, symbols


u,v = symbols("u v")
signs = (-1,0,1)
old = (3,9,12)
values = (*old, *(3+u*u+3*a*u for a in signs), *(3+v*v+3*b*v for b in signs))


@cache
def projected(f,g):
    p = Poly(resultant(f,g,v),u,domain=QQ)
    if p.is_zero:
        return None
    return {h.monic().as_expr() for h,m in p.factor_list()[1]}


def candidates():
    out = set()
    components = {q for a,b in product(signs,repeat=2)
                  for q,m in factor_list(u*u-v*v+3*a*u-3*b*v)[1]}
    for q in sorted(components,key=str):
        if q in (u-v,u+v):
            continue
        restriction = None
        required = [u*u+v*v+k*u*v for k in (-2,-1,1,2)]
        # At least four of the seven pins occupy the u-ring after relabelling.
        required.extend([u*u,3*u*u,4*u*u])
        for value in required:
            tests = [projected(q,value-x) for x in values]
            if any(f is None for f in tests):
                continue
            possible = set.union(*tests)
            restriction = possible if restriction is None else restriction & possible
        assert restriction is not None, q
        out.update(restriction)
    return sorted(out,key=str)


if __name__=="__main__":
    factors = candidates()
    assert set(factors)=={u-1,u+1}
    print("Necessary projection factors:",factors)
