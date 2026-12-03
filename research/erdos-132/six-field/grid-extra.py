"""Find affine arrays that could add at most two labels to an irrational 3 x 3 grid."""
from fractions import Fraction
from itertools import combinations, product
from collections import Counter

import sympy as sp

SITES = tuple(product(range(3), repeat=2))


def orientations(points):
    (x, y), (a, b), (c, d) = points
    return (a - x) * (d - y) - (b - y) * (c - x)


def candidates(form, budget):
    values = tuple(form(*site) for site in SITES)
    old = set(form(i - j, k - l) for i, k in SITES for j, l in SITES) - {(0, 0)}
    results = set()
    for tri in combinations(range(9), 3):
        anchors = [SITES[i] for i in tri]
        det = orientations(anchors)
        if not det:
            continue
        weights = []
        for s in SITES:
            weights.append(tuple(orientations(anchors[:j] + [s] + anchors[j + 1:])
                                 for j in range(3)))
        scaled_old = {(x * det, y * det) for x, y in old}
        choices = [[(x - values[t][0], y - values[t][1]) for x, y in old]
                   for t in tri]
        for triples in product(*choices):
            unknown = set()
            pattern = []
            for (p, q), (a, b, c) in zip(values, weights):
                (x, y), (u, v), (k, l) = triples
                label = (det*p + a*x + b*u + c*k, det*q + a*y + b*v + c*l)
                if label not in scaled_old:
                    unknown.add(label)
                    if len(unknown) > budget:
                        break
                pattern.append(label)
            else:
                results.add(tuple((Fraction(x, det), Fraction(y, det)) for x, y in pattern))
        # A circumcircle triple fixes the affine part up to a common constant.
        # Set its temporary squared distance to zero, then force an old hit.
        relative = []
        for (p, q), weight in zip(values, weights):
            relative.append(tuple(det * v - sum(a*values[t][k] for a,t in zip(weight,tri))
                                  for k,v in enumerate((p,q))))
        for rx, ry in relative:
            for ox, oy in scaled_old:
                pattern = tuple((x+ox-rx, y+oy-ry) for x,y in relative)
                if len(set(pattern)-scaled_old) <= budget:
                    results.add(tuple((Fraction(x,det),Fraction(y,det)) for x,y in pattern))
    return sorted(results), old


def check_family(name, form, budget, expected_arrays, exterior_sites):
    t = sp.Symbol("t")
    patterns, old = candidates(form, budget)
    existing = {tuple(form(i-x, j-y) for i, j in SITES) for x, y in SITES}
    assert len(patterns) == expected_arrays
    assert existing.intersection(patterns) == (existing if budget else set())
    assert len(old) + budget == 10
    print(name, "patterns", len(patterns), "grid arrays", len(existing.intersection(patterns)))
    print(Counter(len(set(pattern)-old) for pattern in patterns))
    def expression(pair):
        return pair[0] + t * pair[1]
    A,C = expression(form(1,0)), expression(form(0,1))
    B = (expression(form(1,1))-A-C)/2
    all_parameters = set()
    exceptional = Counter()
    for arr in patterns:
        if arr in existing:
            continue
        c = expression(arr[0])
        a = (c + expression(form(1,0)) - expression(arr[3])) / 2
        b = (c + expression(form(0,1)) - expression(arr[1])) / 2
        polynomial = (A*C-B*B)*c - C*a*a + 2*B*a*b - A*b*b
        f = sp.Poly(polynomial,t,domain=sp.QQ)
        if not f:
            all_parameters.add((a.expand(),b.expand()))
        else:
            for factor,_ in f.factor_list()[1]:
                if factor.degree()>1:
                    exceptional[str(factor.monic().as_expr())]+=1
    desired = {((A*i+B*j).expand(), (B*i+C*j).expand()) for i,j in exterior_sites}
    assert all_parameters == desired
    assert not exceptional
    print("exterior sites in grid coordinates", exterior_sites)
    print("nonlinear factors", sorted(exceptional.items()))


if __name__ == "__main__":
    check_family("rectangle", lambda i, j: (i*i, j*j), 2, 51,
                 [(-1,1),(3,1),(1,-1),(1,3)])
    check_family("rhombus", lambda i, j: (i*i+j*j, 2*i*j), 2, 23, [])
    check_family("half shear", lambda i, j: (i*i+i*j, j*j), 1, 11,
                 [(-1,2),(3,0)])
    check_family("quarter shear", lambda i, j: (2*i*i+i*j, j*j), 0, 0, [])
