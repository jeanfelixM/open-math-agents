"""Eliminate the parameters of an eight-distance five-point reflected core."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product

from sympy import Poly, QQ, sqrt, symbols, sympify


t, w = symbols("t w")
A = (0, 1, t, t+1, w)
O = (1, t-1, t, t+1, w, w-1, w-t, w-t-1)
OS = tuple(a*a for a in O)


@cache
def bifact(poly):
    return frozenset(q.monic() for q, _ in poly.factor_list()[1])


def poly(p):
    return Poly(p, w, t, domain=QQ)


def usable_rows():
    excluded = set()
    for a in O:
        excluded |= bifact(poly(a))
    for a,b in combinations(OS, 2):
        excluded |= bifact(poly(a-b))
    rows_by_seed = {}
    for i,j in product(range(8),repeat=2):
        v0, v1 = OS[i], OS[j]
        twice_x = 1+v0-v1
        h4 = poly(4*v0 - twice_x**2)
        if h4.is_zero:
            continue
        flat = bifact(h4)
        rows = []
        for z in A[2:]:
            differences = [poly(v0+z**2-z*twice_x - d) for d in OS]
            if any(p.is_zero for p in differences):
                continue
            row = set().union(*(bifact(p) for p in differences))-excluded-flat
            rows.append(frozenset(row))
        if all(rows):
            rows_by_seed[i,j]=tuple(rows)
    return rows_by_seed


@cache
def t_factors(f):
    p = Poly(f, t, domain=QQ)
    if p.is_zero:
        raise ValueError("Unexpected zero resultant")
    answer=set()
    for q,_ in p.factor_list()[1]:
        q=q.monic()
        shifted=Poly(q.as_expr().subs(t,t+1),t,domain=QQ)
        if min(shifted.all_coeffs())<0<max(shifted.all_coeffs()):
            answer.add(q)
    return frozenset(answer)


@cache
def projected(f,g):
    if f==g:
        return None
    if f.degree(w)==0:
        return t_factors(f.as_expr())
    if g.degree(w)==0:
        return t_factors(g.as_expr())
    return t_factors(f.resultant(g).as_expr())


def joined(a,b):
    if a is None:
        return b
    if b is None:
        return a
    return a & b


def critical(data):
    possibilities=defaultdict(set)
    for number,(seed,rows) in enumerate(data.items()):
        by_seed=set()
        for f,g,h in product(*rows):
            fg=projected(f,g)
            if fg is not None and not fg:
                continue
            two=joined(fg,projected(f,h))
            if two is not None and not two:
                continue
            three=joined(two,projected(g,h))
            assert three is not None
            by_seed.update(three)
        for q in by_seed:
            possibilities[q].add(seed)
    return possibilities


def remaining_at(value,seeds):
    domain = QQ if value.is_Rational else QQ.algebraic_field(sqrt(5))
    def at(expr):
        return Poly(sympify(expr).subs(t,value),w,domain=domain)
    squared=[at(v) for v in OS]
    taboo=set()
    for a,b in combinations(squared,2):
        if a==b:
            return {}
        taboo |= {f.monic() for f,_ in (a-b).factor_list()[1]}
    for p in squared:
        taboo |= {f.monic() for f,_ in p.factor_list()[1]}
    multiplicity=defaultdict(set)
    for i,j in seeds:
        v0,v1=squared[i],squared[j]
        twice_x=1+v0-v1
        h4=4*v0-twice_x**2
        if h4.is_zero:
            continue
        forbidden=taboo|{f.monic() for f,_ in h4.factor_list()[1]}
        root_poly=None
        for z in map(at,A[2:]):
            obs=v0+z**2-z*twice_x
            row=Poly(1,w,domain=domain)
            for d in squared:
                row *= obs-d
            root_poly=row if root_poly is None else root_poly.gcd(row)
        assert not root_poly.is_zero
        for f,_ in root_poly.factor_list()[1]:
            if f.monic() not in forbidden:
                multiplicity[f.monic()].add((i,j))
    return multiplicity


if __name__ == "__main__":
    data=usable_rows()
    print("seeds", len(data), "rows", Counter(len(v) for v in data.values()), flush=True)
    all_factors = set().union(*(r for rows in data.values() for r in rows))
    print("unique factors",len(all_factors),"degrees",Counter((p.degree(w),p.degree(t)) for p in all_factors),flush=True)
    curves=defaultdict(list)
    for seed,rows in data.items():
        if not rows:
            print("universal",seed)
        elif set.intersection(*(set(r) for r in rows)):
            for f in set.intersection(*(set(r) for r in rows)):
                curves[f].append(seed)
    print("curves", [(str(p.as_expr()),ss) for p,ss in curves.items()], flush=True)
    possibilities=critical(data)
    print("projected factors",len(possibilities),"counts",Counter(len(ss) for ss in possibilities.values()),flush=True)
    assert len(possibilities)==45
    assert max(len(ss) for ss in possibilities.values() if len(ss)<6)==4
    print("six-seed factors",[(str(q.as_expr()),len(ss)) for q,ss in possibilities.items() if len(ss)>=6],flush=True)
    for f,ss in possibilities.items():
        if len(ss)<6:
            continue
        if f.degree()==1:
            values=[-f.nth(0)/f.nth(1)]
        else:
            assert f.as_expr()==t**2-t-1
            values=[(1+sqrt(5))/2]
        for value in values:
            by_w=remaining_at(value,ss)
            print("specialization",value,[(str(q.as_expr()),len(s)) for q,s in by_w.items()],flush=True)
            assert all(len(s)<=1 for s in by_w.values())
