"""Verify shared extra palettes on all real five-collinear six-length shapes."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product

from sympy import QQ
from sympy.polys.fields import field

from one_parameter import subspaces
from line_cores import matching_pins
from six_sites import extra_palettes


K,T = field("T", QQ)
Z=K.zero


@cache
def polynomial(terms):
    return K.ring.from_dict(dict(terms))


def canonical_poly(p):
    # SymPy's low-level ring objects cache the hash of a mutable dictionary.
    # Intern equal polynomials by their immutable coefficient lists before sets.
    return polynomial(tuple(sorted(p.items())))


@cache
def fraction(num,den):
    return K.raw_new(polynomial(num),polynomial(den))


def canonical(z):
    scale=z.denom.LC
    return fraction(tuple(sorted((m,c/scale) for m,c in z.numer.items())),
                    tuple(sorted((m,c/scale) for m,c in z.denom.items())))


@cache
def zero_factors(value):
    """Positive-real-root candidates for a nonzero rational function's numerator."""
    assert value
    result=set()
    for f,_ in value.numer.factor_list()[1]:
        weights=[z for _,z in f.terms()]
        if min(weights)<0<max(weights):
            result.add(canonical_poly(f.monic()))
    return frozenset(result)


@cache
def invmod(den,f):
    q,_,g=den.gcdex(f)
    if g.degree():
        return None
    return q


@cache
def residue(z,f):
    inv=invmod(z.denom,f)
    if inv is None:
        return None
    return canonical_poly((inv*z.numer).rem(f))


def build_seeds(A,O):
    result=set()
    # At least two old hits.
    for a,b in combinations(A,2):
        for u,v in product(O,repeat=2):
            x=(u-v+b*b-a*a)/(2*(b-a))
            y2=u-(x-a)**2
            if y2:
                result.add((canonical(x),canonical(y2)))
    # Only one old hit forces repetitions among the other four lengths.
    for a,b in combinations(A,2):
        x=(a+b)/2
        for c,d in product(A,O):
            y2=d-(x-c)**2
            if y2:
                result.add((canonical(x),canonical(y2)))
    return result


def allowed(old,pins, f=None):
    """Return all compatible extra palettes and projected positions (ignoring signs)."""
    projected={}
    for (x,y2), values in pins:
        if f is not None:
            x,y2=residue(x,f),residue(y2,f)
            if x is None or y2 is None or not y2:
                continue
            values=frozenset(residue(a,f) for a in values)
        if None in values:
            continue
        extra=values-old
        if len(extra)<=2:
            projected[x,y2]=extra
    complete=extra_palettes(projected,2)
    counts=sorted(((sum(v<=palette for v in projected.values()),palette) for palette in complete),key=lambda p:p[0],reverse=True)
    return counts,projected


def analyze(raw):
    A=tuple(sum((c*T**i for i,c in enumerate(p)),Z) for p in raw)
    O=frozenset(canonical((b-a)**2) for a,b in combinations(A,2))
    assert len(O)==6
    excluded=set().union(*(zero_factors(a-b) for a,b in combinations(O,2)))
    excluded|=set().union(*(zero_factors(a-b) for a,b in combinations(A,2)))
    generic={}
    extra_roots=defaultdict(dict)
    for key in build_seeds(A,O):
        x,y2=key
        values=frozenset(canonical((x-a)**2+y2) for a in A)
        extra=values-O
        if len(extra)<=2:
            generic[key]=values
            continue
        events=Counter()
        for a,b in list(product(extra,O))+list(combinations(extra,2)):
            events.update(zero_factors(a-b))
        for f,num in events.items():
            if f in excluded or num<len(extra)-2:
                continue
            old=frozenset(residue(a,f) for a in O)
            vs=frozenset(residue(a,f) for a in values)
            if None not in vs and len(vs-old)<=2:
                extra_roots[f][key]=values
    # A generic pair of labels can become equal only at a numerator root.
    base_labels=set().union(*generic.values(),O)
    exceptional=set(extra_roots)
    for a,b in combinations(base_labels,2):
        exceptional.update(zero_factors(a-b))
    exceptional-=excluded
    gen_count,_=allowed(O,generic.items())
    generic_max=gen_count[0][0]
    assert generic_max<=1
    hist=Counter()
    for f in exceptional:
        old=frozenset(residue(a,f) for a in O)
        if len(old)!=6:
            continue
        z=generic|extra_roots[f]
        counts,_=allowed(old,z.items(),f)
        value=counts[0][0]
        hist[value]+=1
        assert value<=3,(raw,f,value)
    print("generic positions",len(generic),"generic shared maximum",generic_max,
          "exceptional factors",len(exceptional),"shared position counts",sorted(hist.items()),flush=True)


def isolated_shape(sites):
    O,pins=matching_pins(sites)
    if len(O)!=6:
        return
    for a,b in combinations(sites,2):
        x=Fraction(a+b,2)
        for c,d in product(sites,O):
            y2=d-(x-c)**2
            extra=frozenset((x-h)**2+y2 for h in sites)-O
            if y2>0 and len(extra)<=2:
                pins[x,y2]=extra
    cap=2*max(sum(v<=s for v in pins.values()) for s in extra_palettes(pins,2))
    print("isolated",sites,"off-line bound",cap)
    assert cap<=4


if __name__=="__main__":
    lines,isolated,higher=subspaces(6)
    assert not higher and len(lines)==6
    for idx,raw in enumerate(lines):
        print("family",idx,raw,flush=True)
        analyze(raw)
    for s in isolated:
        isolated_shape(s)
