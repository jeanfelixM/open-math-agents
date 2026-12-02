"""Count possible pins in each one-parameter family of six-point line cores."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, gcd, isqrt, lcm

from core_spaces import generate, points


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def add(a,b):
    return trim((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
                for i in range(max(len(a),len(b))))


def neg(a):
    return tuple(-x for x in a)


def sub(a,b):
    return add(a,neg(b))


def mul(a,b):
    answer = [0]*max(0,len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            answer[i+j] += x*y
    return trim(answer)


def primitive(p):
    if not p:
        return ()
    g = gcd(*p) * (1 if p[-1]>0 else -1)
    return tuple(a//g for a in p)


@cache
def divisors(n):
    small = [d for d in range(1,isqrt(n)+1) if n%d==0]
    return set(small) | {n//d for d in small}


@cache
def factors(p):
    """All irreducible Q-factors, via the rational-root test up to degree three."""
    if len(p)<2:
        return frozenset()
    if len(p)==2:
        return frozenset([p])
    if p[0]==0:
        return factors(primitive(p[1:])) | {(0,1)}
    for den in divisors(abs(p[-1])):
        for num in divisors(abs(p[0])):
            if gcd(den,num)>1:
                continue
            for a in (num,-num):
                if sum(c*a**i*den**(len(p)-1-i) for i,c in enumerate(p)):
                    continue
                q = [0]*(len(p)-1)
                for i in range(len(p)-2,-1,-1):
                    top = p[i+1]+(a*q[i+1] if i+1<len(q) else 0)
                    assert top%den==0
                    q[i] = top//den
                return factors(primitive(trim(q))) | {(-a,den)}
    assert len(p)<=4
    return frozenset([p])


def family_report(anchors):
    old = set(sub(b,a) for a,b in combinations(anchors,2))
    collisions = set()
    for a,b in combinations(old,2):
        collisions |= factors(primitive(sub(a,b)))
    needed = 6 - 2*(8-len(old))
    assert needed>=4
    base = 0
    extra = Counter()
    for i,j in combinations(range(6),2):
        a,b = anchors[i],anchors[j]
        ab = sub(b,a)
        for u,v in product(old,repeat=2):
            # Nonzero height requires a strict triangle with side lengths ab,u,v.
            flat = [sub(ab,add(u,v)),sub(ab,sub(u,v)),sub(ab,sub(v,u))]
            if () in flat:
                continue
            flat_factors = {primitive(p) for p in flat if len(p)==2}
            # For an old match at c,d the following polynomial must vanish.
            # All coordinates and all old distances are linear polynomials.
            usq,vsq = mul(u,u),mul(v,v)
            always, sometimes = 2,Counter()
            for t,c in enumerate(anchors):
                if t in (i,j):
                    continue
                ac,bc = sub(c,a),sub(c,b)
                common = add(mul(ab,add(usq,mul(ac,bc))),mul(ac,sub(vsq,usq)))
                polynomials = [sub(common,mul(ab,mul(d,d))) for d in old]
                if () in polynomials:
                    always += 1
                else:
                    keys=set()
                    for poly in polynomials:
                        keys.update(factors(primitive(poly)))
                    sometimes.update(keys - collisions - flat_factors)
            if always>=needed:
                base += 1
            else:
                for key,count in sometimes.items():
                    if always+count>=needed:
                        extra[key]+=1
    return len(old), comb(needed,2), base, extra, collisions


def literal_family(shape):
    scale = lcm(*(x.denominator for p in shape for x in p))
    return tuple(trim(int(c*scale) for c in p) for p in shape)


def saturation_count(a, f):
    """Count four-old-hit positions at a specified irreducible parameter factor."""
    def residue(v):
        v=trim(v)
        while len(v)>=len(f):
            shift=len(v)-len(f)
            q=Fraction(v[-1],f[-1])
            v=sub(v,(0,)*shift+tuple(q*c for c in f))
        return v
    old={residue(mul(d,d)) for x,y in combinations(a,2) for d in (sub(y,x),)}
    pins=set()
    for i,j in combinations(range(6),2):
        # Two sites with the unique nonold length have midpoint abscissa x.
        x=residue(tuple(Fraction(v,2) for v in add(a[i],a[j])))
        squares=[residue(mul(sub(x,z),sub(x,z))) for z in a]
        h=next(k for k in range(6) if k not in (i,j))
        for label in old:
            y2=residue(sub(label,squares[h]))
            if not y2:
                continue
            palette=[residue(add(y2,z)) for z in squares]
            if len(set(palette)-old)==1 and sum(z in old for z in palette)==4:
                pins.add((x,y2))
    return len(pins)


if __name__ == '__main__':
    spaces,_ = generate(6,8)
    for b in sorted(spaces):
        shape = points(b,6)
        if len(shape[0])!=2:
            continue
        a = literal_family(shape)
        old,weight,base,extra,collisions=family_report(a)
        bad = sorted((base+v,key) for key,v in extra.items() if base+v>=6*weight)
        print(a,old,weight,base,max(extra.values(),default=0),bad,flush=True)
