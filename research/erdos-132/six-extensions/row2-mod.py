"""Conservative projective modular upper bounds for fixed row-2 fibers."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
import json
from math import comb

from sympy import GF, QQ, Poly, Symbol
from sympy.polys.rings import ring

from fibers import read_poly
from projection import build, records


def mod_fraction(value, p):
    num, den = int(value.numerator), int(value.denominator)
    if den % p == 0:
        raise ArithmeticError("choose a prime avoiding the coefficient denominator")
    return num * pow(den, -1, p) % p


def choose_reduction(name):
    from sympy import nextprime
    h = read_poly(name).monic()
    coeff = h.all_coeffs()
    p = 1000
    while True:
        p = int(nextprime(p))
        if any(int(c.denominator) % p == 0 for c in coeff):
            continue
        reduced = [mod_fraction(c,p) for c in coeff]
        for r in range(1,(p+1)//2):
            value = slope = 0
            for c in reduced:
                slope, value = (slope*r*r+value) % p, (value*r*r+c) % p
            if value == 0 and slope:
                return p,r


def reduced_pin_bound(z, w, p):
    if not z or not w:
        return None
    phase = [pow(z,i,p)*pow(w,j,p) % p for i in range(3) for j in range(2)]
    if len(set(phase)) != 6:
        return None
    anchors = {(v,pow(v,-1,p)) for v in phase}
    old = {(a-x)*(b-y) % p for a,b in anchors for x,y in anchors if (a,b) != (x,y)}
    if len(old) != 7:
        return None
    # For arbitrary lifts of w only the original six circle sites may be
    # removed unconditionally. Other reduced circle sites are included.
    d,e = (1-w) % p,(1-pow(w,-1,p)) % p
    roots = {v*v % p:v for v in range(p//2+1)}
    coords = set()
    for a in old:
        for b in old:
            c = (b-a-d*e) % p
            k = roots.get((c*c-4*d*e*a) % p)
            if k is None:
                continue
            for h in {k,-k}:
                u = (c+h)*pow(2*e,-1,p) % p
                v = (c-e*u)*pow(d,-1,p) % p
                for i in range(3):
                    coords.add(((1+u)*pow(z,i,p) % p, (1+v)*pow(z,-i,p) % p))
    wild = 0
    counts = Counter()
    for x,y in coords - anchors - {(0,0)}:
        extra = {(x-a)*(y-b) % p for a,b in anchors} - old
        if not extra:
            wild += 1
        elif len(extra)==1:
            counts[extra.pop()] += 1
    return wild + max(counts.values(), default=0)


def extension_pin_bound(z, factor, seeds, ring_, T):
    q = ring_.from_dict({(len(factor)-1-i,):c for i,c in enumerate(factor)})
    def inv(v):
        x, _, unit = v.gcdex(q)
        assert unit == ring_.one
        return x % q
    phase = [(ring_(pow(z,i,ring_.domain.mod))*T**j) % q
             for i in range(3) for j in range(2)]
    if any(not a for a in phase) or len(set(phase)) != 6:
        return None
    anchors = [(a,inv(a)) for a in phase]
    def dist(p,r):
        return ((p[0]-r[0])*(p[1]-r[1])) % q
    old = list(dict.fromkeys(dist(a,b) for a,b in combinations(anchors,2)))
    if len(old) != 7 or ring_.zero in old:
        return None
    sites = set()
    for (i,j,k),(ia,ib,ic) in seeds:
        P,I = anchors[i]; Q,J = anchors[j]; R,K = anchors[k]
        a,b,c = old[ia],old[ib],old[ic]
        A,B,C,D = I-J,P-Q,I-K,P-R
        inverse = inv((A*D-B*C) % q)
        x = (((b-a)*D-(c-a)*B)*inverse) % q
        y = ((A*(c-a)-C*(b-a))*inverse) % q
        if dist((x,y),anchors[i]) == a:
            sites.add((x,y))
    wild = 0
    counts = Counter()
    old = set(old)
    for xy in sites - set(anchors) - {(ring_.zero,ring_.zero)}:
        extra = {dist(xy,anchor) for anchor in anchors} - old
        if not extra:
            wild += 1
        elif len(extra)==1:
            counts[extra.pop()] += 1
    return wild + max(counts.values(), default=0)


def run(name, prime, residue, limit=None, projection=None):
    # residue represents sqrt(z), so the projected phase z reduces to residue^2.
    h = read_poly(name).monic()
    s = Symbol("s")
    from sympy import isprime
    assert isprime(prime) and prime > 2 and residue % prime
    lifted = Poly(h.as_expr().subs(h.gens[0], s**2), s, domain=QQ)

    def at_root(f):
        return sum(mod_fraction(c, prime) * pow(residue, i, prime)
                   for (i,), c in f.terms()) % prime

    choices = [f.monic() for f, m in lifted.factor_list()[1] if at_root(f) == 0]
    assert len(choices) == 1 and at_root(choices[0].diff()) != 0
    g = choices[0]
    assert h.is_irreducible and h.degree() > 0
    # The chosen minimal polynomial represents a genuine square root of the
    # phase. For a real-unit embedding both square roots have absolute value 1.
    exact, u = ring("s", QQ)
    G = exact.from_dict({(i,): QQ.convert(c) for (i,), c in g.terms()})
    field, T = ring("t", GF(prime))
    inv_residue = pow(residue, -1, prime)
    _, _, _, _, _, taboo = build(2, True)

    @cache
    def exact_zero(f, sign, power, order, reciprocal):
        # coefficient of (W-sign*s^power)^order in f(W,s^(+/-2)).
        terms = {}
        flip = -1 if reciprocal else 1
        for (i, j), c in f.items():
            if i < order:
                continue
            k = 2 * flip * j + power * (i - order)
            terms[k] = terms.get(k, QQ.zero) + c * comb(i, order) * sign**(i-order)
        if not terms:
            return True
        base = min(terms)
        result = exact.from_dict({(k-base,): v for k,v in terms.items() if v})
        return not result % G

    def forbidden(reciprocal):
        # Every retained symbolic value W is proved to violate a true old
        # nonzero/distinct condition in the characteristic-zero fiber.
        bad = []
        seen = set()
        for sign in (-1, 1):
            for power in range(-9, 10):
                value = sign * pow(residue, power, prime) % prime
                if value in seen:
                    continue
                if any(exact_zero(f, sign, power, 0, reciprocal) for f in taboo):
                    bad.append((value, sign, power))
                    seen.add(value)
        return bad

    forbidden_values = {b: forbidden(b) for b in (False, True)}
    if any(not q for q in taboo):
        raise AssertionError("unexpected zero generic forbidden polynomial")

    @cache
    def scalar(c):
        return mod_fraction(c, prime)

    @cache
    def power_at(j, reciprocal):
        return pow(inv_residue if reciprocal else residue, 2*j, prime)

    @cache
    def necessary(f, reciprocal):
        if not f:
            return field.zero, True
        # Specializing at Z=s^2 for f(W,Z), and at Z=s^-2 for its conjugate.
        degree_bound = max(i for i,j in f)
        coeff = [0] * (degree_bound+1)
        for (i,j), v in f.items():
            coeff[i] += scalar(v) * power_at(j,reciprocal)
        coeff = [c % prime for c in coeff]
        while coeff and not coeff[-1]:
            coeff.pop()
        if not coeff:
            return field.zero, True
        # Each monic linear division is justified before reduction. If
        # exact special fiber degrees dropped, the coarse infinity test
        # merely leaves extra candidates.
        for value, sign, power in forbidden_values[reciprocal]:
            order = 0
            while len(coeff) > 1:
                # Synthetic division by the monic linear factor, including
                # its exact residue-field remainder in the final entry.
                carry = 0
                descending = []
                for a in reversed(coeff):
                    carry = (carry*value+a) % prime
                    descending.append(carry)
                if carry or not exact_zero(f, sign, power, order, reciprocal):
                    break
                coeff = list(reversed(descending[:-1]))
                degree_bound -= 1
                order += 1
        # Homogenized f(1/W,1/Z) in the reciprocal chart.
        poly = field.from_dict({(degree_bound-i if reciprocal else i,):c
                                for i,c in enumerate(coeff) if c})
        return poly, poly.degree() < degree_bound

    @cache
    def blocks(poly):
        if poly.degree() <= 0:
            return ()
        # factor_list in SymPy's ring interface delegates finite fields to
        # the ordinary univariate Poly implementation.
        v = Symbol("v")
        ff = Poly.from_dict({i:int(c) for i,c in poly.items()}, v, modulus=prime)
        return tuple(tuple(int(c) % prime for c in f.monic().all_coeffs())
                     for f,e in ff.factor_list()[1])

    groups = Counter()
    block_seeds = defaultdict(list)
    all_finite = []
    selected = None
    if projection:
        with open(projection,encoding="utf-8") as file:
            data = json.load(file)
        assert data["row"] == 2 and data.get("axis","z") == "z"
        keys = data["critical"]
        compact = "".join(name.split())
        key = next((raw for raw in keys if "".join(raw.split()) == compact),None)
        if key is None:
            ring_, _ = ring("w", QQ)
            canonical = str(ring_.from_dict({i:QQ.convert(c) for i,c in h.terms()}))
            key = canonical
        assert key in keys
        selected = {(tuple(a),tuple(b)) for a,b in keys[key]}
    universal = 0
    seeds = 0
    for seed, norm, gates, _, _, _ in records(2, True,selected):
        seeds += 1
        if limit and seeds > limit:
            seeds -= 1
            break
        f = field.zero
        accepts_inf = True
        for reciprocal in (False, True):
            if norm:
                item, inf = necessary(norm, reciprocal)
                f = f.gcd(item)
                accepts_inf &= inf
            for row in gates:
                if f.degree() == 0 and not accepts_inf:
                    break
                term = field.one
                infinity_term = False
                for entry in row:
                    poly, inf = necessary(entry, reciprocal)
                    infinity_term |= inf
                    if term:
                        term = term * poly
                        if f:
                            term %= f
                f = f.gcd(term)
                accepts_inf &= infinity_term
        if accepts_inf:
            groups["infinity"] += 1
        if not f:
            universal += 1
            all_finite.append(seed)
        else:
            for block in blocks(f):
                groups[block] += 1
                block_seeds[block].append(seed)
    finite_groups = {v: n + universal for v,n in groups.items() if v != "infinity"}
    top = sorted(finite_groups.items(), key=lambda pair:-pair[1])[:12]
    print("phase",name,"prime",prime,"sqrt residue",residue,"seeds",seeds,
          "universal finite",universal,"infinity",groups["infinity"])
    print("largest finite blocks",top)
    print("raw maximum",max([universal,groups["infinity"],*finite_groups.values()]))
    adjusted = dict(finite_groups)
    for block, count in finite_groups.items():
        if count >= 10:
            cap = extension_pin_bound(residue**2 % prime, block,
                                      block_seeds[block] + all_finite, field, T)
            if len(block)==2 and cap is not None:
                # The direct 7^2 double-circle intersections cover all
                # residues independent of the projected seed library.
                independent = reduced_pin_bound(residue**2 % prime,-block[1] % prime,prime)
                assert independent is not None and cap <= independent
            if cap is not None:
                adjusted[block] = min(count,cap)
    maximum = max([universal,groups["infinity"],*adjusted.values()])
    print("projective maximum with residue geometry",maximum,
          "unresolved",[(k,v) for k,v in adjusted.items() if v>=10])
    return maximum


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h", help="irreducible phase polynomial in w")
    parser.add_argument("prime", type=int, nargs="?")
    parser.add_argument("sqrt_residue", type=int, nargs="?")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--projection", help="optional row-2 projection certificate JSON")
    parser.add_argument("--require-at-most", type=int, help="verify the reported upper bound")
    args = parser.parse_args()
    if args.require_at_most is not None and args.limit:
        parser.error("a bound requires the complete seed set")
    if args.prime is None and args.sqrt_residue is None:
        args.prime, args.sqrt_residue = choose_reduction(args.h)
    elif args.prime is None or args.sqrt_residue is None:
        parser.error("supply both modular parameters, or neither")
    bound = run(args.h, args.prime, args.sqrt_residue, args.limit, args.projection)
    if args.require_at_most is not None:
        assert bound <= args.require_at_most, bound
