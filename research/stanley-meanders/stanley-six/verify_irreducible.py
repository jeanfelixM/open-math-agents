"""Certify irreducibility over Q via intersections of modular factor degrees."""
import json
from pathlib import Path

import sympy as sp
from sympy.polys.galoistools import gf_diff, gf_gcd, gf_quo, gf_pow_mod, gf_sub


def degree_signature(coefficients, prime):
    """Degrees, with repetitions, of the irreducible factors over F_p."""
    domain = sp.ZZ
    f = [x % prime for x in reversed(coefficients)]
    if len(gf_gcd(f,gf_diff(f,prime,domain),prime,domain)) != 1:
        return None
    x = [1,0]
    h = x
    degrees = []
    d = 1
    while 2*d <= len(f)-1:
        h = gf_pow_mod(h,prime,f,prime,domain)
        g = gf_gcd(f,gf_sub(h,x,prime,domain),prime,domain)
        k = len(g)-1
        assert k%d == 0
        if k:
            degrees += [d]*(k//d)
            f = gf_quo(f,g,prime,domain)
        d += 1
    if len(f)>1:
        degrees.append(len(f)-1)
    assert sum(degrees) == len(coefficients)-1
    return degrees


def allowed_degrees(signature):
    sizes = {0}
    for k in signature:
        sizes |= {s+k for s in sizes}
    return sizes


def main():
    base = Path(__file__).parent
    polys = json.loads((base/'specialization-2-3-5-7-11.json').read_text())
    assert len(set(map(tuple,polys.values()))) == len(polys)
    out = {}
    for key, f in polys.items():
        D = len(f)-1
        candidates = set(range(1,D//2+1))
        proof = {}
        for prime in sp.primerange(2,1000):
            signature = degree_signature(f,prime)
            if signature is None:
                continue
            allowed = candidates & allowed_degrees(signature)
            if allowed != candidates:
                proof[prime] = signature
                candidates = allowed
            if not candidates:
                break
        assert not candidates
        out[key] = proof
        print(key, f'degree {D}', proof, flush=True)
    (base/'certificates.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__ == '__main__':
    main()
