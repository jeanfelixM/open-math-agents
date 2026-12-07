"""Replay the saved order-seven certificates using complete modular factorizations."""
import json
from pathlib import Path

import sympy as sp

from certify_cyclotomic import coefficients, orbit_lists, template
from certify_seven import PVALS, action, basis, get_polynomial, loop_type


def check_degrees(coeffs, p, expected):
    x = sp.Symbol('x')
    polynomial = sp.Poly.from_list(coeffs[::-1], x, modulus=p)
    lead, factors = polynomial.factor_list()
    assert lead == 1 and all(exponent == 1 for _, exponent in factors)
    degrees = sorted(factor.degree() for factor,_ in factors)
    assert degrees == sorted(expected)
    achievable = {0}
    for degree in degrees:
        achievable = achievable.union(degree + old for old in achievable)
    return achievable


def main():
    folder = Path(__file__).parent
    signed = json.loads((folder/'seven-certificates.json').read_text())['blocks']
    complex_blocks = json.loads((folder/'cyclotomic-certificates.json').read_text())
    words, rotation, reflection = action()
    for i,word in enumerate(words):
        for j in range(i+1):
            target = loop_type(word,words[j])
            assert target == loop_type(words[rotation[i]],words[rotation[j]])
            assert target == loop_type(words[reflection[i]],words[reflection[j]])
    for r in (1,-1):
        for s in (1,-1):
            info = signed[str((r,s))]
            coeffs = get_polynomial(words,basis(rotation,reflection,r,s),PVALS)
            assert coeffs == info['specialized_low_first']
            possible = set(range(1, (len(coeffs)-1)//2+1))
            for p, signature in info['prime_signatures'].items():
                possible.intersection_update(check_degrees(coeffs,int(p),signature))
            assert not possible
            print(f'Signed ({r},{s}): integer polynomial and modular factors agree',flush=True)
    for d, info in complex_blocks.items():
        d = int(d)
        matrix = template(words, orbit_lists(rotation),d)
        expected_degree = 7*info['dimension']
        possible = set(range(1,expected_degree//2+1))
        for p,(root, signature) in info['proper_degree_exclusions'].items():
            coeffs = coefficients(matrix,d,int(p),root)
            assert len(coeffs) == expected_degree+1
            possible.intersection_update(check_degrees(coeffs,int(p),signature))
        assert not possible
        p,root,k,distinguishing = info['conjugate_distinction']
        entries = [coefficients(matrix, d, p, pow(root,e,p))[k]
                   for e in range(1,d//2+1) if sp.gcd(e,d) == 1]
        assert entries == distinguishing and len(set(entries)) == 3
        print(f'Order {d}: all modular factors and three conjugates agree',flush=True)


if __name__ == '__main__':
    main()
