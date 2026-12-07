"""Certify Schur-positive factorization at order 5 of Stanley's meander matrix.

Requires SymPy. All linear algebra and polynomial arithmetic is exact.
Run `python check_lts_stanley_five.py` in an environment containing SymPy.
"""

from functools import lru_cache

import sympy as sp


@lru_cache(maxsize=None)
def matchings(size):
    if size == 0:
        return ((),)
    results = []
    for inner_size in range(size):
        partner = 2 * inner_size + 1
        for inside in matchings(inner_size):
            for outside in matchings(size - inner_size - 1):
                results.append(((0, partner),)
                               + tuple((a + 1, b + 1) for a, b in inside)
                               + tuple((a + partner + 1, b + partner + 1) for a, b in outside))
    return tuple(results)


def transform(matching, shift, direction):
    modulus = 2 * len(matching)
    return tuple(sorted(tuple(sorted(((direction*a+shift) % modulus,
                                      (direction*b+shift) % modulus))) for a, b in matching))


def cycle_type(upper, lower):
    """Half of each alternating loop's length, calculated directly from edges."""
    adjacency = [[] for _ in range(2 * len(upper))]
    for a, b in upper + lower:
        adjacency[a].append(b)
        adjacency[b].append(a)
    seen = set()
    lengths = []
    for root in range(len(adjacency)):
        if root in seen:
            continue
        stack = [root]
        start = len(seen)
        while stack:
            v = stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(adjacency[v])
        assert (len(seen) - start) % 2 == 0
        lengths.append((len(seen) - start) // 2)
    return tuple(sorted(lengths))


def verify_rabin(poly, prime):
    """Check x^(p^d)=x mod f and gcd(f,x^(p^(d/q))-x)=1 for each prime q|d."""
    x = poly.gens[0]
    f = sp.Poly(poly, x, modulus=prime)
    variable = sp.Poly(x, x, modulus=prime)
    degree = f.degree()
    test_exponents = {degree // q for q in sp.factorint(degree)}
    value = variable
    for step in range(1, degree + 1):
        exponent = prime
        base = value
        value = sp.Poly(1, x, modulus=prime)
        while exponent:
            if exponent % 2:
                value = (value * base) % f
            base = (base * base) % f
            exponent //= 2
        if step in test_exponents:
            assert sp.gcd(f, value - variable).degree() == 0
    assert value == variable


def main():
    match = matchings(5)
    rank = len(match)
    assert rank == 42
    rotation, reflection = sp.zeros(rank), sp.zeros(rank)
    for i, a in enumerate(match):
        rotation[match.index(transform(a, 1, 1)), i] = 1
        reflection[match.index(transform(a, 0, -1)), i] = 1
    identity = sp.eye(rank)
    assert rotation**10 == identity and reflection**2 == identity
    assert reflection * rotation * reflection == rotation.T

    types = [[cycle_type(a, b) for b in match] for a in match]
    masks = {shape: sp.Matrix([[int(t == shape) for t in row] for row in types])
             for shape in sorted(set(shape for row in types for shape in row))}
    for mask in masks.values():
        assert mask * rotation == rotation * mask
        assert mask * reflection == reflection * mask

    x = sp.symbols('x')
    substituted = (1, x, 2, 3, 5, 7)
    special_values = {shape: sp.prod(substituted[j] for j in shape) for shape in masks}
    primes = {(1, 1): 233, (2, -1): 41, (5, 1): 163, (10, 1): 47}
    basis_sizes = {}
    polynomials = {}
    for d in (1, 2, 5, 10):
        cp = sp.Poly(sp.cyclotomic_poly(d, x), x)
        annihilator = sum((c * rotation**k[0] for k, c in cp.terms()), sp.zeros(rank))
        for sign in (1, -1):
            basis = annihilator.col_join(reflection - sign*identity).nullspace()
            basis_sizes[d, sign] = len(basis)
            if (d, sign) not in primes:
                continue
            columns = sp.Matrix.hstack(*basis)
            rows = columns.T.rref()[1]
            invertible = columns[rows, :].inv()
            block = sp.zeros(len(basis))
            for shape, mask in masks.items():
                image = mask * columns
                coordinate = invertible * image[rows, :]
                assert image == columns * coordinate
                block += special_values[shape] * coordinate
            determinant = sp.Poly(block.to_DM().det().as_expr(), x, domain=sp.ZZ)
            assert determinant.is_monic and determinant.degree() == 5 * len(basis)
            prime = primes[d, sign]
            verify_rabin(determinant, prime)
            polynomials[d, sign] = determinant
            print(f'rotation order {d:2d}, reflection {sign:+d}, dimension {len(basis):2d}, '
                  f'degree {determinant.degree():2d}, irreducible modulo {prime}')
    assert basis_sizes == {(1, 1): 6, (1, -1): 0, (2, 1): 0, (2, -1): 4,
                           (5, 1): 10, (5, -1): 10, (10, 1): 6, (10, -1): 6}
    assert sum(basis_sizes.values()) == 42
    assert polynomials[1, 1] != polynomials[10, 1]
    for key in [(1, 1), (10, 1)]:
        p = polynomials[key]
        print(f'{key}, coefficient of x^27 = {p.nth(27)}')


if __name__ == '__main__':
    main()
