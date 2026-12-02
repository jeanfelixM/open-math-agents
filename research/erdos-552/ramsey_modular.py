"""Independently verify cyclotomic nonsquareness by quadratic nonresidues.

For each required order d, find a prime at which psi_d(q-1) is a nonresidue.
All modular computations are small, even for the 16,259-order scan.
"""

import argparse
from functools import lru_cache
from math import isqrt


def squarefree_divisors(n):
    # Produce (d/e, mu(e)) for squarefree divisors e of d=n.
    remaining = n
    factors = []
    test = 2
    while test * test <= remaining:
        if remaining % test == 0:
            factors.append(test)
            while remaining % test == 0:
                remaining //= test
        test = 3 if test == 2 else test + 2
    if remaining > 1:
        factors.append(remaining)
    terms = [(n, 1)]
    for prime in factors:
        terms += [(order // prime, -sign) for order, sign in terms]
    return terms


def primes():
    candidate = 3
    while True:
        if all(candidate % divisor for divisor in range(3, isqrt(candidate) + 1, 2)):
            yield candidate
        candidate += 2


def certify(degree):
    x = degree - 1
    size = degree * (degree - 1) + 3
    assert not any(isqrt(x - mu) ** 2 == x - mu for mu in range(-2, 3))
    unresolved = {s: squarefree_divisors(s) for s in range(5, size + 1) if s != 6}
    original_count = len(unresolved)
    for prime in primes():
        @lru_cache(maxsize=None)
        def fib_pair(index):
            # S_0=0, S_1=1, S_{t+2}=x S_{t+1}-S_t.
            if index == 0:
                return 0, 1
            u, v = fib_pair(index // 2)
            even = u * (2 * v - x * u) % prime
            odd = (v * v - u * u) % prime
            return (odd, (x * odd - even) % prime) if index % 2 else (even, odd)

        @lru_cache(maxsize=None)
        def order_product(order):
            # Product of psi_d(x) for all d>=3 dividing order.
            u, v = fib_pair(order // 2)
            return (u + v) % prime if order % 2 else u

        # A nonzero residue and its inverse have the same quadratic character.
        # Thus Möbius exponents +1 and -1 have identical signs here.
        for order, terms in list(unresolved.items()):
            residue = 1
            for divisor_order, _ in terms:
                residue = residue * order_product(divisor_order) % prime
            if pow(residue, (prime - 1) // 2, prime) == prime - 1:
                del unresolved[order]
        if not unresolved:
            print({"q": degree, "verified_orders": original_count,
                   "largest_prime_used": prime}, flush=True)
            return
        fib_pair.cache_clear()
        order_product.cache_clear()
        if prime >= 100000:
            raise RuntimeError(f"No certificate found for {len(unresolved)} orders")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("degrees", nargs="+", type=int)
    for q in parser.parse_args().degrees:
        certify(q)
