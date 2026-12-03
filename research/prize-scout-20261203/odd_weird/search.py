"""Exhaust the excess-six equation for a family with ten distinct prime divisors.

Run `python -B search.py` to print the reproducible JSON receipt. The optional
`--check receipt.json` compares the recomputed result with the supplied receipt.
Only the Python standard library is needed.

Take n = 3^a m p q, where a>=1, m is a product of six distinct primes
from POOL and one prime from LARGE, and 7<=p<q are primes coprime to 3m.
Write S=sigma(m), T=3^a,
h=mT, s=sigma(h)=S(3T-1)/2, d=2h-s. We seek sigma(n)-2n=6.
The excess is s(p+1)-(dp-s)q. Every solution has d>0 and dp-s>0,
since s(p+1)>6. The signed factorization

    (dp-s)(dq-s) = 2hs-6d

then bounds p by (s+sqrt(2hs-6d))/d. Alternatively, when U=4m-3S>0,
abundance and q>=p imply 4mp^2 < 3S(p+1)^2, so that
p <= floor((3S+sqrt(12mS))/U), uniformly in a.

For each fixed p put B=S(p+1), A=4mp-3B. Multiplicativity gives

    q=(3BT-B-12)/(AT+B),   AT+B=2(dp-s)>0.

Thus AT+B divides D=3B^2+A(B+12)=4mp(B+12)-36B>0.
If A>0 this bounds T by (D-B)/A. If A<0 positivity bounds
T by (B-1)/(-A). A=0 is impossible since v2(4mp)=2 and 8 divides S.
When U<0, d>0 bounds T by (S-1)/(-U); U=0 is excluded similarly.
The first implementation enumerates T. The independent pass for U>0,A>0
instead enumerates q, since 0<q<3B/A, and tests whether the resulting T
is a positive power of three. For remaining finite branches it solves the
original linear equation directly. A gcd(m,S) divisor must divide 6.

With odd n coprime to 5, distinct divisors cannot sum to 6: the only
possible distinct odd summands would be 1 and 5. Taking complements
among proper divisors therefore turns any solution into an odd weird number.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path


POOL = (13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
LARGE = (1_000_000_007, 1_000_000_009, 2_147_483_647)
FRONTIER = 10**28


@lru_cache(maxsize=100_000)
def prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % t for t in range(3, isqrt(n) + 1, 2))


def small_primes(upper, m):
    return (p for p in range(7, upper + 1, 2) if m % p and prime(p))


def powers_of_three(bound):
    a, t = 1, 3
    while t <= bound:
        yield a, t
        a, t = a + 1, 3 * t


def three_exponent(t):
    a = 0
    while t > 1 and t % 3 == 0:
        a, t = a + 1, t // 3
    return a if t == 1 and a > 0 else None


def direct_hit(m, sigma, a, t, p):
    h, s = m * t, sigma * (3 * t - 1) // 2
    denominator = 2 * h * p - s * (p + 1)
    if denominator <= 0:
        return None
    q, remainder = divmod(s * (p + 1) - 6, denominator)
    if remainder == 0 and q > p and m % q and prime(q):
        return (m, a, p, q)
    return None


def run():
    stats = Counter()
    witnesses, independent = set(), set()
    bracketed_integers = set()
    closest = closest_abundant = None
    assert all(prime(r) for r in POOL + LARGE)
    kernels = (small + (large,) for small in combinations(POOL, 6) for large in LARGE)
    for factors in kernels:
        m = prod(factors)
        sigma = prod(r + 1 for r in factors)
        stats["squarefree_kernels"] += 1
        if 6 % gcd(m, sigma):
            stats["kernels_eliminated_by_gcd"] += 1
            continue
        u = 4 * m - 3 * sigma
        assert u != 0
        if u < 0:
            stats["kernels_with_negative_U"] += 1
            finite = list(powers_of_three((sigma - 1) // (-u)))
            upper = 0
            for a, t in finite:
                h, s = m * t, sigma * (3 * t - 1) // 2
                d = 2 * h - s
                # Exact smaller signed-factor bound; q>=p.
                bound = (s + isqrt(2 * h * s - 6 * d)) // d
                upper = max(upper, bound)
                for p in small_primes(bound, m):
                    hit = direct_hit(m, sigma, a, t, p)
                    if hit:
                        independent.add(hit)
        else:
            stats["kernels_with_positive_U"] += 1
            upper = (3 * sigma + isqrt(12 * m * sigma)) // u

        for p in small_primes(upper, m):
            stats["kernel_prime_pairs"] += 1
            b = sigma * (p + 1)
            slope = 4 * m * p - 3 * b
            determinant = 3 * b * b + slope * (b + 12)
            assert slope and determinant > 0
            cap = ((determinant - b) // slope if slope > 0
                   else (b - 1) // (-slope))
            if u < 0:
                cap = min(cap, (sigma - 1) // (-u))

            if u > 0:
                if slope > 0:
                    for q in range(p + 2, (3 * b - 1) // slope + 1, 2):
                        t, rem = divmod(b * (q + 1) + 12, 3 * b - slope * q)
                        if rem == 0 and m % q and prime(q):
                            a = three_exponent(t)
                            if a is not None:
                                independent.add((m, a, p, q))
                else:
                    for a, t in powers_of_three((b - 1) // (-slope)):
                        hit = direct_hit(m, sigma, a, t, p)
                        if hit:
                            independent.add(hit)

            for a, t in powers_of_three(cap):
                stats["exponent_trials"] += 1
                numerator = 3 * b * t - b - 12
                denominator = slope * t + b
                assert denominator > 0
                q, remainder = divmod(numerator, denominator)
                assert (determinant % denominator == 0 or remainder != 0)
                if q < p:
                    continue
                stats["trials_with_real_q_at_least_p"] += 1
                if remainder == 0 and q > p:
                    stats["integral_distinct_upper_factors"] += 1
                    if m % q and prime(q):
                        witnesses.add((m, a, p, q))
                # Test actual prime tuples bracketing the rationally required q.
                # Counts are tuples (m,a,p,q), and can count an integer twice
                # if its prime factors allow two different choices of kernel m.
                h, s = m * t, sigma * (3 * t - 1) // 2
                for near in (q, q + 1) if remainder else (q,):
                    n = h * p * near
                    if near <= p or n <= FRONTIER or m % near == 0 or not prime(near):
                        continue
                    excess = s * (p + 1) * (near + 1) - 2 * n
                    assert 2 * (excess - 6) == numerator - denominator * near
                    stats["legal_bracketing_prime_tuples_above_10_to_28"] += 1
                    bracketed_integers.add(n)
                    if excess > 6:
                        stats["above_frontier_brackets_excess_above_6"] += 1
                    elif excess < 6:
                        stats["above_frontier_brackets_excess_below_6"] += 1
                    record = (abs(excess - 6), n, factors, a, p, near, excess)
                    if closest is None or record < closest:
                        closest = record
                    if excess > 0 and (closest_abundant is None or record < closest_abundant):
                        closest_abundant = record

    assert witnesses == independent
    for m, a, p, q in witnesses:
        sigma = prod(r + 1 for r in POOL + LARGE if m % r == 0)
        assert direct_hit(m, sigma, a, 3**a, p) == (m, a, p, q)
    assert closest is not None and closest_abundant is not None

    def unpack(record):
        err, n, factors, a, p, q, excess = record
        return {
            "n": n, "a": a, "kernel_primes": list(factors), "p": p, "q": q,
            "excess": excess, "absolute_difference_from_6": err,
        }

    return {
        "target": "Erdos470.erdos_470.parts.i",
        "family": "n=3^a*m*p*q, a>=1, m a product of six distinct pool primes and one large-pool prime, p<q primes >=7 coprime to 3m",
        "pool": list(POOL),
        "large_pool": list(LARGE),
        "equation": "sigma(n)-2*n=6",
        "counts": dict(sorted(stats.items())),
        "integral_distinct_upper_factors": stats["integral_distinct_upper_factors"],
        "excess_six_witness_tuples": [list(x) for x in sorted(witnesses)],
        "independent_solution_set_agrees": True,
        "distinct_bracketed_integers_above_frontier": len(bracketed_integers),
        "smallest_bracketed_integer_above_frontier": min(bracketed_integers),
        "largest_bracketed_integer_above_frontier": max(bracketed_integers),
        "closest_above_frontier_bracketing_prime_tuple": unpack(closest),
        "closest_abundant_above_frontier_bracketing_prime_tuple": unpack(closest_abundant),
        "scope": "Complete for the stated family and excess six. Bracket counts are tuples, not a contiguous integer search.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = run()
    if args.check is not None:
        if json.loads(args.check.read_text(encoding="utf-8-sig")) != result:
            raise SystemExit("Receipt differs")
        print("Receipt reproduced")
    else:
        print(json.dumps(result, indent=2))
