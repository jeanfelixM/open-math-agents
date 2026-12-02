"""Extend the computational search for Erdos 647 over one specified interval."""
import argparse
import gzip
import hashlib
import json
from math import gcd, isqrt
from pathlib import Path
from time import perf_counter


BASE = 360360
START = 10**22
SHIFTS = range(1, 97)
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def primes_to(limit):
    return [p for p in range(2, limit + 1)
            if all(p % j for j in range(2, isqrt(p) + 1))]


def divisors(x):
    small = [d for d in range(1, isqrt(x) + 1) if x % d == 0]
    return small + [x // d for d in reversed(small) if d*d != x]


def base_reduction():
    # Each marked residue has d | n-k with k+2 < 2*tau(d).
    dead = bytearray(BASE)
    for d in divisors(BASE):
        bound = 2*len(divisors(d))
        for k in range(1, bound - 2):
            start = k % d
            dead[start::d] = b'\x01' * ((BASE - 1 - start) // d + 1)
    assert [r for r in range(BASE) if not dead[r]] == [0]
    return [k for k in SHIFTS if 4*len(divisors(gcd(k, BASE))) > k+2]


def remainder_certificate(n):
    for k in SHIFTS:
        rest, tau = n-k, 1
        for p in SMALL:
            exponent = 0
            while rest % p == 0:
                rest //= p
                exponent += 1
            tau *= exponent + 1
        if tau * (1 if rest == 1 else 2) > k+2:
            return (k, 0)
        if rest <= 3:
            continue
        # A composite non-square has four different divisors. A composite
        # square has at least three. A failed Fermat congruence proves compositeness.
        lower = 3 if isqrt(rest)**2 == rest else 4
        if tau * lower > k+2:
            for a in (2, 3, 5):
                if 1 < a < rest and pow(a, rest-1, rest) != 1:
                    return (k, a)
    from sympy import divisors as exact_divisors
    for k in SHIFTS:
        ds = exact_divisors(n-k)
        if len(ds) >= k+3:
            return (k, list(map(int, ds[:k+3])))
    raise ArithmeticError(f'Unresolved candidate {n}')


def run(start, span, prime_limit, output):
    t0 = perf_counter()
    killers = base_reduction()
    assert start > max(BASE**2, (max(SHIFTS)*prime_limit)**2) + 2*BASE
    wheel = BASE * 17 * 19
    residues = [r for r in range(0, wheel, BASE)
                if all((r-k) % p for p in (17, 19) for k in killers)]
    filters = [(p, pow(wheel, -1, p), sorted({k % p for k in killers}))
               for p in primes_to(prime_limit) if p > 19]
    witnesses = []
    checked = 0
    for r in residues:
        first = start + 1 + (r - start - 1) % wheel
        length = max(0, (start + span - first) // wheel + 1)
        if not length:
            continue
        checked += length
        remaining = bytearray(b'\x01')*length
        for p, inv, shifts in filters:
            for k in shifts:
                j = ((k-first) * inv) % p
                if j < length:
                    remaining[j::p] = b'\0' * ((length-j-1)//p + 1)
        j = remaining.find(b'\x01')
        while j >= 0:
            n = first + j*wheel
            witnesses.append((n-start, *remainder_certificate(n)))
            j = remaining.find(b'\x01', j+1)
    witnesses.sort()
    encoded = json.dumps(witnesses, separators=(',', ':')).encode()
    data = dict(start=start, span=span, prime_limit=prime_limit,
                wheel=wheel, wheel_classes=len(residues), shifts=killers,
                wheel_candidates=checked, residual_candidates=len(witnesses),
                residual_sha256=hashlib.sha256(encoded).hexdigest(),
                seconds=round(perf_counter()-t0, 3))
    if output:
        with gzip.open(output, 'wt', encoding='ascii') as f:
            json.dump(dict(header=data, witnesses=witnesses), f, separators=(',', ':'))
    print(json.dumps(data, sort_keys=True), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled to check the arithmetic preconditions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start', type=int, default=START)
    parser.add_argument('--span', type=int, default=10**15)
    parser.add_argument('--prime-limit', type=int, default=997)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    run(args.start, args.span, args.prime_limit, args.output)
