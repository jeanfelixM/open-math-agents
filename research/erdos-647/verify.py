"""Verify the finite exclusion certificate using a second sieve with another wheel."""
import argparse
from collections import Counter
import gzip
import json
from math import gcd, isqrt
from pathlib import Path
from time import perf_counter


def prime_list(n):
    sieve = bytearray([1])*(n+1)
    sieve[0:2] = bytes(2)
    for i in range(2, isqrt(n)+1):
        if sieve[i]:
            for m in range(i*i, n+1, i):
                sieve[m] = 0
    return [i for i in range(n+1) if sieve[i]]


def tau(x):
    return 2*sum(x % j == 0 for j in range(1, isqrt(x)+1)) - (isqrt(x)**2 == x)


def check_witness(n, k, proof):
    assert 0 < k < n
    m = n-k
    if isinstance(proof, list):
        assert len(set(proof)) > k+2 and all(d > 0 and m%d == 0 for d in proof)
        return
    coprime_part = m
    smooth = 1
    for p in prime_list(31):
        while coprime_part % p == 0:
            coprime_part //= p
            smooth *= p
    assert gcd(smooth, coprime_part) == 1
    lower = 1 + (coprime_part > 1)
    if proof != 0:
        assert 1 < proof < coprime_part and pow(proof, coprime_part-1, coprime_part) != 1
        lower = 3 + (isqrt(coprime_part)**2 != coprime_part)
    # Derive tau(smooth) from the exact smooth exponents. The smooth
    # factor need not itself be small enough to trial-divide up to its root.
    smooth_tau = 1
    for p in prime_list(31):
        multiplicity = 1
        while smooth % p == 0:
            multiplicity += 1
            smooth //= p
        smooth_tau *= multiplicity
    assert smooth == 1 and smooth_tau*lower > k+2


def verify(path, expected_start, expected_span):
    t0 = perf_counter()
    assert expected_span > 0
    begin, end = expected_start+1, expected_start+expected_span
    b = 360360
    tau_gcd = {d:tau(d) for d in range(1,b+1) if b%d==0}
    # For every obstructed class take its first witnessing shift, directly.
    failure_shifts = Counter()
    for r in range(1,b):
        k = next(k for k in range(1,25) if 2*tau_gcd[gcd(r-k,b)] > k+2)
        failure_shifts[k] += 1
    assert begin - 24 > b*b
    ks = [k for k in range(1,25) if 4*tau_gcd[gcd(k,b)] > k+2]
    assert begin-24 > (24*997)**2
    # Independent progression convention: work in t=n/b, using a distinct
    # wheel (17 and 23), and find offsets by direct substitution modulo p.
    tmin, tmax = (begin+b-1)//b, end//b
    step = 17*23
    primes = [p for p in prime_list(997) if p > 13 and p not in (17,23)]
    periodic = {}
    for p in primes:
        # If t = t0 + i*step, its forbidden i modulo p are shifts of this list.
        bad = {k % p for k in ks}
        periodic[p] = [i for i in range(p) if (b*step*i) % p in bad]
    verified = set()
    for residue in range(step):
        if any((b*residue-k)%p == 0 for p in (17,23) for k in ks):
            continue
        first = (tmin//step)*step + residue
        if first < tmin:
            first += step
        count = (tmax-first)//step + 1
        if count <= 0:
            continue
        eliminated = bytearray(count)
        for p in primes:
            # Add the phase via direct modular search rather than inversion.
            phase = next(i for i in range(p) if (first - i*step) % p == 0)
            for pos in periodic[p]:
                j = (pos-phase)%p
                if j<count:
                    eliminated[j::p] = b'\1' * len(range(j,count,p))
        idx = eliminated.find(b'\0')
        while idx >= 0:
            n = b*(first+step*idx)
            verified.add(n)
            idx = eliminated.find(b'\0',idx+1)
    with gzip.open(path, 'rt') as f:
        doc = json.load(f)
    h = doc['header']
    assert h['start'] == expected_start and h['span'] == expected_span
    assert h['prime_limit'] == 997
    raw = doc['witnesses']
    witnesses = {expected_start+offset: (k, proof) for offset, k, proof in raw}
    assert len(raw) == len(witnesses) and all(begin <= n <= end for n in witnesses)
    assert verified == set(witnesses)
    for n, (k, proof) in witnesses.items():
        assert k <= 24
        check_witness(n, k, proof)
    print(f'Checked all {end-begin+1:,} consecutive integers, all {b-1:,} base '
          f'exclusions and all {len(verified):,} residual certificates in '
          f'{perf_counter()-t0:.2f} seconds.')
    print('Base residue histogram:', dict(sorted(failure_shifts.items())))
    print('Final shift histogram:', dict(sorted(Counter(k for k,_ in witnesses.values()).items())))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled to verify the certificate.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--start', type=int, default=10**22,
                        help='expected exclusive lower endpoint')
    parser.add_argument('--span', type=int, default=10**15,
                        help='expected number of consecutive integers')
    args = parser.parse_args()
    verify(args.certificate, args.start, args.span)
