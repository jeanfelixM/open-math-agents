"""Finite-field upper certificates for a pin outside a regular polygon's circle."""

from collections import Counter
from functools import cache
from math import isqrt


def prime(value):
    return value >= 2 and all(value % div for div in range(2, isqrt(value) + 1))


def factors(value):
    return [div for div in range(2, value + 1) if value % div == 0 and prime(div)]


@cache
def polygon_bound(order):
    """Return an upper bound for old chord hits for each of the two axes."""
    root_order = 2 * order
    modulus = 1 + root_order * (80_000 // root_order)
    while not prime(modulus):
        modulus += root_order
    divisors = factors(root_order)
    for seed in range(2, modulus):
        z = pow(seed, (modulus - 1) // root_order, modulus)
        if all(pow(z, root_order // p, modulus) != 1 for p in divisors):
            break
    assert pow(z, root_order, modulus) == 1
    roots = [pow(z, i, modulus) for i in range(root_order)]
    doubled = [(v + pow(v, -1, modulus)) % modulus for v in roots]
    old = {(2 - doubled[2*j]) % modulus for j in range(1, order//2 + 1)}
    assert len(old) == order//2

    # Each nonzero square has two square roots. Store one representative.
    square_root = {a*a % modulus: a for a in range((modulus + 1)//2)}
    half = pow(2, -1, modulus)
    result = []
    for parity in (0, 1):
        projected = Counter(doubled[(2*i - parity) % root_order] for i in range(order))
        hits = Counter()
        for pin_projection, count in projected.items():
            for label in old:
                # r^2 - pin_projection*r + 1-label = 0.
                disc = (pin_projection**2 - 4*(1-label)) % modulus
                if disc not in square_root:
                    continue
                a = square_root[disc]
                for r in {(pin_projection+a)*half % modulus, (pin_projection-a)*half % modulus}:
                    if r not in (0, 1, modulus-1):
                        hits[r] += count
        result.append(max(hits.values(), default=0))
    return tuple(result)


def single_coset_sizes(h, q):
    """Kneser's finite integer alternatives for a core with h sites."""
    limit = 2*q + 1
    sizes = []
    for size in range(1, limit + 1):
        minimum_classes = (h + size - 1)//size
        maximum_classes = (limit//size + 1)//2
        if maximum_classes >= max(2, minimum_classes):
            return None
        if minimum_classes == 1:
            sizes.append(size)
    return sizes


def rules_out(n, h):
    q = n//2
    if h <= q:
        return False
    sizes = single_coset_sizes(h, q)
    if sizes is None:
        return False
    for size in sizes:
        # h>size/2 ensures every possible chord is present.
        assert 2*h > size
        needed = h - 2*(q - size//2)
        if needed <= max(2, *polygon_bound(size)):
            return False
    return True


if __name__ == '__main__':
    for order in range(11, 18):
        print(f'{order}-gon: {polygon_bound(order)}')
    print('Minimal certified core sizes for n=17..30:')
    for n in range(17, 31):
        print(n, next(h for h in range(n//2+1, n+1) if rules_out(n,h)))
    failures = [(n, 2*(n+1)//3 + 1) for n in range(5, 136)
                if not rules_out(n, 2*(n+1)//3 + 1)]
    print('Failures for 5 <= n <= 135 at floor(2(n+1)/3)+1:', failures)
    assert not failures
    assert rules_out(17, 11)
