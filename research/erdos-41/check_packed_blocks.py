"""Reproduce the finite checks for the packed generalized Sidon blocks."""

from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd


def prime_factors(number):
    factors = []
    candidate = 2
    while candidate * candidate <= number:
        if number % candidate == 0:
            factors.append(candidate)
            while number % candidate == 0:
                number //= candidate
        candidate += 1
    if number > 1:
        factors.append(number)
    return factors


def cubic_logs(p):
    """Direct logarithm table in F_p[z]/(z²−d), independent of any CAS."""
    squares = {i * i % p for i in range(p)}
    d = next(i for i in range(2, p) if i not in squares)

    def multiply(left, right):
        a, b = left
        c, e = right
        return (a * c + d * b * e) % p, (a * e + b * c) % p

    def power(base, exponent):
        result = (1, 0)
        while exponent:
            if exponent % 2:
                result = multiply(result, base)
            exponent //= 2
            base = multiply(base, base)
        return result

    order = p * p - 1
    factors = prime_factors(order)
    theta = next((a, b) for a, b in product(range(p), repeat=2) if b and
                 all(power((a, b), order // f) != (1, 0) for f in factors))
    logs = {}
    value = (1, 0)
    for exponent in range(order):
        logs[value] = exponent
        value = multiply(value, theta)
    assert len(logs) == order and value == (1, 0)
    return [logs[(theta[0] + a) % p, theta[1]] for a in range(p)]


def is_b3(values):
    sums = {sum(triple) for triple in combinations_with_replacement(values, 3)}
    return len(sums) == comb(len(values) + 2, 3)


def extension(seed, logs):
    n = max(seed)
    q = len(logs)
    width = q + 3 * n
    return tuple(seed) + tuple(7 * width * b + 2 * width + a
                               for a, b in enumerate(logs))


def check_cubics():
    cases = 0
    triples = 0
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 43, 59, 83, 101)
    for p in primes:
        logs = cubic_logs(p)
        seeds = [(1,), (1, 2), (1, 2, 5), (1, 5, 25, 125)]
        if p <= 17:
            seeds.extend(s for k in range(3, 5) for s in combinations(range(1, 13), k)
                         if is_b3(s))
        for seed in seeds:
            assert is_b3(seed)
            values = extension(seed, logs)
            assert len(set(values)) == len(values) and is_b3(values), (p, seed)
            cases += 1
            triples += comb(len(values) + 2, 3)
    print(f"Cubic fields: {primes}. Checked {cases} seed/block combinations and "
          f"{triples:,} unordered triples with repetition.")


def check_residue_intervals():
    cases = 0
    for h in range(3, 41):
        for u in range(1, h):
            v = h - u
            if gcd(u, v) != 1:
                continue
            k = h * h - u * v
            # u*t = -h mod k, v*t = u mod k. Test by direct residues.
            t = next(t for t in range(k) if (u * t + h) % k == 0
                     and (v * t - u) % k == 0)
            seen = set()
            for r in range(1, h + 1):
                residues = {(r * t + j) % k for j in range(r)}
                assert len(residues) == r and seen.isdisjoint(residues), (h, u, v)
                seen.update(residues)
            cases += 1
    print(f"Checked all {cases} coprime splits for 3 <= h <= 40 by direct interval intersections.")


if __name__ == "__main__":
    check_cubics()
    check_residue_intervals()
