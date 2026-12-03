"""Split-prime necessary conditions for six circular sites z^i w^j."""

from collections import Counter
from math import gcd, isqrt
import sys


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def split_field(m):
    # A moderate lower bound substantially reduces accidental pin equalities.
    p = m * ((5000 + m - 1) // m) + 1
    while not prime(p):
        p += m
    factors = [d for d in range(2, m + 1) if m % d == 0 and prime(d)]
    for seed in range(2, p):
        g = pow(seed, (p - 1) // m, p)
        if all(pow(g, m // d, p) != 1 for d in factors):
            phases = [pow(g, k, p) for k in range(m)]
            assert len(set(phases)) == m
            return p, phases, {x * x % p: x for x in range(p // 2 + 1)}
    raise ArithmeticError("no primitive root of the requested order")


def phase_pairs(m):
    units = [u for u in range(1, m) if gcd(u, m) == 1]
    for a in range(1, m):
        if m % a:
            continue
        # A unit takes the original first exponent to its gcd with m.
        stabilizer = [u for u in units if a * (u - 1) % m == 0]
        covered = set()
        for b in range(1, m):
            if b in covered or gcd(a, b, m) != 1:
                continue
            covered.update(
                sign * b * u % m for u in stabilizer for sign in (-1, 1)
            )
            yield a, b


def count(m, a, b, p, phase, square_roots):
    exponents = [(i * a + j * b) % m for i in range(3) for j in range(2)]
    indices = {
        min((x - y) % m, (y - x) % m)
        for x in exponents for y in exponents if x != y
    }
    if len(set(exponents)) != 6 or len(indices) != 7:
        return None
    old = {(2 - phase[k] - phase[-k]) % p for k in indices}
    assert 0 not in old and len(old) == 7
    sites = [(phase[t], phase[-t]) for t in exponents]
    rotations = [(phase[i * a % m], phase[-i * a % m]) for i in range(3)]
    d, e = (1 - phase[b]) % p, (1 - phase[-b]) % p
    inv_d, inv_2e = pow(d, -1, p), pow(2 * e, -1, p)
    points = set()
    for first in old:
        for second in old:
            c = (second - first - d * e) % p
            root = square_roots.get((c * c - 4 * d * e * first) % p)
            if root is None:
                continue
            for h in {root, -root}:
                u = (c + h) * inv_2e % p
                v = (c - e * u) * inv_d % p
                for r, s in rotations:
                    points.add(((1 + u) * r % p, (1 + v) * s % p))
    wild = 0
    extra = Counter()
    for x, y in points:
        if (x, y) == (0, 0) or x * y % p == 1:
            continue
        fresh = {(x - v) * (y - w) % p for v, w in sites} - old
        if not fresh:
            wild += 1
        elif len(fresh) == 1:
            extra[fresh.pop()] += 1
    return wild + max(extra.values(), default=0)


def census(orders):
    histogram = Counter()
    examples = []
    for m in orders:
        field = split_field(m)
        for a, b in phase_pairs(m):
            result = count(m, a, b, *field)
            if result is None:
                continue
            histogram[result] += 1
            if result >= 10:
                examples.append((m, a, b, result))
    print("Eligible orbit representatives", sum(histogram.values()))
    print("Upper bounds for compatible noncentral off-circle sites", sorted(histogram.items()))
    print("Unresolved representatives", examples)
    return histogram, examples


def support_bounds():
    from ast import literal_eval
    from pathlib import Path
    from projection import records

    supports = set()
    seen = set()
    for _, norm, gates, _, _, _ in records(2, False):
        for eq in [norm, *(t for group in gates for t in group)]:
            if not eq or eq in seen:
                continue
            seen.add(eq)
            xs, ys = zip(*eq)
            lo, low = min(xs), min(ys)
            supports.add(tuple(sorted((a - lo, b - low) for a, b in eq)))
    differences = {(a - c, b - d) for s in supports for a, b in s for c, d in s}
    size = max(map(len, supports))
    determinant = max(abs(a * d - b * c) for a, b in differences for c, d in differences)
    print("Largest support, differences, largest absolute determinant:", size, len(differences), determinant)
    assert (size, len(differences), determinant) == (67, 317, 132)
    line, = [s for s in Path(__file__).with_name("catalog-2.txt").read_text().splitlines()
             if s.startswith("components 2 ")]
    multiple = {q for q, seeds in literal_eval(line.removeprefix("components 2 ")) if seeds >= 2}
    assert multiple == {
        "w**2 - w + 1", "z**2 - z + 1", "z**2 - z*w + w**2",
        "z**2*w**2 - z*w + 1", "z**4 - z**2 + 1",
        "z**2*w + z**2 + z*w - z - w - 1",
        "z**2*w + z**2 - z*w + z - w - 1",
    }


def prime_power_orders():
    result = set()
    for p in range(2, 513):
        if prime(p):
            m = p
            limit = max(512, 132 * p) if p <= 67 else 512
            while m <= limit:
                if m >= 6:
                    result.add(m)
                m *= p
    return sorted(result)


if __name__ == "__main__":
    if sys.argv[1:] == ["support"]:
        support_bounds()
    elif sys.argv[1:] == ["powers"]:
        orders = prime_power_orders()
        print("Prime-power hosts", len(orders), "above 512", [m for m in orders if m > 512])
        histogram, _ = census(orders)
        assert histogram == {0: 25282, 1: 269}
    else:
        limit = int(sys.argv[1]) if len(sys.argv) > 1 else 512
        print("Cyclic host bound", limit)
        histogram, _ = census(range(6, limit + 1))
        if limit == 512:
            assert histogram == {0: 92344, 1: 3158, 2: 215, 3: 4, 4: 1}
