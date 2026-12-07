"""Exact sanity checks for the mixing, renewal, and bridge proofs. Python 3."""
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial


@lru_cache(maxsize=None)
def matchings(n):
    if n == 0:
        return ((),)
    result = []
    for inside in range(n):
        j = 2 * inside + 1
        for left in matchings(inside):
            for right in matchings(n - inside - 1):
                result.append((j,) + tuple(x + 1 for x in left) + (0,)
                              + tuple(x + j + 1 for x in right))
    return tuple(result)


def compose(p, q):
    return tuple(p[j] for j in q)


def check_group():
    for n in range(2, 5):
        generators = matchings(n)
        identity = tuple(range(2 * n))
        found = {identity}
        queue = deque([identity])
        while queue:
            p = queue.popleft()
            for q in generators:
                r = compose(p, q)
                if r not in found:
                    found.add(r)
                    queue.append(r)
        assert all(len({(i - p[i]) % 2 for i in identity}) == 1 for p in found)
        preserve = sum(p[0] % 2 == 0 for p in found)
        assert preserve == factorial(n)**2 // 2 and len(found) == 2 * preserve
        print(f'n={n}: generated group {len(found)}, even-length subgroup {preserve}')


def check_renewal(limit=48):
    u = [Fraction(comb(2*n, n), 4**n) for n in range(limit+1)]
    f = [Fraction(0)]
    for n in range(1, limit+1):
        f.append(u[n] - sum(f[j]*u[n-j] for j in range(1, n)))
    convolution = [Fraction(1)] + [Fraction(0)]*limit
    for k in range(1, limit+1):
        convolution = [sum(f[j]*convolution[n-j] for j in range(1, n+1))
                       for n in range(limit+1)]
        for n, value in enumerate(convolution):
            t = 2*n-k
            expected = Fraction(k*comb(t, n), t*2**t) if n >= k else Fraction(0)
            assert value == expected
    print(f'{limit*(limit+1)} exact renewal coefficients')


def check_bridges():
    for n in range(1, 8):
        counts = Counter()
        for steps in product((-1, 1), repeat=2*n):
            if sum(steps):
                continue
            position = crossings = 0
            for step in steps:
                after = position + step
                crossings += {position, after} == {0, 1}
                position = after
            counts[crossings] += 1
        for k in range(n+2):
            assert sum(v for j, v in counts.items() if j >= 2*k) == comb(2*n, n+k)
    for n in range(1, 140):
        for k in range(1, n+3):
            numerator = comb(2*n, n+k)
            assert 2**(2*k-1)*comb(max(2*n-2*k, 0), n) <= numerator
            assert numerator <= 2**k*comb(max(2*n-k, 0), n)
    print('Bridge counts through 14 steps; both binomial bounds through n=139')


if __name__ == '__main__':
    check_group()
    check_renewal()
    check_bridges()
