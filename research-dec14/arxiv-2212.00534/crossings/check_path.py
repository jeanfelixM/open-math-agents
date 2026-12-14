"""Independent checks for path_certificate.py. No simulation is used in the proof."""
from collections import Counter
from itertools import product
from random import Random
from path_certificate import balance, exterior, killed, prefix_type, priced, reflected
from math import comb
from defects import crossing


def ballots():
    tests = 0
    for m in range(15):
        for start in range(9):
            counts = [0, 0]
            strict = Counter()
            for word in product((-1, 1), repeat=m):
                z = start
                low = start
                for bit in word:
                    z += bit
                    low = min(low, z)
                ht = z-min(0, low)
                counts[0] += ht == 0
                counts[1] += ht <= 1
                if low > 0:
                    strict[z] += 1
            for cap in (0, 1):
                assert reflected(m, start, cap) == counts[cap]
                tests += 1
            if start:
                for j in range(1, 8):
                    if (m+start-j) % 2 == 0:
                        assert killed(m, start, j) == strict[j]
                        tests += 1
    print('ballot comparisons', tests, flush=True)


def canonical():
    tests = 0
    for s in range(1, 9):
        for k in range(3, 9):
            if (s+k) % 2 != 1:
                continue
            prices, positive = priced(k, 0)
            for x in range(4**s):
                u, d, live = prefix_type(s, x)
                f = exterior(k, s, x)
                cost = prices[f]
                if u <= s%2 and d <= 1-s%2:
                    assert f == positive
                if cost:
                    assert live and (d+1)//2 <= k//2
                tests += 1
    print('profile comparisons', tests, flush=True)


def dyck():
    def signs(w, n, r):
        return {i+1: 2*(((w >> (2*i+r)) & 1) ^ (i % 2))-1 for i in range(n)}

    rng = Random(174495)
    tests = 0
    for k in range(3, 9):
        for s in range(1, 10):
            n = k+s
            if n%2 == 0:
                continue
            data = range(4**n) if n <= 7 else (rng.randrange(4**n) for _ in range(1500))
            for w in data:
                given = exterior(k, s, w % (4**s))
                bit = (given >> (w >> (2*s))) & 1
                assert bit == crossing([signs(w, n, r) for r in range(2)], 0, n, True)
                tests += 1
    print('direct literal Dyck comparisons', tests, flush=True)


if __name__ == '__main__':
    ballots()
    dyck()
    canonical()
