"""Common arithmetic and phase checks for dyadic-all.md (Python 3 only)."""
from math import gcd
from split_orders import chi


def largest_prime(n):
    best = 1
    i = 2
    while i*i <= n:
        while n % i == 0:
            best, n = i, n//i
        i += 1
    return max(best, n)


def pell_power(a):
    x, y = 1, 0
    for _ in range(a):
        x, y = x+2*y, x+y
    return x, y


def signed_divisors(bound):
    counters = [0, 0]
    for family in (0, 1):
        for power in ((1,) if family == 0 else (1, 3, 5, 7)):
            C = {}
            for n in range(1, bound+1, 2):
                for sign in (-1, 1):
                    if family == 0:
                        num = 2**n+1+sign*2**((n+1)//2)
                    else:
                        x, y = pell_power(power*n)
                        assert x*x-2*y*y == -1
                        num = 2*y+sign
                    for e in range(1, n, 2):
                        if n % e == 0:
                            f = C[e, sign*chi(n//e)]
                            assert num % f == 0
                            num //= f
                    C[n, sign] = num
                    if n >= (7 if family == 0 else 5):
                        assert num > largest_prime(n)
                        assert num % 2 == 1
                        counters[family] += 1
    print("Signed primitive-divisor bounds (rational, quadratic):", counters)


def quadratic_orders(bound):
    exceptions = []
    tested = 0
    for B in range(1, 26):
        for d in range(1, 16):
            if gcd(B, d) != 1:
                continue
            A = 2*B+d
            t0, t1 = 2, A
            U = {}
            for n in range(1, bound+1):
                t0, t1 = t1, A*t1-B*B*t0
                num = t0-2*B**n
                for e in range(1, n):
                    if n % e == 0:
                        assert num % U[e] == 0
                        num //= U[e]
                U[n] = num
                if n >= 8 and n % 2 == 0:
                    tested += 1
                    while gcd(num, n)>1:
                        num //= gcd(num, n)
                    if num == 1:
                        exceptions.append((A, B, n))
    assert exceptions == [(3, 1, 10), (3, 1, 12)]
    print("Quadratic even-order norms:", tested, "exceptional traces:", exceptions)


def phase_coverage():
    count = 0
    for t in range(3, 13):
        M = 1 << t
        for sign in (-1, 1):
            js = [j for j in range(1, M, 2) if chi(j) == sign]
            for c in (1, 3, 5, 7):
                if chi(c) != sign:
                    continue
                first = {(a*(j-c)) % M for j in js for a in (-1, 1)}
                assert 0 in first
                for b in (1, 3, 5, 7):
                    if chi(b) == sign:
                        continue
                    second = {(a*(j-b)) % M for j in js for a in (-1, 1)}
                    assert first & second
                    assert first | second == set(range(0, M, 2))
                    count += 1
    print("Half-layer phase coverage checks:", count)


if __name__ == '__main__':
    signed_divisors(401)
    quadratic_orders(256)
    phase_coverage()
