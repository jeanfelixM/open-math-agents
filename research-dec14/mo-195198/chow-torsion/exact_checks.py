"""Finite exact checks for the tied-cut and prime-power arguments.

Use Python 3, standard library only. Integer checks of the primitive-divisor
bound do not require factoring the large cyclotomic values. Modular rank
certificates are used only for lower bounds on ranks of integer matrices.
"""
from fractions import Fraction as Q
from math import gcd


def largest_prime(n):
    p, best = 2, 1
    while p * p <= n:
        while n % p == 0:
            best, n = p, n // p
        p += 1
    return max(best, n)


def cyclotomic_checks():
    count = 0
    exceptional = []
    cases = [(2**a, 0) for a in range(1, 6)]
    cases += [(2*b+j, b) for b in range(1, 10)
              for j in range(1, 6) if gcd(j, b) == 1]
    for a, b in cases:
        u = {}
        v0, v1 = 2, a
        for n in range(1, 401):
            v0, v1 = v1, a*v1-b*b*v0
            raw = v0-2*b**n if b else a**n-1
            for i in range(1, n):
                if n % i == 0:
                    assert raw % u[i] == 0
                    raw //= u[i]
            u[n] = raw
            p = largest_prime(n)
            if p >= (5 if b else 3):
                count += 1
                if raw <= p**(2 if b else 1):
                    exceptional.append((a, b, n, raw))
    assert exceptional == [(2, 0, 6, 3), (3, 1, 10, 25)], exceptional
    print("Cyclotomic integer bounds:", count, "exceptions:", exceptional)


def rank(rows, mod=1000003):
    pivots = {}
    for row in rows:
        a = [x % mod for x in row]
        for j in range(len(a)):
            if not a[j]:
                continue
            if j not in pivots:
                inv = pow(a[j], -1, mod)
                pivots[j] = [(x*inv) % mod for x in a]
                break
            c = a[j]
            a = [(x-c*y) % mod for x, y in zip(a, pivots[j])]
    return len(pivots)


def sample_value(p, t, s, j, quadratic):
    """Value in (1) with D_{k,s}=1 and all other differences zero."""
    scale = p**(t-s)
    if j % scale:
        return 0
    b = (j // scale) % p
    if b == 0:
        return 0
    if not quadratic:
        return 1
    return 1 if pow(b, (p-1)//2, p) == 1 else -1


def sample_check(p, t, quadratic, exception, h, c):
    offsets = [-2, -1, 1, 2] if exception else [-1, 1]
    # The final exceptional order-p order test separately excludes the
    # positive offset 2 with primitive phase when p=3.
    cols = [(r, s) for r in offsets for s in range(1, t+1)
            if not (r < 0 and s == t)
            and (not exception or (h+r) % p**(t-s) == 0)
            and not (exception and p == 3 and r == 2 and s == t)]

    def rows():
        for j in range(p**t):
            if j % p:
                yield [1] + [sample_value(p, t, s, j-c*r, quadratic)
                             for r, s in cols]
    assert rank(rows()) == 1+len(cols), (p, t, quadratic, exception, h, c)


def character_checks():
    normal = special = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for t in range(1, 7):
            if p**t > 12000:
                break
            for quadratic in ([False, True] if p % 4 == 1 else [False]):
                for c in sorted({1, 2, p-1, 1+p}):
                    sample_check(p, t, quadratic, False, 0, c)
                    normal += 1
    for p in (3, 5):
        for t in range(1, 6):
            for h in range(1, p**min(t, 2)+1):
                for c in (1, 2, 1+p):
                    sample_check(p, t, p == 5, True, h, c)
                    special += 1
    print("Full-rank phase systems:", normal, "ordinary and", special, "exceptional")


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def monic(roots):
    c = [1]
    for r in roots:
        c = multiply(c, [-r, 1])
    return c


def remainder(a, t):
    a = a[:]
    while len(a) >= len(t):
        k = len(a)-len(t)
        lead = a.pop()
        for i in range(len(t)-1):
            a[k+i] -= lead*t[i]
    return a+[0]*(len(t)-1-len(a))


def det(rows):
    a = [row[:] for row in rows]
    sign, previous, d = 1, 1, len(a)
    for i in range(d-1):
        j = next((j for j in range(i, d) if a[j][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            sign *= -1
        for j in range(i+1, d):
            for k in range(i+1, d):
                num = a[i][i]*a[j][k]-a[j][i]*a[i][k]
                assert num % previous == 0
                a[j][k] = num // previous
        previous = a[i][i]
    return sign*a[-1][-1]


def tied_checks():
    cases = [([2]*j+[3]*k) for j in range(1, 5) for k in range(1, 5)]
    cases += [[2, -2]*j+[3, -3]*k for j in range(1, 4)
              for k in range(3)]
    cases += [[2, -2, 3], [2, -2, 3, -3, 2]]
    count = endpoint = 0
    for roots in cases:
        d, t = len(roots), monic(roots)
        even = sorted(roots) == sorted(-r for r in roots)
        for f in ([1], [1, 1], [1, 0, 1], [3, 1, 1]):
            parity = all(x == 0 for x in remainder(list(f), t)[1::2])
            vectors = [remainder([0]*k+list(f), t) for k in range(6*d)]
            c = [v[-1] for v in vectors]
            for q in range(1, d):
                p = d-q
                zeros = True
                for n in range(d+1):
                    rows = [[int(i == j) for j in range(d)] for i in range(p)]
                    rows += vectors[2*n:2*n+q]
                    hankel = [c[2*n+i:2*n+i+q] for i in range(q)]
                    full, small = det(rows), det(hankel)
                    assert full == (-1)**(q*(q-1)//2)*small
                    zeros &= not small
                    count += 1
                if min(p, q) == 1:
                    assert zeros == (even and parity)
                    endpoint += 1
                if not any(r < 0 for r in roots):
                    assert not zeros
    print("Hankel projection checks:", count, "endpoint equivalences:", endpoint)


def endpoint_series():
    count = 0
    for r in (2, 3, 5):
        for a in (7, 11, 13):
            for e in range(1, 8):
                # Odd part after the neutral split, f=1. The coefficient of
                # (y-r^2)^(e-1) is the highest monomial coefficient mod T.
                vals = []
                for n in range(e+2):
                    coeffs = [Q(1)]
                    for j in range(1, e):
                        coeffs.append(-coeffs[-1]*Q(n+j-1, j*r*r))
                    vals.append((a-1)*sum(coeffs[j]*Q((-1)**(e-1-j),
                                    (r*r-a*a)**(e-j)) for j in range(e)))
                for _ in range(e-1):
                    vals = [y-x for x, y in zip(vals, vals[1:])]
                assert vals[0] and len(set(vals)) == 1
                count += 1
    print("Neutral split top-degree checks:", count)


if __name__ == "__main__":
    cyclotomic_checks()
    character_checks()
    tied_checks()
    endpoint_series()
