"""Verify the explicit coefficient formula for MathOverflow 163514."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb


def bridges(n, x):
    if abs(x) > n or (n + x) % 2:
        return 0
    return comb(n, (n + x) // 2)


def first(n, x):
    """Coefficient of z^n in D(z)^x, x >= 0."""
    if x == 0:
        return int(n == 0)
    if n == 0:
        return 0
    return x * bridges(n, x) // n


def multiply(left, right, cap):
    answer = Counter()
    for (n, q), a in left.items():
        for (m, r), b in right.items():
            if n + m <= cap:
                answer[n + m, q + r] += a * b
    return answer


@cache
def loops(cap):
    primitive = Counter()
    for j in range(1, cap // 2 + 1):
        size = comb(2 * j - 2, j - 1) // j
        primitive[2 * j, 2 * j - 1] = size
        primitive[2 * j, 0] = size
    power = Counter({(0, 0): 1})
    result = power.copy()
    for _ in range(cap // 2):
        power = multiply(power, primitive, cap)
        result.update(power)
    return result


def coefficients(t, p, x):
    first_zero = {(n, n - 1): first(n, x) for n in range(x, p + 1, 2)}
    before_terminal = multiply(first_zero, loops(p), p)
    result = Counter()
    for y in range(-(t - p), t - p + 1, 2):
        prefix = bridges(t - p, y)
        if y > 0:
            result[p] += prefix * (bridges(p, y - x) - bridges(p, y + x))
        for (n, q), count in before_terminal.items():
            r = p - n
            result[q + (r if y > 0 else 0)] += prefix * count * first(r, abs(y))
    return +result


def check(cap=12):
    examined = 0
    for t in range(1, cap + 1):
        counts = Counter()
        for signs in product((-1, 1), repeat=t):
            positions = [0]
            for step in signs:
                positions.append(positions[-1] + step)
            x = positions[-1]
            if x <= 0:
                continue
            for p in range(t + 1):
                q = sum(y > 0 for y in positions[t - p : t])
                counts[x, p, q] += 1
        for x in range(1 if t % 2 else 2, t + 1, 2):
            for p in range(t + 1):
                actual = coefficients(t, p, x)
                assert sum(actual.values()) == bridges(t, x)
                for q in range(p + 1):
                    examined += 1
                    assert actual[q] == counts[x, p, q], (t, p, x, q)
    print(f"All {examined} admissible (T,P,X,Q) cells agree for T <= {cap}.")
    print("Example T=8, P=5, X=2 (unnormalized):", sorted(coefficients(8, 5, 2).items()))


if __name__ == "__main__":
    check()
