"""Exact small-order comparison via direct matchings and weak compositions."""
from functools import lru_cache
from math import comb


def catalan(n):
    return comb(2 * n, n) // (n + 1)


@lru_cache(maxsize=None)
def chord_diagrams(size):
    if size == 0:
        return ((),)
    result = []
    for inside_size in range(size):
        endpoint = 2 * inside_size + 1
        for inside in chord_diagrams(inside_size):
            for outside in chord_diagrams(size - 1 - inside_size):
                result.append(
                    ((0, endpoint),)
                    + tuple((i + 1, j + 1) for i, j in inside)
                    + tuple((i + endpoint + 1, j + endpoint + 1) for i, j in outside)
                )
    return tuple(result)


def matching_permutation(diagram):
    perm = [0] * len(diagram)
    for i, j in diagram:
        if i % 2:
            i, j = j, i
        assert j % 2 == 1
        perm[i // 2] = j // 2
    assert sorted(perm) == list(range(len(perm)))
    return tuple(perm)


def cycle_type(perm):
    seen = set()
    parts = []
    for i in range(len(perm)):
        if i in seen:
            continue
        length = 0
        while i not in seen:
            seen.add(i)
            i = perm[i]
            length += 1
        parts.append(length)
    return tuple(sorted(parts))


def inverse(perm):
    result = list(range(len(perm)))
    for i, value in enumerate(perm):
        result[value] = i
    return tuple(result)


def subset_character(parts, k):
    # Young's rule for the k-subset representation, equivalently binary Frobenius.
    coefficients = [1] + [0] * k
    for part in parts:
        for i in range(k, part - 1, -1):
            coefficients[i] += coefficients[i - part]
    return coefficients[k] - (coefficients[k - 1] if k else 0)


def weak_compositions(total, slots):
    if slots == 1:
        yield (total,)
        return
    for x in range(total + 1):
        for other in weak_compositions(total - x, slots - 1):
            yield (x,) + other


def run_masses(vector):
    first_empty = vector.index(0)
    rotated = vector[first_empty + 1:] + vector[:first_empty + 1]
    mass = 0
    runs = []
    for value in rotated:
        if value:
            mass += value
        elif mass:
            runs.append(mass)
            mass = 0
    return runs


def product_complete(masses):
    coefficients = [1]
    for mass in masses:
        updated = [0] * (len(coefficients) + mass)
        for k, c in enumerate(coefficients):
            for j in range(mass + 1):
                updated[k + j] += c
        coefficients = updated
    return coefficients


def signed_total(n):
    if n == 0:
        return 1
    if n % 2 == 0:
        return 0
    r = (n - 1) // 2
    return (-1) ** r * catalan(r)


def character_table_entry(parts, k, twist):
    sign = (-1) ** (sum(parts) - len(parts)) if twist else 1
    return sign * subset_character(parts, k)


for n in range(1, 8):
    perms = [matching_permutation(m) for m in chord_diagrams(n)]
    assert len(set(perms)) == len(perms) == catalan(n)
    by_type = {}
    gram_type = {}
    for p in perms:
        pt = cycle_type(p)
        by_type[pt] = by_type.get(pt, 0) + 1
        pinv = inverse(p)
        for q in perms:
            pt = cycle_type(tuple(pinv[j] for j in q))
            gram_type[pt] = gram_type.get(pt, 0) + 1

    def trace(k, twist=False):
        return sum(count * character_table_entry(pt, k, twist) for pt, count in by_type.items())

    def gram(k, twist=False):
        return sum(count * character_table_entry(pt, k, twist) for pt, count in gram_type.items())

    cycle_coefficients = [0] * (n + 1)
    for a in weak_compositions(n, n + 1):
        if any(a[i:] + a[:i] < a for i in range(1, n + 1)):
            continue
        for k, c in enumerate(product_complete(run_masses(a))):
            cycle_coefficients[k] += c
    traces = [trace(k) for k in range(n // 2 + 1)]
    for k, direct in enumerate(traces):
        assert direct == cycle_coefficients[k] - (cycle_coefficients[k - 1] if k else 0)
        if n >= 3:
            h = (n + 1) // 2
            def w(j):
                return 0 if j < 0 else comb(n - j + h - 1, h - 1) * comb(j + h - 1, h - 1)
            assert (n + 1) * direct >= w(k) - w(k - 1) > 0
            assert gram(k) > 0

    assert gram(0, True) == signed_total(n) ** 2
    if n >= 2:
        a = [catalan(j) * catalan(n - 1 - j) for j in range(n)]
        b = [(-1) ** j * signed_total(j) * signed_total(n - 1 - j) for j in range(n)]
        assert gram(1) == n * sum(x*x for x in a) - catalan(n) ** 2
        assert gram(1, True) == n * sum(x*x for x in b) - signed_total(n) ** 2
    print(f"n={n}: traces {traces}, entry-sum coefficients {[gram(k) for k in range(n//2+1)]}")
    if n == 6:
        print(f"n=6, shape (2,2,2): trace {trace(3,True)}, entry-sum coefficient {gram(3,True)}")
