"""Exact checks for eight-distance affine 3 by 3 grids, standard library only."""

from collections import Counter
from itertools import combinations, product
from math import gcd


SITES = tuple(product(range(3), repeat=2))
DISPLACEMENTS = {
    (i * i, 2 * i * j, j * j)
    for i, j in product(range(-2, 3), repeat=2)
    if (i, j) != (0, 0)
}


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b * z - c * y, c * x - a * z, a * y - b * x


def primitive(v):
    divisor = gcd(*v)
    if next(value for value in v if value) < 0:
        divisor = -divisor
    return tuple(value // divisor for value in v)


def audit_collisions():
    relations = {
        primitive(tuple(x - y for x, y in zip(u, v)))
        for u, v in combinations(DISPLACEMENTS, 2)
    }
    counts = {
        r: len({cross(v, r) for v in DISPLACEMENTS})
        for r in relations
    }
    assert len(DISPLACEMENTS) == 12 and len(relations) == 48
    assert Counter(counts.values()) == {8: 2, 9: 4, 10: 4, 11: 38}
    assert {r for r, k in counts.items() if k <= 8} == {
        (0, 1, 0), (1, 0, -1)
    }
    print("Primitive single-relation directions by label count:", sorted(Counter(counts.values()).items()))

    rays = {primitive(cross(r, s)) for r, s in combinations(relations, 2)}
    positive = {
        (a, b, c) for a, b, c in rays if a > 0 and a * c > b * b
    }
    counts = {
        g: len({sum(x * y for x, y in zip(v, g)) for v in DISPLACEMENTS})
        for g in positive
    }
    assert Counter(counts.values()) == {5: 3, 6: 2, 7: 16, 8: 24, 9: 36, 10: 92}
    assert {g for g, k in counts.items() if k == 5} == {
        (1, 0, 1), (2, -1, 2), (2, 1, 2)
    }
    print("Positive Gram rays with two collision directions:", sorted(Counter(counts.values()).items()))


def check_pin_patterns(name, coefficients):
    old = {
        coefficients(i - x, j - y) for i, j in SITES for x, y in SITES
    }
    assert len(old) == 9
    for allow_zero in (False, True):
        labels = old if allow_zero else old - {(0, 0)}
        surviving = set()
        for a, b, c in product(labels, repeat=3):
            step_i = tuple(b[k] - a[k] - coefficients(1, 0)[k] for k in range(2))
            step_j = tuple(c[k] - a[k] - coefficients(0, 1)[k] for k in range(2))
            pattern = tuple(
                tuple(coefficients(i, j)[k] + a[k] + i * step_i[k] + j * step_j[k]
                      for k in range(2))
                for i, j in SITES
            )
            if all(value in labels for value in pattern):
                surviving.add(pattern)
        expected = {
            tuple(coefficients(i - x, j - y) for i, j in SITES)
            for x, y in SITES
        } if allow_zero else set()
        assert surviving == expected
        print(f"{name}, zero allowed={allow_zero}: {len(surviving)} of {len(labels)**3} patterns")


def check_small_fields():
    for prime in (2, 3, 5, 7):
        residues = set(range(prime))
        plane = tuple(product(range(prime), repeat=2))
        tested = 0
        for a, cross_term, c in product(range(prime), repeat=3):
            values = {
                (x, y): (a * x * x + cross_term * x * y + c * y * y) % prime
                for x, y in plane
            }
            if any(values[z] == 0 for z in plane if z != (0, 0)):
                continue
            assert (4 * a * c - cross_term * cross_term) % prime != 0
            for dx, dy in plane:
                translated = {
                    (value + dx * x + dy * y) % prime
                    for (x, y), value in values.items()
                }
                assert translated == residues
            tested += 1
        assert tested == prime * (prime - 1) ** 2 // 2
        print(f"F_{prime}: all linear shifts verified for {tested} anisotropic forms")


if __name__ == "__main__":
    audit_collisions()
    check_pin_patterns("rectangle", lambda i, j: (i * i, j * j))
    check_pin_patterns("rhombus", lambda i, j: (i * i + j * j, i * j))
    check_small_fields()
