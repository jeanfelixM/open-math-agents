"""Exact integer checks for the finite signed and difference energy budgets."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement


def b3(points):
    seen = set()
    for triple in combinations_with_replacement(points, 3):
        value = sum(triple)
        if value in seen:
            return False
        seen.add(value)
    return True


def shell_index(value, base):
    index = 0
    while value >= base:
        index += 1
        value //= base
    return index


def check(points, base, full):
    # Generate the reduced signed targets in shell order independently
    # of their signed values. Distinct signed values have multiplicity <= 2.
    by_shell = Counter()
    reduced = {}
    for x in points:
        for y in points:
            for z in points:
                if z == x or z == y:
                    continue
                record = tuple(sorted((x, y))), z
                target = x + y - z
                assert reduced.setdefault(target, record) == record
                by_shell[shell_index(max(x, y, z), base), target] += 1
    occurrences = Counter()
    for (_, value), n in by_shell.items():
        occurrences[value] += n
    assert all(n == (1 if positives[0] == positives[1] else 2)
               for value, (positives, _) in reduced.items()
               for n in [occurrences[value]])
    if full:
        actual = sum(Fraction(n, 1 + abs(v)) for (_, v), n in by_shell.items())
        bound = 2 * sum(Fraction(1, 1 + abs(v))
                        for v in range(-2 * points[-1], 2 * points[-1] + 1))
        assert actual <= bound

    diffs = sorted(z - x for x, z in combinations(points, 2))
    assert len(set(diffs)) == len(diffs)
    bounds = range(1, points[-1] + 1) if full else set(points) | set(diffs)
    for h in bounds:
        a = bisect_right(points, h)
        p = bisect_right(diffs, h)
        assert (a - 1) * p <= 4 * h
    return sum(occurrences.values()), len(bounds)


def main():
    cases = 0
    records = 0
    difference_checks = 0
    for size in range(1, 16):
        for points in combinations(range(1, 16), size):
            if not b3(points):
                continue
            n, m = check(points, 2, full=True)
            cases += 1
            records += n
            difference_checks += m
    print(f"Checked all {cases} nonempty B3 subsets of [1,15].")
    for p in (11, 23, 47, 83):
        radix = 3 * p
        points = [1 + (a * radix + a * a % p) * radix + a**3 % p for a in range(p)]
        assert b3(points)
        n, m = check(points, 3, full=False)
        records += n
        difference_checks += m
    for r in range(1, 22):
        for t in range(1, 13):
            for n in range(2 * r + 1):
                lhs = Fraction(t, r) if n == 0 else min(Fraction(t, r), Fraction(1, n))
                assert lhs <= (1 + Fraction(t, r)) / (1 + n)
    print(f"Also checked four finite B3 blocks of 11, 23, 47, 83 elements.")
    print(f"{records:,} reduced ordered triples and {difference_checks:,} prefix "
          "difference bounds checked.")


if __name__ == "__main__":
    main()
