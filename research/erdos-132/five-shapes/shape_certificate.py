"""Verify all exact-seven core shapes and the one-parameter exact-eight families."""

from itertools import combinations

from one_parameter import Fraction, normalize, seeds, subspaces
from line_cores import matching_pins
from six_sites import compatible_size


def verify(k):
    weight = 3 if k == 7 else 10
    lines, rational, remaining = subspaces(k)
    test = set(rational)
    max_uncaught = max_rational = 0
    large_roots = 0
    for anchors in lines:
        old, general, exceptional, _ = seeds(anchors)
        assert not general
        for polynomial, rows in exceptional.items():
            if len(polynomial) != 2:
                assert len(rows) < 6 * weight
                max_uncaught = max(max_uncaught, len(rows) // weight)
                continue
            large_roots += 1
            t = Fraction(-polynomial[0], polynomial[1])
            coordinates = tuple(sum(c*t**j for j, c in enumerate(p)) for p in anchors)
            shape = normalize(coordinates)
            if shape:
                test.add(shape)
    test = sorted(shape for shape in test if len({b-a for a,b in combinations(shape,2)}) == k)
    for shape in test:
        old, pins = matching_pins(shape)
        bound = compatible_size(pins, 8-k)
        max_rational = max(max_rational, bound)
        assert bound < 12, (shape, bound)
    print(f"{k} lengths: {len(lines)} one-parameter families, {large_roots} rational "
          f"linear-factor/shape pairs, {len(test)} isolated or exceptional rational shapes, "
          f"max {max_rational} off-line sites for rational shapes; other parameters "
          f"give at most {2*max_uncaught} sites. Remaining two-parameter families: {len(remaining)}.")


if __name__ == "__main__":
    verify(7)
    verify(8)
