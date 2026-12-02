"""Verify the repeated-radius contribution to cross-distance energy over Z²."""

from collections import Counter
from itertools import product
from random import Random


def radius(p):
    return p[0]**2 + p[1]**2


def verify(left, right):
    w = len(left)
    assert len(right) == w and set(left).isdisjoint(right)
    counts = Counter()
    radial = Counter()
    oriented = Counter()
    for (x, y), (a, b) in product(left, right):
        i, j = radius((x, y)), radius((a, b))
        d = (x-a)**2 + (y-b)**2
        counts[d] += 1
        radial[min(i, j), max(i, j), d] += 1
        oriented[i, j, d] += 1
    mass = w**2
    energy = sum(x*x for x in counts.values())
    matched = sum(x*x for x in radial.values())
    exactly_oriented = sum(x*x for x in oriented.values())
    left_cap = max(Counter(map(radius, left)).values())
    right_cap = max(Counter(map(radius, right)).values())
    assert mass**2 <= energy * len(counts)
    assert exactly_oriented <= matched <= energy
    assert matched <= 4 * min(left_cap, right_cap) * mass
    return matched > exactly_oriented, energy > matched


def main():
    rng = Random(132)
    grid = [(x,y) for x,y in product(range(-15, 16), repeat=2) if x or y]
    witnessed_swap = witnessed_distinct = 0
    for _ in range(250):
        points = rng.sample(grid, 2 * rng.randint(8, 70))
        swap, distinct = verify(points[::2], points[1::2])
        witnessed_swap += swap
        witnessed_distinct += distinct
    assert witnessed_swap and witnessed_distinct
    print(f"250 disjoint block pairs checked. Swapped radii occurred in {witnessed_swap}.")
    print(f"Collisions across distinct unordered radius pairs occurred in {witnessed_distinct}.")


if __name__ == "__main__":
    main()
