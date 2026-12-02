"""Enumerate all seven-collinear, eight-distance cores and their possible pins."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd


def shapes():
    for diameter in range(6,11):
        for middle in combinations(range(1,diameter),5):
            sites = (0, *middle, diameter)
            if gcd(*sites) == 1 and sites <= tuple(diameter-a for a in reversed(sites)):
                yield sites


def matching_pins(sites, budget=8):
    chords = {b-a for a,b in combinations(sites,2)}
    old = {d*d for d in chords}
    if len(old) > budget:
        return None
    pins = {}
    for a,b in combinations(sites,2):
        for u,v in product(old,repeat=2):
            x = Fraction(u-v+b*b-a*a, 2*(b-a))
            y2 = u-(x-a)**2
            if y2 <= 0 or (x,y2) in pins:
                continue
            extra = frozenset((x-c)**2+y2 for c in sites) - old
            if len(old)+len(extra) <= budget:
                pins[x,y2] = extra
    return old,pins


if __name__ == '__main__':
    from collections import Counter
    types = Counter()
    max_candidates = Counter()
    for sites in shapes():
        result = matching_pins(sites)
        if result is None:
            continue
        old,pins = result
        types[len(old)] += 1
        max_candidates[len(old)] = max(max_candidates[len(old)], 2*len(pins))
        if pins:
            print(sites,len(old),2*len(pins), sorted(set(tuple(sorted(v)) for v in pins.values())))
    print('Shapes by number of old lengths:',sorted(types.items()))
    print('Maximum individually eligible pins:',sorted(max_candidates.items()))
