"""Compatibility of all pins against ten of the twelve regular vertices."""

from itertools import combinations, permutations
from sympy import QQ


field = QQ.cyclotomic_field(24)
z = field.unit
one, zero = field.one, field.zero
powers = [z**j for j in range(24)]
cosines = [powers[j] + powers[-j] for j in range(24)]
old = frozenset(2-cosines[2*j] for j in range(1,7))


def radial_options(parity):
    u = [cosines[(2*i-parity) % 24] for i in range(12)]
    slopes = set()
    for x, y in combinations(set(u), 2):
        for a,b in permutations(old, 2):
            slopes.add((b-a)/(x-y))
    for r in slopes - {one, -one, zero}:
        labels = [1+r*r-r*v for v in u]
        if sum(d in old for d in labels) >= 6:
            yield r


def squared_distance(first, second):
    return (first[0]-second[0])*(first[1]-second[1])


def main():
    options = [tuple(radial_options(parity)) for parity in (0,1)]
    print('signed radii giving six hits on the complete polygon:', list(map(len,options)))
    expected = {1:(-1,-3,-5), 3:(-1,-3,5), 5:(-1,3,-5)}
    radial = {s*j:s*cosines[j] for j in (1,3,5) for s in (-1,1)}
    assert not options[0] and set(options[1]) == set(radial.values())
    all_pins = [((zero,zero), None)]
    for a in range(12):
        for r in options[a%2]:
            all_pins.append(((r*powers[a],r*powers[-a]), (a,r)))
    assert len({point for point,_ in all_pins}) == len(all_pins)
    for hole in range(1,7):
        core = [(powers[2*i],powers[-2*i]) for i in range(12) if i not in (0,hole)]
        pins = []
        retained = set()
        for point,key in all_pins:
            extra = {squared_distance(point,v) for v in core} - old
            if len(extra) <= 2:
                pins.append((point,extra))
                retained.add(key)
        assert retained == {None} | {(hole,radial[k]) for k in expected.get(hole,())}
        for (point,extra),(other,rest) in combinations(pins,2):
            possible = len((extra | rest | {squared_distance(point,other)})-old) <= 2
            assert possible == ((zero,zero) in (point,other))
        def largest(indices,chosen,extra):
            best = len(chosen)
            for idx,i in enumerate(indices):
                point, labels = pins[i]
                needed = extra | labels | {squared_distance(point,pins[j][0]) for j in chosen}
                needed -= old
                if len(needed) <= 2:
                    best = max(best,largest(indices[idx+1:],chosen+[i],needed))
            return best
        maximum = largest(list(range(len(pins))),[],set())
        print('hole separation, candidates, maximum extension:',hole,len(pins),maximum)
        assert maximum < 7


if __name__ == '__main__':
    main()
