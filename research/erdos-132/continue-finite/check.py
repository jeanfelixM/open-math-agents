"""Check circle counting identities exactly in a cyclotomic number field.

Run with Python and SymPy. A point (u,v,j) means (u+iv)*zeta^j.
The scale of the marked circle is 65. Distances are compared as integral
coefficient vectors reduced modulo the cyclotomic polynomial.
"""

from collections import Counter, defaultdict
from itertools import combinations
from random import Random

from sympy import Poly, cyclotomic_poly, symbols


class CyclotomicCircle:
    def __init__(self, order):
        assert order % 4 == 0
        x = symbols("x")
        polynomial = Poly(cyclotomic_poly(order, x), x)
        modulus = [int(a) for a in reversed(polynomial.all_coeffs())]
        degree = polynomial.degree()
        one = (1,) + (0,) * (degree - 1)
        self.order = order
        self.one = one
        self.roots = []
        vector = one
        for _ in range(order):
            self.roots.append(vector)
            shifted = (0,) + vector
            vector = tuple(shifted[i] - shifted[-1] * modulus[i] for i in range(degree))
        assert vector == one and len(set(self.roots)) == order
        self.real = [self.trace(j) for j in range(order)]

    def trace(self, j):
        return tuple(a + b for a, b in zip(self.roots[j], self.roots[-j]))

    def embedding(self, point):
        u, v, j = point
        a = self.roots[j % self.order]
        b = self.roots[(j + self.order // 4) % self.order]
        return tuple(u * x + v * y for x, y in zip(a, b))

    def distance(self, p, q):
        u, v, j = p
        s, t, k = q
        real = u * s + v * t
        imag = v * s - u * t
        index = (j - k) % self.order
        a = self.real[index]
        b = self.real[(index + self.order // 4) % self.order]
        constant = u * u + v * v + s * s + t * t
        return tuple(constant * e - real * x - imag * y for e, x, y in zip(self.one, a, b))

    def orbit(self, point, reflected):
        u, v, _ = point
        signs = (1, -1) if reflected else (1,)
        return min(self.embedding((u, sign * v, j)) for sign in signs for j in range(self.order))


def check_case(field, core, other):
    sites = {field.embedding(p): p for p in other + core}
    points = list(sites.values())
    m, n = len(core), len(points)
    zero = field.embedding((0, 0, 0))
    one = tuple(65**2 * x for x in field.one)
    groups, cosets = defaultdict(list), defaultdict(list)
    for p in points:
        if field.embedding(p) != zero:
            groups[field.orbit(p, True)].append(p)
            cosets[field.orbit(p, False)].append(p)
    H = len(groups)
    assert len(cosets) <= 2 * H
    labels = Counter(field.distance(p, q) for p, q in combinations(points, 2))
    chords = {field.distance(p, q) for p, q in combinations(core, 2)}
    assert 2 * len(chords) >= m - 1
    pins = []
    for group in groups.values():
        p = group[0]
        distances = {field.distance(p, z) for z in core} - {zero}
        assert 2 * len(distances) >= m - 1
        pins.append((p[0]**2 + p[1]**2, distances))
    max_pinned = 0
    for (r, a), (s, b) in combinations(pins, 2):
        count = len(a & b)
        assert count <= (0 if r == s else 44)
        max_pinned = max(max_pinned, count)
    w = Counter(d for _, distances in pins for d in distances)
    assert H**2 * (m-1)**2 <= 4 * len(labels) * sum(v*v for v in w.values())
    off = [p for p in points if p[0]**2 + p[1]**2 != 65**2]
    saturated = {d for d in chords if labels[d] > n}
    cross = Counter()
    max_chords = 0
    for p in off:
        if field.embedding(p) == zero:
            continue
        for group in cosets.values():
            occ = Counter(field.distance(p, q) for q in group)
            seen = set(occ) & chords
            assert len(seen) <= 44 and all(occ[d] <= 2 for d in seen)
            max_chords = max(max_chords, len(seen))
        for q in points:
            label = field.distance(p, q)
            if label in saturated and label != one:
                cross[label] += 1
    assert all(cross[d] >= len(off) + 1 for d in saturated - {one})
    assert (len(off)+1) * (len(saturated)-1) <= len(off) * (4*44*H+1)

    radius_sources = defaultdict(set)
    for p, q in combinations(points, 2):
        radius_pair = tuple(sorted((p[0]**2 + p[1]**2, q[0]**2 + q[1]**2)))
        radius_sources[field.distance(p, q)].add(radius_pair)
    for d, count in labels.items():
        if count > n:
            sources = radius_sources[d]
            assert len(sources) >= 2 or any(u == 0 for u, _ in sources)
    return n, m, len(chords), len(saturated), sum(v <= n for v in labels.values()), max_pinned, max_chords


def run():
    print("order  n  core  chord_labels  rich_chords  all_rare  max_pin_overlap  max_coset_chords")
    rng = Random(132)
    for order in (12, 24, 36, 60, 84):
        field = CyclotomicCircle(order)
        polygon = [(65, 0, j) for j in range(order)]
        result = check_case(field, polygon, [(0, 0, 0)])
        assert result[2:5] == (order // 2, 1, order // 2 - 1)
        print(order, *result)
        for _ in range(3):
            core = rng.sample(polygon, order // 2 + rng.randrange(1, order // 2))
            mixed = [(0, 0, 0), (7, 11, 0), (11, 7, 1)]
            # The radii 65 and 130 and the two independent rational unit
            # phases (3+4i)/5 and (5+12i)/13 exercise reflected/mixed cosets.
            for u, v in ((39, 52), (39, -52), (25, 60), (130, 0), (78, 104), (50, -120)):
                mixed.extend((u, v, j) for j in rng.sample(range(order), order // 4))
            print(order, *check_case(field, core, mixed))


if __name__ == "__main__":
    run()
