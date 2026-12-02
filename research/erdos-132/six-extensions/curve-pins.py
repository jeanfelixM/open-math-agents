"""Coalesce trilateration seeds giving the same pin on a component."""
from collections import Counter, defaultdict
from itertools import combinations
import sys
from catalog import main as components, degree
from projection import z, w, records, primitive


def check(n):
    support = components(n)
    inverse = defaultdict(set)
    for q, seeds in support.items():
        for seed in seeds:
            inverse[seed].add(q)
    points = defaultdict(list)
    isolated = 0
    for seed, norm, gates, (den, x, y, _), _, _ in records(n, False):
        initial = [norm] if norm else gates[0]
        start = {primitive(q) for q in initial}
        others = gates if norm else gates[1:]
        bound = max((sum(degree(primitive(q)) for q in set(row))
                     for row in others), default=0)
        isolated += sum(map(degree, start)) * bound
        for q in inverse[seed]:
            if any(not (x * d - a * den) % q and not (y * d - b * den) % q
                   for a, b, d in points[q]):
                continue
            points[q].append((x, y, den))
    crossing = sum(p.degree(z) * q.degree(w) + p.degree(w) * q.degree(z)
                   for p, q in combinations(support, 2))
    weighted_crossing = sum((p.degree(z) * q.degree(w) + p.degree(w) * q.degree(z))
                            * min(len(points[p]), len(points[q]))
                            for p, q in combinations(support, 2))
    distribution = Counter(map(len, points.values()))
    worst = max(distribution, default=0)
    print("rational pin counts per curve", n, sorted(distribution.items()),
          "isolated incidence sum bound", isolated, "pair crossings", crossing,
          "unweighted parameter bound", isolated // (10-worst) + crossing,
          "weighted pair sum", weighted_crossing, "parameter bound",
          (isolated + weighted_crossing) // (10-worst), flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        check(int(arg))
