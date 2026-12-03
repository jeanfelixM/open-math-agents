"""Rebuild the fixed-abscissa search from the saved coordinates and audit its counts.

Example: python -B verify_pilot.py heptagon-15.json --output geometry-audit.json
This uses no code from the search. Coordinates and all arrangement predicates are exact.
"""

import argparse
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, pairwise
from math import lcm
from pathlib import Path

from check_polygon import convex_k_gon, largest_convex_polygon


def intervals(cuts, lo=None, hi=None):
    cuts = sorted({c for c in cuts if (lo is None or lo < c) and (hi is None or c < hi)})
    return pairwise([lo, *cuts, hi])


def interior(lo, hi):
    if lo is None:
        return Fraction(0) if hi is None else hi - 1
    return lo + 1 if hi is None else (lo + hi) / 2


def line_height(x, a, b):
    return Fraction(a[1] * (b[0] - x) + b[1] * (x - a[0]), b[0] - a[0])


def orientation(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def supports_ccw(points, ring):
    return all(orientation(points[i], points[j], points[t]) > 0
               for i, j in zip(ring, ring[1:] + ring[:1]) for t in ring if t not in (i, j))


class HeptagonTest:
    def __init__(self):
        self.recent = []
        self.dp_calls = 0

    def __call__(self, points):
        # A remembered ring is reused only after all seven supporting lines
        # have been checked anew. Clear the denominators first for speed.
        scale = lcm(*(p[1].denominator for p in points))
        scaled = [(x, int(y * scale)) for x, y in points]
        for i, ring in enumerate(self.recent):
            if supports_ccw(scaled, ring):
                self.recent.insert(0, self.recent.pop(i))
                return True
        self.dp_calls += 1
        ring = convex_k_gon(scaled, 7)
        if ring is None:
            return False
        assert supports_ccw(scaled, ring)
        self.recent.insert(0, ring)
        self.recent = self.recent[:24]
        return True


def mixed_lines(anchors, x1, x2):
    lines = []
    for x, y in anchors:
        slope = Fraction(x2 - x, x1 - x)
        lines.append((slope, y * (1 - slope)))
    # These are necessarily singleton event heights at x1, since a common
    # line through both new points and two anchors is that anchor pair's line.
    crossings = set()
    for (m, b), (n, c) in combinations(lines, 2):
        if m != n:
            crossings.add((c - b) / (m - n))
    return lines, crossings


def mixed_cells(lines, x1, x2, rectangle):
    """Sweep the rectangle, deduplicating by the full mixed sign vector."""
    (left, right), (bottom, top) = rectangle
    cuts = {(edge - b) / m for m, b in lines for edge in (bottom, top) if edge is not None}
    signatures = set()
    for a, b in intervals(cuts, left, right):
        h = interior(a, b)
        crossings = sorted((m * h + c, i) for i, (m, c) in enumerate(lines))
        mask = 0
        active = []
        for value, i in crossings:
            if bottom is not None and value <= bottom:
                mask |= 1 << i
            elif top is None or value < top:
                active.append((value, i))
        low = bottom
        for high, idx in [*active, (top, None)]:
            if mask not in signatures:
                signatures.add(mask)
                yield (x1, h), (x2, interior(low, high))
            if idx is not None:
                mask |= 1 << idx
            low = high


def vertical_pair(x, first, second):
    low, high = first
    if first != second:
        return (x, interior(low, high)), (x, interior(*second))
    pivot = interior(low, high)
    return (x, interior(low, pivot)), (x, interior(pivot, high))


def rebuild(task):
    original, removed, abscissae, diagonal = task
    full = [tuple(p) for p in original]
    assert len(full) == 32
    assert [x for x, _ in full] == list(range(0, 64, 2))
    assert all(orientation(a, b, c) for a, b, c in combinations(full, 3))
    assert len(largest_convex_polygon(full)) == 6
    anchors = [p for i, p in enumerate(full) if i != removed]
    assert abscissae == list(range(-1, 64, 2))
    one = HeptagonTest()
    safe = {}
    events = {}
    total = 0
    for x in abscissae:
        ys = {line_height(x, a, b) for a, b in combinations(anchors, 2)}
        events[x] = ys
        for bounds in intervals(ys):
            total += 1
            if not one(anchors + [(x, interior(*bounds))]):
                safe.setdefault(x, []).append(bounds)
    two = HeptagonTest()
    rooms = Counter()
    good = 0
    for x1, x2 in combinations(safe, 2):
        lines, crossings = mixed_lines(anchors, x1, x2)
        assert crossings <= events[x1]
        for left in safe[x1]:
            for right in safe[x2]:
                for p, q in mixed_cells(lines, x1, x2, (left, right)):
                    rooms[x1, x2] += 1
                    if not two(anchors + [p, q]):
                        good += 1
    if diagonal:
        for x, bounds in safe.items():
            for first, second in combinations_with_replacement(bounds, 2):
                p, q = vertical_pair(x, first, second)
                assert p[1] < q[1]
                rooms[x, x] += 1
                if not two(anchors + [p, q]):
                    good += 1
    counts = [[x, y, v] for (x, y), v in sorted(rooms.items())]
    return dict(removed_index=removed, seed_sites=len(full),
                seed_largest_convex_subset=6, singleton_cells_tested=total,
                singleton_cells_without_heptagon=sum(map(len, safe.values())),
                singleton_cells_per_surviving_abscissa={x:len(v) for x,v in safe.items()},
                singleton_new_dynamic_programs=one.dp_calls,
                two_point_cells_tested=sum(rooms.values()),
                two_point_cells_without_heptagon=good, two_point_new_dynamic_programs=two.dp_calls,
                same_abscissa_cells=sum(v for (x, y), v in rooms.items() if x == y),
                two_point_cells_per_abscissa_pair=counts)


def compare(out, report):
    assert out['removed_index'] == report['removed_index']
    assert out['singleton_cells_tested'] == report['slice_cells']
    assert {str(x): v for x, v in out['singleton_cells_per_surviving_abscissa'].items()} == report['feasible_slices']
    assert out['two_point_cells_per_abscissa_pair'] == sorted(report['pair_counts'])
    assert out['two_point_cells_tested'] == report['surviving_pair_cells']
    assert out['two_point_cells_without_heptagon'] == len(report['counterexamples'])


def audit(report):
    diagonal = any(a == b for a, b, _ in report['pair_counts'])
    out = rebuild((report['original'], report['removed_index'], report['abscissae'], diagonal))
    compare(out, report)
    return out


def audit_all(reports, workers):
    indices = [row['removed_index'] for row in reports]
    assert indices and len(set(indices)) == len(indices) and set(indices) <= set(range(32))
    assert all(r['original'] == reports[0]['original'] for r in reports)
    has_diagonals = any(x == y for r in reports for x, y, _ in r['pair_counts'])
    if has_diagonals:
        for r in reports:
            assert {x for x, y, _ in r['pair_counts'] if x == y} == {int(x) for x in r['feasible_slices']}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        outcomes = sorted(pool.map(audit, reports), key=lambda r: r['removed_index'])
    return summarize(outcomes, reports[0]['abscissae'], has_diagonals)


def summarize(outcomes, abscissae, has_diagonals):
    fields = ['singleton_cells_tested', 'singleton_cells_without_heptagon',
              'two_point_cells_tested', 'same_abscissa_cells', 'two_point_cells_without_heptagon']
    return dict(removals=len(outcomes), abscissae=abscissae,
        same_abscissae_included=has_diagonals, totals={
        field: sum(r[field] for r in outcomes) for field in fields},
        columns=['removed_index', *fields], rows=[
            [r[field] for field in ['removed_index', *fields]] for r in outcomes])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    reports = json.loads(args.input.read_text(encoding='utf-8-sig'))
    result = audit_all(reports, args.workers) if isinstance(reports, list) else audit(reports)
    output = json.dumps(result, indent=2) + '\n'
    if args.output is None:
        print(output, end='')
    else:
        args.output.write_text(output, encoding='utf-8')
