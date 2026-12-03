"""Exact two-point extension search for an explicit 31-point planar configuration.

Run Python 3.10+ without third-party packages. JSON is written to standard output.
Abscissae are doubled, so the original sites have x=0,2,...,62.
"""
import argparse
import json
from fractions import Fraction as Q
from functools import cmp_to_key, lru_cache
from itertools import combinations


def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


@lru_cache(None)
def construction(cup, cap):
    if min(cup, cap) == 1:
        return ((0, 0),)
    choices = [(construction(a, cap), construction(cup, b))
               for a in range(1, cup) for b in range(1, cap) if a+b <= 6]
    left, right = max(choices, key=lambda lr: sum(map(len, lr)))
    size = len(left) + len(right)
    # All cross slopes exceed all slopes inside either child. By the
    # weighted-average property it suffices to dominate adjacent slopes.
    peak = max([0] + [v[1]-u[1] for child in (left, right)
                       for u, v in zip(child, child[1:])])
    lift = left[-1][1] + size * (peak+1)
    return left + tuple((x+len(left), y+lift) for x, y in right)


def hull(indices, orient):
    # Input indices are already ordered by x.
    def chain(order):
        stack = []
        for i in order:
            while len(stack) >= 2 and orient[stack[-2]][stack[-1]][i] <= 0:
                stack.pop()
            stack.append(i)
        return stack[:-1]
    return chain(indices) + chain(reversed(indices))


def hexagon_cones(points):
    n = len(points)
    orient = [[[cross(a, b, c) for c in points] for b in points] for a in points]
    assert all(orient[a][b][c] for a,b,c in combinations(range(n), 3))
    cones = set()
    convex = 0
    for sub in combinations(range(n), 6):
        poly = hull(sub, orient)
        if len(poly) == 6:
            convex += 1
            for i in range(6):
                # The directed edge a->b is the unique visible edge iff the
                # two incident edges stay invisible. Visible edges are cyclically contiguous.
                prev, a, b, after = (poly[(i+j) % 6] for j in (-1, 0, 1, 2))
                cones.add(((prev, a), (b, a), (b, after)))
    return sorted(cones), convex


def height(a, b, x):
    return a[1] + Q((b[1]-a[1])*(x-a[0]), b[0]-a[0])


def vertical_slice(points, cones, x):
    levels = {(i,j):height(points[i],points[j],x) for i,j in combinations(range(len(points)),2)}
    events = sorted(set(levels.values()))
    ranks = {y:i for i,y in enumerate(events)}
    count = len(events)+1
    full = (1 << count)-1
    masks = {}
    for (a,b), level in levels.items():
        below = (1 << (ranks[level]+1))-1
        masks[a,b], masks[b,a] = full^below, below
    covered = 0
    for u,v,w in cones:
        covered |= masks[u] & masks[v] & masks[w]
        if covered == full:
            break
    bounds = [None] + events + [None]
    return count, [(bounds[i], bounds[i+1]) for i in range(count) if not (covered>>i)&1]


def mid(lo, hi):
    if lo is None:
        return 0 if hi is None else hi-1
    return lo+1 if hi is None else (lo+hi)/2


def intersect_lower(old, value):
    return value if old is None else max(old, value)


def intersect_upper(old, value):
    return value if old is None else min(old, value)


def representatives(points, x1, x2, left, right):
    # Lines in the (y1,y2) plane through which a triple changes sign are
    # y2=m*y1+b for each fixed anchor. Two such lines can cross only at a
    # y1 boundary already present in the first vertical slice.
    lines = []
    for x,y in points:
        m = Q(x2-x, x1-x)
        lines.append((m, (1-m)*y))
    y = mid(*left)
    lines.sort(key=lambda t: t[0]*y+t[1])
    for bottom, top in zip([None]+lines, lines+[None]):
        lo, hi = left
        # Test bottom(y1)<right.hi and top(y1)>right.lo. Each is a
        # linear inequality in y1. Both slopes are nonzero.
        for line, bound, is_lower in [(bottom,right[1],False),(top,right[0],True)]:
            if line is None or bound is None:
                continue
            m,b = line
            cut = (bound-b)/m
            if is_lower == (m>0):
                lo = intersect_lower(lo,cut)
            else:
                hi = intersect_upper(hi,cut)
        if lo is not None and hi is not None and lo >= hi:
            continue
        a = mid(lo,hi)
        low, high = right
        if bottom:
            low = intersect_lower(low,bottom[0]*a+bottom[1])
        if top:
            high = intersect_upper(high,top[0]*a+top[1])
        assert low is None or high is None or low<high
        yield (x1,a), (x2,mid(low,high))


def same_abscissa(x, intervals):
    # The new points are unlabeled. Order them bottom to top. No anchor
    # has this abscissa, so their mutual ordering is the only mixed sign.
    for i,interval in enumerate(intervals):
        y = mid(*interval)
        yield (x,y), (x,mid(y,interval[1]))
        for other in intervals[i+1:]:
            yield (x,y), (x,mid(*other))


def find_seven(points):
    # Positive diagonal rescaling makes every orientation an integer.
    from math import lcm
    scale = lcm(*(Q(y).denominator for x,y in points))
    p = [(x,int(y*scale)) for x,y in points]
    ids = sorted(range(len(p)), key=lambda i:p[i])
    for i,origin in enumerate(ids[:-6]):
        around = sorted(ids[i+1:], key=cmp_to_key(lambda a,b: -cross(p[origin],p[a],p[b])))
        chains = {}
        for k,last in enumerate(around):
            for j,prev in enumerate(around[:k]):
                best = (origin,prev,last)
                for h in around[:j]:
                    if cross(p[h],p[prev],p[last]) > 0 and len(chains[h,prev])+1 > len(best):
                        best = chains[h,prev]+(last,)
                        if len(best) == 7:
                            return best
                chains[prev,last] = best
    return None


def convex_witness(points, witness):
    for i,a in enumerate(witness):
        b = witness[(i+1)%7]
        if any(cross(points[a],points[b],points[c])<=0 for c in witness if c not in (a,b)):
            return False
    return True


def run(removed):
    old = [(2*x,y) for x,y in construction(6,6)]
    assert len(old)==32 and find_seven(old) is None
    # Scaling the ordinates into integers inside find_seven assumes a common
    # x-coordinate lattice, as supplied by this experiment.
    anchors = [p for i,p in enumerate(old) if i!=removed]
    cones, hexagons = hexagon_cones(anchors)
    slices = {x:vertical_slice(anchors,cones,x) for x in range(-1,64,2)}
    survivors = {x:v for x,(_,v) in slices.items() if v}
    pairs = []
    counterexamples = []
    sample_points = []
    for x1,x2 in list(combinations(survivors,2)) + [(x,x) for x in survivors]:
        tests = 0
        recent = []
        candidates = same_abscissa(x1,survivors[x1]) if x1==x2 else (
            pq for left in survivors[x1] for right in survivors[x2]
            for pq in representatives(anchors,x1,x2,left,right))
        for p,q in candidates:
            pts = anchors + [p,q]
            tests += 1
            if len(sample_points)<12:
                sample_points.append([[x,str(y)] for x,y in (p,q)])
            if any(convex_witness(pts,w) for w in recent):
                continue
            w = find_seven(pts)
            if w is None:
                counterexamples.append([[x,str(y)] for x,y in pts])
            else:
                assert convex_witness(pts,w)
                recent = [w]+recent[:7]
        pairs.append([x1,x2,tests])
    return dict(removed_index=removed, original=old, convex_anchor_hexagons=hexagons,
                distinct_cones=len(cones), slice_cells=sum(n for n,v in slices.values()),
                abscissae=list(slices), feasible_slices={x:len(v) for x,v in survivors.items()},
                surviving_pair_cells=sum(row[2] for row in pairs), pair_counts=pairs,
                representative_samples=sample_points, counterexamples=counterexamples)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--remove',type=int,choices=range(32),default=15)
    args = parser.parse_args()
    print(json.dumps(run(args.remove),indent=2))
