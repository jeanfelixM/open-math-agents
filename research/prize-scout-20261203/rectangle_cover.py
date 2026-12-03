"""Certify inserted pairs on all 33 verticals by open ordinate rectangles.

Run `python -B rectangle_cover.py 26` for one removal or supply several indices.
Pass `--check rectangle-cover.json` to compare against the stored result.
For the independent 35-triple check, add `--all-triples` and select removal 26.
The output contains the deterministic digest of the successful cover leaves.
Rectangle index ranges are half open. The only omitted points are forbidden
general-position failures. Results cover these verticals and no others.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
from time import perf_counter

import heptagon_pilot as hp


class Chart:
    def __init__(self, anchors, x1, x2, left, right, witnesses, counts, digest,
                 all_triples=False):
        self.anchors = anchors
        self.x1, self.x2 = x1, x2
        self.left, self.right = left, right
        self.x = [p[0] for p in anchors] + [x1, x2]
        self.y = [p[1] for p in anchors] + [0, 0]
        self.terms = {}
        self.recent = list(witnesses)
        self.counts, self.digest = counts, digest
        self.counterexample = None
        self.all_triples = all_triples

    def conditions(self, w):
        """Compress the seven consecutive left turns to halfplanes.

        A cyclic polygon with strict left turns rotates its edge directions by
        positive increments smaller than pi. The fixed abscissae tell how often
        it crosses from a rightward to a leftward edge, ignoring vertical
        edges. Each such switch counts one upward vertical direction. Exactly
        one switch forces total turn 2*pi. Each edge then supports all other
        vertices strictly on its left: starting at that edge, the projection
        onto its left normal increases and then decreases back to zero.
        """
        if w in self.terms:
            return self.terms[w]
        lo = [None, None]
        hi = [None, None]
        mixed = []
        x, y = self.x, self.y
        length = len(self.anchors)
        if self.all_triples:
            triples = combinations(w, 3)
        else:
            steps = [x[w[(i+1)%7]]-x[w[i]] for i in range(7)]
            signs = [s > 0 for s in steps if s]
            if sum(s != signs[i-1] for i,s in enumerate(signs)) != 2:
                self.terms[w] = None
                return None
            triples = ((w[i],w[(i+1)%7],w[(i+2)%7]) for i in range(7))
        for i,j,k in triples:
            coef = [0, 0]
            const = 0
            for idx, weight in ((i,x[k]-x[j]), (j,x[i]-x[k]), (k,x[j]-x[i])):
                if idx < length:
                    const += weight*y[idx]
                else:
                    coef[idx-length] = weight
            a,b = coef
            if a and b and self.x1 == self.x2:
                # This expression is b*(y2-y1). The domain is ordered here.
                assert a == -b and const == 0
                if b <= 0:
                    self.terms[w] = None
                    return None
            elif a and b:
                mixed.append((a,b,const))
            elif a or b:
                dim = 0 if a else 1
                coefficient = a or b
                bound = Q(-const, coefficient)
                if coefficient > 0:
                    lo[dim] = hp.intersect_lower(lo[dim], bound)
                else:
                    hi[dim] = hp.intersect_upper(hi[dim], bound)
            elif const <= 0:
                self.terms[w] = None
                return None
        ret = (lo, hi, mixed)
        self.terms[w] = ret
        return ret

    def covers(self, w, bounds):
        terms = self.conditions(w)
        if terms is None:
            return False
        lo, hi, mixed = terms
        for dim in (0, 1):
            lower, upper = bounds[dim]
            if lo[dim] is not None and (lower is None or lower < lo[dim]):
                return False
            if hi[dim] is not None and (upper is None or upper > hi[dim]):
                return False
        for a,b,c in mixed:
            l = bounds[0][int(a<0)]
            r = bounds[1][int(b<0)]
            if l is None or r is None or a*l+b*r+c < 0:
                return False
        # All surviving ordinates lie strictly inside the bounding box.
        # A nonconstant affine function attaining zero on a bounding corner
        # is therefore strictly positive throughout the open box.
        return True

    def note(self, data):
        self.digest.update((str((self.x1,self.x2,*data))+"\n").encode("ascii"))

    def witness(self, y1, y2):
        points = self.anchors + [(self.x1,y1),(self.x2,y2)]
        for w in self.recent:
            if hp.convex_witness(points, w):
                return w
        self.counts["polygon_searches"] += 1
        w = hp.find_seven(points)
        if w is None:
            self.counterexample = [(x,str(y)) for x,y in points]
            return None
        assert hp.convex_witness(points, w)
        self.recent = [w] + self.recent[:11]
        return w

    def sample(self, l, u, r, v):
        i = (l+u-1)//2
        j = (r+v-1)//2
        if self.x1 == self.x2:
            i = min(i, v-1)
            j = max(j, i)
        a = hp.mid(*self.left[i])
        b = hp.mid(*self.right[j])
        if self.x1 == self.x2:
            if i == j:
                b = hp.mid(a, self.right[j][1])
        else:
            # One-point intervals already avoid every anchor-pair line.
            # Avoid the at most 31 further lines through the new point.
            forbidden = {y+Q(self.x2-x,self.x1-x)*(a-y) for x,y in self.anchors}
            while b in forbidden:
                b = hp.mid(b, self.right[j][1])
        return a,b

    def cover(self, l, u, r, v):
        if self.x1 == self.x2 and l >= v:
            return True
        self.counts["blocks_visited"] += 1
        bounds = ((self.left[l][0], self.left[u-1][1]),
                  (self.right[r][0], self.right[v-1][1]))
        for w in self.recent:
            if self.covers(w, bounds):
                self.counts["rectangle_witnesses"] += 1
                self.note(("box",l,u,r,v,w))
                return True
        w = self.witness(*self.sample(l,u,r,v))
        if w is None:
            return False
        if self.covers(w, bounds):
            self.counts["rectangle_witnesses"] += 1
            self.note(("box",l,u,r,v,w))
            return True
        if u-l == v-r == 1:
            if self.x1 == self.x2:
                # Every anchor-anchor-point sign is constant on its interval,
                # every anchor-point-point sign on the ordered half.
                self.counts["ordered_singletons"] += 1
                self.note(("ordered",l,r,w))
                return True
            self.counts["arrangement_singletons"] += 1
            for (_,a),(_,b) in hp.representatives(
                    self.anchors,self.x1,self.x2,self.left[l],self.right[r]):
                w = self.witness(a,b)
                if w is None:
                    return False
                self.counts["arrangement_chambers"] += 1
                self.note(("chamber",l,r,a,b,w))
            return True
        if u-l >= v-r:
            m = (l+u)//2
            return self.cover(l,m,r,v) and self.cover(m,u,r,v)
        m = (r+v)//2
        return self.cover(l,u,r,m) and self.cover(l,u,m,v)


def run(removed, progress=False, all_triples=False):
    started = perf_counter()
    old = [(2*x,y) for x,y in hp.construction(6,6)]
    assert len(old) == 32 and hp.find_seven(old) is None
    anchors = [p for i,p in enumerate(old) if i!=removed]
    cones, hexagons = hp.hexagon_cones(anchors)
    slices = [(x,hp.vertical_slice(anchors,cones,x)[1]) for x in range(-1,64,2)]
    counts = Counter()
    digest = sha256()
    recent = []
    example = None
    for i,(x1,left) in enumerate(slices):
        if not left:
            continue
        for x2,right in slices[i:]:
            if not right:
                continue
            counts["vertical_pairs"] += 1
            counts["one_point_cell_pairs"] += (len(left)*len(right) if x1!=x2
                                               else len(left)*(len(left)+1)//2)
            chart = Chart(anchors,x1,x2,left,right,recent,counts,digest,all_triples)
            if not chart.cover(0,len(left),0,len(right)):
                example = chart.counterexample
                break
            recent = chart.recent[:8]
        if example is not None:
            break
        if progress:
            print(f"removal {removed}, x={x1}, {counts['blocks_visited']} blocks, "
                  f"{perf_counter()-started:.1f} s", file=sys.stderr, flush=True)
    return {"removed":removed, "hexagons":hexagons, "all_verticals":len(slices),
            "nonempty_verticals":sum(bool(v) for x,v in slices),
            "one_point_survivors":sum(len(v) for x,v in slices), "counts":dict(counts),
            "counterexample":example, "leaf_certificate_sha256":digest.hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("indices", type=int, nargs="+", choices=range(32))
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--all-triples", action="store_true")
    parser.add_argument("--check", type=Path)
    args = parser.parse_args()
    rows = [run(i,args.progress,args.all_triples) for i in args.indices]
    if args.check:
        results = json.loads(args.check.read_text(encoding="utf-8"))
        key = "all_triples_crosscheck" if args.all_triples else "runs"
        recorded = {row["removed"]:row for row in results[key]}
        if not all(row == recorded.get(row["removed"]) for row in rows):
            raise SystemExit("Certificate differs")
        print("Certificate reproduced")
    else:
        print(json.dumps(rows, indent=2))
