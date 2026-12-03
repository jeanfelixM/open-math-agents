"""Project isolated seed loci separately from the generic pin components."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path
import json
import sys
from curves import families, masks, z, w
from projection import build, records, factors, primitive, project_intersection, unit_factors


def reparam(sites, axis):
    if axis=="z": return sites
    if axis=="w": return [(j,i,s) for i,j,s in sites]
    if axis=="zw": return [(j,i-j,s) for i,j,s in sites]
    raise ValueError(axis)


def block(n, tri, axis):
    families[n]=reparam(families[n],axis)
    try:
        return project_triangle(n,tri)
    finally:
        # A pool process can handle other blocks of the same axis.
        if axis=="w":
            families[n]=[(j,i,s) for i,j,s in families[n]]
        elif axis=="zw":
            families[n]=[(j+i,i,s) for i,j,s in families[n]]


def project_triangle(n, tri):
    _, _, _, _, _, taboo = build(n, True)
    points = defaultdict(set)
    curves = defaultdict(set)
    count = 0
    for seed, norm, gates, bad, _, _ in records(n, True):
        if seed[0] != tri:
            continue
        count += 1
        initial = [norm] if norm else gates[0]
        for q in {q for p in initial for q in factors(primitive(p))} - taboo:
            if any(not f % q for f in bad):
                continue
            if q.degree(z) == 0:
                # This includes genuine vertical components on their one
                # projection, so they will be tested just like isolated cases.
                for h in unit_factors(q.drop(z)):
                    points[str(h)].add(seed)
                continue
            support = project_intersection(q, gates)
            if support is None:
                curves[str(q)].add(seed)
            else:
                for h in support:
                    points[str(h)].add(seed)
        if count % 128 == 0:
            print("triple", n, tri, count, "factors", len(points), flush=True)
    return points, curves


def main(n, threads, output, axis="z"):
    from fibers import read_poly
    from curves import R
    k = 7
    triangles = masks(reparam(families[n],axis), k)
    points = defaultdict(set)
    curves = defaultdict(set)
    with ProcessPoolExecutor(threads) as pool:
        jobs = {pool.submit(block, n, tri, axis): tri for tri in triangles}
        for job in as_completed(jobs):
            unique, persistent = job.result()
            for h, seeds in unique.items(): points[h] |= seeds
            for q, seeds in persistent.items(): curves[q] |= seeds
            print("completed triple", n, jobs[job], len(unique), len(persistent), flush=True)
    polys = {name: R.from_expr(read_bivariate(name)) for name in curves}
    crossings = set()
    for p, q in combinations(polys.values(), 2):
        resultant = p.resultant(q)
        assert resultant
        crossings.update(str(h) for h in unit_factors(resultant))
    # M is the maximum number of *geometrically distinct* generic pin
    # functions on one rational component, established in curve-pins.py.
    cap = {0: 2, 2: 3}[n]
    all_curves = set().union(*curves.values())
    critical = {h for h, seeds in points.items() if len(seeds) >= 10-cap} | crossings
    data = {"row":n, "axis":axis, "curves":len(curves), "crossing_factors":sorted(crossings),
            "critical":{h:sorted(points[h] | all_curves) for h in sorted(critical)}}
    # The checkpoint is optional. Refuse to replace a prior result.
    if output:
        with Path(output).open("x", encoding="utf-8") as file:
            json.dump(data, file, separators=(",", ":"))
    print("checked low projection", n, "components", len(curves), "crossing factors",
          len(crossings), "critical factors", len(critical), "degrees",
          sorted(Counter(read_poly(h).degree() for h in critical).items()), flush=True)
    return data


def read_bivariate(s):
    from sympy import sympify, symbols
    a, b = symbols("z w")
    return sympify(s, locals={"z": a, "w": b})


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv)>3 else None,
         sys.argv[4] if len(sys.argv)>4 else "z")
