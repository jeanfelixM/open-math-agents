"""Reproduce the rigid six-site chord table and its remaining small host orders."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


if __name__=="__main__":
    module = run_path(str(Path(__file__).with_name("oneparam-catalog.py")))
    counts = Counter()
    hosts = defaultdict(set)
    for m in range(6,33):
        for sites,k in module["samples"](m):
            dimension,_ = module["tangent"](m,sites)
            if dimension==0:
                counts[k] += 1
                hosts[k].add(m)
    assert counts=={3:2,4:5,5:15,6:38,7:58,8:90}
    assert hosts[3]=={6,7} and hosts[4]=={8,9}
    for k in sorted(counts):
        print(k,"chords:",counts[k],"affine cyclic orbits at conductors",sorted(hosts[k]))
