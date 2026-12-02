"""Exhaust primitive eight-subsets through order 23 without an anchor-pair normalization."""

from itertools import combinations
from math import gcd
from pathlib import Path


def small():
    rows=[tuple(map(int,line.split())) for line in
          Path(__file__).with_name("models-8-40.txt").read_text(encoding="ascii").splitlines()]
    for m in range(8,24):
        stored=set()
        for n,r,*sites in rows:
            if n!=m: continue
            orbit={tuple(sorted(((a-origin)*u)%m for a in sites)) for origin in sites
                   for u in range(1,m) if gcd(u,m)==1}
            assert orbit.isdisjoint(stored)
            stored.update(orbit)
        chords=[min(d,m-d) for d in range(m)]
        candidates=0
        for tail in combinations(range(1,m),7):
            if gcd(m,*tail)!=1: continue
            sites=(0,*tail)
            labels={chords[b-a] for a,b in combinations(sites,2)}
            if len(labels)<=8:
                assert sites in stored,(m,sites)
                candidates+=1
        assert candidates==len(stored)
        print(m,candidates)


if __name__=="__main__":
    small()
