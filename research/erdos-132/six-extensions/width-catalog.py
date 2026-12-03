"""List six-site, one-parameter circular templates from the torsion-width bound."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
import sys


def relation_rank(sites, order):
    seen = {}
    basis = {}
    prime = 257
    for i, (x, y) in enumerate(sites):
        for j, (u, v) in enumerate(sites):
            if i == j:
                continue
            key = x-u, (y-v) % order
            if key not in seen:
                seen[key] = i,j
                continue
            k,l = seen[key]
            row = [0]*6
            for h,sign in ((i,1),(j,-1),(k,-1),(l,1)):
                row[h] += sign
            for h in range(1,6):
                if row[h] % prime:
                    if h not in basis:
                        inv = pow(row[h],-1,prime)
                        basis[h] = [v*inv % prime for v in row]
                        break
                    scale = row[h]
                    row = [(a-scale*b) % prime for a,b in zip(row,basis[h])]
    return len(basis)


def enumerate_family(e, width):
    sites = [(x,y) for x in range(width+1) for y in range(e)]
    raw = set()
    def build(chosen, start, chords):
        if len(chosen) == 6:
            if chosen[-1][0]!=width or gcd(*(x for x,y in chosen))!=1:
                return
            if gcd(e, *(x*v-y*u for (x,y),(u,v) in combinations(chosen,2)))!=1:
                return
            raw.add(tuple(chosen))
            return
        for k in range(start,len(sites)-(5-len(chosen))):
            x,y = sites[k]
            values = set(chords)
            for u,v in chosen:
                dx,dy = x-u,(y-v)%e
                values.add((dx,dy if dx else min(dy,(-dy)%e)))
            if len(values)<=8:
                build(chosen+[sites[k]],k+1,values)
    build([(0,0)],1,set())
    # Consume all anchored copies of one abstract affine orbit together.
    accepted = []
    while raw:
        sites = raw.pop()
        orbit = set()
        for sign in (-1,1):
            for unit in range(e):
                if gcd(unit,e)!=1:
                    continue
                for shear in range(e):
                    points = [(x if sign==1 else width-x,(unit*y+shear*x)%e) for x,y in sites]
                    for x,offset in points:
                        if x==0:
                            orbit.add(tuple(sorted((a,(b-offset)%e) for a,b in points)))
        raw.difference_update(orbit)
        if relation_rank(sites,e)==4:
            accepted.append(min(orbit))
    return sorted(accepted)


def catalog():
    rows = []
    for e in range(1,17):
        for width in range(1,16//e+1):
            for sites in enumerate_family(e,width):
                ds = {(x-u,(y-v)%e) for x,y in sites for u,v in sites} - {(0,0)}
                count = len({min((x,y),(-x,(-y)%e)) for x,y in ds})
                rows.append((e,width,count,sites))
    return rows


if __name__ == "__main__":
    rows = catalog()
    assert Counter(k for e,w,k,s in rows) == {4:1,5:2,6:9,7:26,8:52}
    print("Templates:",len(rows),"by torsion / chords:",sorted(Counter((e,k) for e,w,k,s in rows).items()))
    if len(sys.argv)>1:
        lines = [" ".join([str(e),str(w),str(k)]+[f"{a}:{b}" for a,b in s]) for e,w,k,s in rows]
        Path(sys.argv[1]).write_text("\n".join(lines)+"\n",encoding="ascii")
