"""List all possible one-dimensional pin components and bound the residuals."""
from collections import Counter,defaultdict
from itertools import combinations
import sys
from curves import compute,z,w
from projection import build,records,primitive,factors


def degree(p):
    return max((i+j for i,j in p),default=0)


def main(n):
    selected=set()
    for rev in (False,True):
        generic,seen=compute(n,rev,11)
        assert not generic
        selected|=set().union(*seen.values()) if seen else set()
    *_,taboo=build(n,False)
    genuine=defaultdict(set)
    isolated=0
    for seed,F,gates,bad,_,_ in records(n,False):
        initial=[F] if F else gates[0]
        initial={primitive(q) for q in initial}
        # A component from the initial row which is not an entire solution
        # curve meets some non-identically-zero palette product. Bezout
        # bounds its isolated points by degree times maximum row degree.
        others=gates if F else gates[1:]
        maxdeg=max((sum(degree(primitive(q)) for q in set(row)) for row in others),default=0)
        isolated+=sum(map(degree,initial))*maxdeg
        if seed not in selected:continue
        for q in {q for p in initial for q in factors(p)}-taboo:
            if any(not B%q for B in bad):continue
            if any(all(v%q for v in row) for row in gates): continue
            # At any infinite set of unit-torus points the complex conjugate
            # reciprocal must vanish identically on this component.
            a,b=q.degree(z),q.degree(w)
            mirror=q.ring.from_dict({(a-i,b-j):v for (i,j),v in q.items()})
            # Include non-self-reciprocal curves as well: a finite unit point
            # could still occupy several distinct algebraic components.
            genuine[q].add(seed)
    incidence=sum(p.degree(z)*q.degree(w)+p.degree(w)*q.degree(z) for p,q in combinations(genuine,2))
    print("catalog",n,"candidate records",len(selected),"genuine complex curve count",len(genuine),
          "record counts",sorted(Counter(map(len,genuine.values())).items()),
          "isolated bound",isolated,"curve-crossing bound",incidence,
          "total",isolated+incidence,flush=True)
    print("components",n,sorted((str(q),len(u)) for q,u in genuine.items()),flush=True)
    return genuine


if __name__=="__main__":
    for n in map(int,sys.argv[1:]): main(n)
