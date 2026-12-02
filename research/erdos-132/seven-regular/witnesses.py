"""Realize the individual host maxima with sums and differences of phases."""
from itertools import combinations,combinations_with_replacement
from sympy import QQ

from completions import collect
from regular7 import build,field,masks


def run(m,goal):
    shapes=masks(m)
    ar,sites,chord,base,axes=build(m,min(b.bit_count() for _,b in shapes))
    high=min(b.bit_count() for _,b in shapes)>=6
    _,g=field(m,not high)
    order=m if high else 2*m
    phases=[(pow(g,i,ar.p),pow(g,-i,ar.p)) for i in range(order)]
    # Even hosts already include negatives. Odd hosts above ten do not arise here.
    tagged={(0,0):()}
    for size in (2,3) if m in (8,9) else (2,):
        for indices in combinations_with_replacement(range(order),size):
            w=tuple(sum(phases[i][k] for i in indices)%ar.p for k in (0,1))
            if w not in tagged and ar.mul(*w)!=1: tagged[w]=indices
    K=QQ.cyclotomic_field(order)
    W=[K.unit**i for i in range(order)]
    step=order//m
    for ix,b in shapes:
        core=[sites[i] for i in ix]
        old={ar.dist(x,y) for x,y in combinations(core,2)}
        for pts,S in collect(ar,core,old,tagged,goal):
            polar=[(W[step*i],W[-step*i]) for i in ix]
            for w in pts:
                tag=tagged[w]
                if not tag:
                    polar.append((K.zero,K.zero))
                    continue
                z,y=sum((W[i] for i in tag),K.zero),sum((W[-i] for i in tag),K.zero)
                assert z*y!=K.one
                polar.append((z,y))
            L={(z-x)*(y-v) for (z,y),(x,v) in combinations(polar,2)}
            if K.zero not in L and len(L)<=8:
                print(m,ix,[tagged[w] for w in pts],len(L),flush=True)
                return True
    print(m,'no sum/difference-of-two-phases witness',flush=True)
    return False


if __name__=='__main__':
    for m,goal in ((7,3),(8,4),(9,4),(10,4),(18,2),(24,2),(30,2)):
        assert run(m,goal)
