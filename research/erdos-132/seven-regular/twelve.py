"""Reconstruct the five off-circle points and verify all distances over Q(zeta_12)."""
from itertools import combinations,product
from collections import Counter

from sympy import QQ

from regular7 import build, masks
from completions import collect


def run():
    m=12
    ar,sites,chord,base,axes=build(m,6)
    K=QQ.cyclotomic_field(m)
    W=[K.unit**i for i in range(m)]
    lifts={(0,0):(K.zero,K.zero,'0')}
    for i in range(m):
        for j in range(i,m):
            pt=tuple(ar.add(x,y) for x,y in zip(sites[i],sites[j]))
            if pt!=(0,0): lifts[pt]=(W[i]+W[j],W[-i]+W[-j],(i,j))
    ratios=[]
    for ix,b in masks(m):
        core=[sites[i] for i in ix]
        old={ar.dist(x,y) for x,y in combinations(core,2)}
        for group,S in collect(ar,core,old,base,5):
            exact=[(W[i],W[-i]) for i in ix]
            addition=[lifts[q] for q in group]
            exact.extend((x,y) for x,y,e in addition)
            assert all(x*y!=K.one for x,y,e in addition)
            L=Counter((x-v)*(y-w) for (x,y),(v,w) in combinations(exact,2))
            assert len(L)==8 and K.zero not in L
            # Test every possible extra site, using three noncollinear anchors.
            h,i,j=exact[:3]
            A,B=i[1]-h[1],i[0]-h[0]
            C,D=j[1]-h[1],j[0]-h[0]
            det=A*D-B*C
            assert det
            for a,b,c in product(L,repeat=3):
                x=((a-b)*D-(a-c)*B)/det
                y=(A*(a-c)-C*(a-b))/det
                assert any((x-v)*(y-w) not in L for v,w in exact)
            ratio=next(x for x,y in L.items() if y==14)/next(x for x,y in L.items() if y==23)
            print('core',ix,'sites',sorted([r for x,y,r in addition],key=str),
                  'multiplicities',sorted(L.values()),'ratio coefficients',ratio.to_list())
            ratios.append(ratio)
    root3=W[1]+W[-1]
    assert root3*root3==K(3)
    assert ratios==[K(2)+root3,K(2)-root3]


if __name__=='__main__': run()
