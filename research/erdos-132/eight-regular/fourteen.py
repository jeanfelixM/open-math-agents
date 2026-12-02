"""Verify the unique two-square equality case by integer arithmetic."""

from fractions import Fraction
from itertools import combinations,product


def squared(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2


def run():
    core=[(sx*x,sy*y) for sx,sy in product((-1,1),repeat=2) for x,y in ((1,2),(2,1))]
    old={squared(p,q) for p,q in combinations(core,2)}
    assert old=={2,4,10,16,18,20}
    pins={(0,0)}
    for i,j,h in combinations(core,3):
        A,B=2*(j[0]-i[0]),2*(j[1]-i[1])
        C,E=2*(h[0]-i[0]),2*(h[1]-i[1])
        D=A*E-B*C
        assert D
        for a,b,c in product(old,repeat=3):
            p=(Fraction((a-b)*E-(a-c)*B,D),Fraction(A*(a-c)-C*(a-b),D))
            if p not in core and squared(p,i)==a and len(old|{squared(p,v) for v in core})<=8:
                pins.add(p)
    radii=(-5,-3,-1,1,3,5)
    assert pins=={(0,0)}|{(j,0) for j in radii}|{(0,j) for j in radii}
    extremizers=set()
    for choice in combinations(pins,6):
        all_points=core+list(choice)
        ds={squared(p,q) for p,q in combinations(all_points,2)}
        if len(ds)<=8:
            assert ds==old|{8,26}
            extremizers.add(frozenset(choice))
    inner={(1,0),(-1,0),(0,1),(0,-1)}
    assert extremizers=={frozenset(inner|{(3*s,0),(0,3*t)}) for s,t in product((-1,1),repeat=2)}
    fives={frozenset(choice) for choice in combinations(pins,5)
           if len({squared(p,q) for p,q in combinations(core+list(choice),2)})<=8}
    assert len(fives)==20 and all(any(S<T for T in extremizers) for S in fives)
    representatives={min(tuple(sorted((s*p[a],t*p[1-a]) for p in S))
                         for s,t in product((-1,1),repeat=2) for a in (0,1)) for S in fives}
    assert len(representatives)==3
    print('13 candidate pins. Four six-pin completions, one class; 20 five-pin completions, three classes.')


if __name__=='__main__': run()
