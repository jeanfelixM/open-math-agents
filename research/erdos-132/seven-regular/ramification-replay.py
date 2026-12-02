"""Independent direct traversal of labeled-parent integer trees for seventeen sites."""

from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from math import comb


@cache
def splits(n):
    return [t for d in (1,2,3) for t in combinations_with_replacement(range(1,n+1),d)
            if sum(t)==n]


@cache
def mono(a,b):
    # One row degree sequence can spend at most C(b,2) column pairs.
    # A balanced degree multiset minimizes the cost at a fixed edge count.
    def maxside(rows,cols):
        used=edges=0
        for degree in range(cols):
            for _ in range(rows):
                if used+degree>comb(cols,2): return edges
                used+=degree
                edges+=1
        return edges
    return min(maxside(a,b),maxside(b,a))


@cache
def cross_ledger(parts):
    cross=sum(a*b for a,b in combinations(parts,2))
    cap=sum(mono(a,b) for a,b in combinations(parts,2))
    nonmono=sum(s>=2 for s in parts)>=2 or (len(parts)==3 and max(parts)>=3)
    return cross,cap,2 if nonmono else int(bool(cross))


def run():
    seen=set()
    def rec(current,path,used):
        if max(current)==2 or (current.count(3)==1 and current.count(2)==0 and max(current)==3):
            seen.add((path+(current,),used+1))
        for forest in product(*(splits(n) for n in current)):
            if max(map(len,forest))<3: continue
            costs=[cross_ledger(group) for group in forest]
            edges=sum(t for t,c,k in costs)
            cap=sum(c for t,c,k in costs)
            at_least=max(k for t,c,k in costs)
            kids=tuple(sorted(y for g in forest for y in g))
            for colors in range(at_least,8-used):
                if 18*colors<=edges<=colors*cap:
                    rec(kids,path+(current,),used+colors)
    rec((17,),(),0)
    outcome=Counter((len(path),colors) for path,colors in seen)
    assert outcome=={(4,6):4,(4,7):12,(4,8):6}
    for path,q in seen:
        roots,first,second,deep=path
        assert max(deep)==2
        def all_forests(P,Q):
            return (f for f in product(*(splits(n) for n in P))
                    if tuple(sorted(y for g in f for y in g))==Q)
        assert all(any(g.count(4)>=2 for g in f) for f in all_forests(first,second))
        for a,b,want in ((first,second,2),(second,deep,1)):
            for f in all_forests(a,b):
                if max(map(len,f))<3: continue
                costs=[cross_ledger(group) for group in f]
                edges=sum(t for t,c,k in costs)
                cap=sum(c for t,c,k in costs)
                possibilities=[k for k in range(max(k for t,c,k in costs),8)
                               if 18*k<=edges<=k*cap]
                assert set(possibilities)<={want}
    print('Independent ternary tree counts:',sorted(outcome.items()))


if __name__=='__main__': run()
