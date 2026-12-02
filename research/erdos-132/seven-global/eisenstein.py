"""Combinatorial feasibility test for ternary valuation partitions of 17 sites."""

from functools import cache
from itertools import product, combinations
from math import comb


@cache
def options(m):
    return tuple([(m,)]+[(a,m-a) for a in range(1,m//2+1)]
                 +[(a,b,m-a-b) for a in range(1,m//3+1)
                   for b in range(a,(m-a)//2+1)])


@cache
def rectangles(a,b):
    def pairs(e,k):
        x,r=divmod(e,k)
        return (k-r)*comb(x,2)+r*comb(x+1,2)
    return max(e for e in range(a*b+1)
               if pairs(e,a)<=comb(b,2) and pairs(e,b)<=comb(a,2))


@cache
def edge_caps(group):
    cross=sum(x*y for x,y in combinations(group,2))
    upper=sum(rectangles(x,y) for x,y in combinations(group,2))
    if len(group)==3 and max(group)>=3: min_colors=2
    elif len(group)>=2 and group[-2]>=2:min_colors=2
    else: min_colors=int(cross>0)
    if upper:min_colors=max(min_colors,(cross+upper-1)//upper)
    return cross,upper,min_colors


@cache
def next_levels(parents):
    accepted={}
    for parts in product(*(options(s) for s in parents)):
        if all(len(x)<3 for x in parts):continue
        children=tuple(sorted(x for s in parts for x in s))
        total,cap,lb=zip(*(edge_caps(x) for x in parts))
        total,cap,lb=sum(total),sum(cap),max(lb)
        if cap<18 or total<18*lb:continue
        lo=max(lb,(total+cap-1)//cap)
        hi=total//18
        if lo<=hi:
            accepted.setdefault(children,set()).update(range(lo,hi+1))
    return accepted


def deepest(p):
    if max(p)>3 or max(p)==1:return False
    return max(p)==2 or (p.count(3)==1 and p.count(2)==0)


def sequences():
    found=set()
    def visit(path,labels):
        P=path[-1]
        if deepest(P):
            found.add((tuple(path),sum(labels)+1))
        for Q,counts in next_levels(P).items():
            for x in counts:
                if sum(labels)+x<=7:visit(path+[Q],labels+[x])
    visit([(17,)],[])
    return found


if __name__=="__main__":
    from collections import Counter
    models=sequences()
    counts=Counter((len(s),q) for s,q in models)
    print("counts by occupied levels and distinct labels",sorted(counts.items()))
    assert counts=={(4,6):4,(4,7):12,(4,8):6}
    print("surviving root sizes",sorted({s[1] for s,q in models}))
    for path,q in models:
        assert len(path)==4 and max(path[-1])==2
        assert next_levels(path[1])[path[2]]=={2}
        assert next_levels(path[2])[path[3]]=={1}
        # Confirm in every actual grouping capable of this transition that
        # some one parent contains two four-site children.
        eligible=0
        for parts in product(*(options(s) for s in path[1])):
            if tuple(sorted(x for s in parts for x in s))!=path[2]:continue
            eligible+=1
            assert any(s.count(4)>=2 for s in parts)
        assert eligible
    print("all surviving trees force two four-site children across a two-label level")
