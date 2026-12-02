"""Verify the sharp construction and the stated pair-count bound exactly."""
from collections import Counter
from itertools import combinations
from math import comb


def squared(p,q):
    # x is rational integral here. The ordinate y is a+b*sqrt(2).
    x=p[0]-q[0]
    a=p[1]-q[1]
    b=p[2]-q[2]
    return x*x+a*a+2*b*b,2*a*b


def main():
    for n in range(17,85):
        points=[(x,0,0) for x in range(n-3)]+[(0,1,0),(-1,0,1),(1,0,1)]
        counts=Counter(squared(x,y) for x,y in combinations(points,2))
        assert {k:v for k,v in counts.items() if k[1]}=={(4,-2):2}
        assert n-2<=len(counts)
        assert sum(f>n for f in counts.values())<=2
        assert sum(f<=n for f in counts.values())>=n-4
        lower=n-3-(comb(n,2)-(n-3))//n
        assert lower==n//2-1<=sum(f<=n for f in counts.values())
    print('Checked 68 exact sharp examples and rare-count bounds at n=17,...,84.')


if __name__=='__main__': main()
