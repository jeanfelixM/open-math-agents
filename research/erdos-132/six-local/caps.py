"""Verify terminal capacities and the algebraic list of two-distance quartets."""

from itertools import combinations
import sympy as sp


def partitions(total, upper):
    if not total:
        yield ()
    for k in range(min(total,upper),0,-1):
        for rest in partitions(total-k,k):
            yield (k,)+rest


def quartets():
    t = sp.Symbol("t",real=True)
    edges = list(combinations(range(4),2))
    signatures = set()
    for mask in range(1,63):
        large = [e for i,e in enumerate(edges) if mask>>i & 1]
        # If there were a diameter triangle plus any further diameter edge,
        # the already-proved terminal diameter graph condition would fail at 3.
        # At 2 a triangle has been excluded in the rich branch by a pair count.
        if any(all(tuple(sorted(edge)) in large for edge in combinations(q,2))
               for q in combinations(range(4),3)):
            continue
        mat = sp.ones(5)
        mat[4,4]=0
        for i in range(4):
            mat[i,i]=0
        for i,j in edges:
            mat[i,j]=mat[j,i]=t if (i,j) in large else 1
        poly = sp.Poly(mat.det(),t)
        for root in set(poly.real_roots()):
            if root>1:
                signatures.add((len(large),sp.simplify(root)))
    assert signatures == {
        (1,sp.Integer(3)), (2,sp.Integer(2)),(2,2+sp.sqrt(3)),
        (3,(3+sp.sqrt(5))/2)}
    return signatures


if __name__ == "__main__":
    for s in range(4,10):
        p = list(partitions(17,s))
        pairs = lambda q:sum(k*(k-1)//2 for k in q)
        print("Cap",s,"maximum pairs",max(map(pairs,p)))
        if s in (6,8):
            threshold = {6:37,8:55}[s]
            survivors = [q for q in p if pairs(q)>=threshold]
            assert survivors == [{6:(6,6,5),8:(8,8,1)}[s]]
            print("  Only partition reaching",threshold,":",survivors[0])
    print("Triangle-free four-point diameter constraints:",sorted(quartets(),key=str))
