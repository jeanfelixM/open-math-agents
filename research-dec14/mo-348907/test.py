"""Independent enumeration of each side and tests of the maps in bijection.py."""
from itertools import combinations as choose, combinations_with_replacement as weak
from math import comb
from bijection import forward, backward, ascents, special

def paths(d,n):
    def generate(word, heights):
        if len(word)==d*n:
            yield word
        for i in range(d):
            if heights[i] < (heights[i+1] if i<d-1 else n):
                h = list(heights)
                h[i] += 1
                yield from generate(word+(i+1,), h)
    yield from generate((),[0]*d)

def left(d,n):
    for w in paths(d,n):
        for v in weak(range(n),d):
            yield w,v

def right(d,n):
    for q in paths(d,n-1):
        a = len(ascents(q))
        gaps = [i for i in range(len(q)+1) if i not in special(d,q)]
        assert len(gaps)==(d-1)*(n-1)-a
        for h in range(d+1):
            for H in choose(gaps,h):
                for v in weak(range(n+a+h),d-h):
                    yield q,H,v

def co(w):
    return sum(len(w)-t for t in ascents(w))

def check(d,n,up_to=None):
    if up_to is None:
        up_to=(d-1)*(n-1)
    L={x for x in left(d,n) if len(ascents(x[0])) <= up_to}
    R={x for x in right(d,n) if len(ascents(x[0]))+len(x[1]) <= up_to}
    num = len(L)
    kmax = 0
    for A in sorted(L,key=lambda x:(len(ascents(x[0])),x)):
        P,J = A
        Q,H,V = forward(d,n,*A)
        R.remove((Q,H,V))
        assert backward(d,n,Q,H,V)==A
        k = len(ascents(P))
        h = len(H)
        kmax=max(kmax,k)
        assert k==h+len(ascents(Q))
        rev = [g for g in reversed(range(len(Q)+1)) if g not in special(d,Q)]
        qexp = sum(rev.index(g) for g in H)-comb(h,2)
        assert co(P)+sum(J)==co(Q)+h*(n+k-1)+qexp+sum(V)
    assert not R
    print(d,n,kmax,num,flush=True)

if __name__=="__main__":
    print('d n max_ascents pairs')
    import sys
    for dims in [(2,1),(3,1),(2,2),(2,3),(3,2),(2,4),(2,5,3),(3,3,2),(4,2,2)]:
        check(*dims)
    if '--long' in sys.argv:
        check(2,5)
