"""Integer lower certificates on the two parity classes. No numerical eigenvalues."""
from collections import defaultdict
from fractions import Fraction
from count import flip

def graph(H,d):
    # Queue word w (low bit at head), flag f (there has been a push).
    start,end=(((1,0),(1,0)) if d==0 else ((2,1),(3,0)))
    def adj(v):
        w,f=v
        h=w.bit_length()-1
        assert h%2==d
        yield flip(w),0  # one separator
        if h+2<=H:
            yield w+(3<<h),1  # two pushes
        if not f and h and (w&1)==d:
            yield (w>>1)+(1<<(h-1)),1 # pop then push
            if h>=2 and ((w>>1)&1)==d:
                yield w>>2,0
    def reachable(s,g):
        visit={s}
        todo=[s]
        while todo:
            for v in g(todo.pop()):
                if v not in visit:
                    visit.add(v)
                    todo.append(v)
        return visit
    V=reachable(start,adj)
    assert end in V
    pred=defaultdict(list)
    for u in V:
        for v in adj(u):pred[v].append(u)
    V &= reachable(end,lambda v:pred[v])
    ix={v:i for i,v in enumerate(sorted(V))}
    return [[ix[t] for t in adj(v) if t in V] for v in ix]

def bound(H,d,k=200):
    A=graph(H,d)
    u=[1]*len(A)
    def mul(u):
        return [sum(u[j] for j in row) for row in A]
    for _ in range(k):
        u=mul(u)
    v=mul(mul(u))
    # Largest rational with denominator 10^4 certified by this vector.
    from math import isqrt
    assert min(u)>0
    a=isqrt(min((y*10**8)//x for x,y in zip(u,v)))
    assert all(10**8*y>=a*a*x for x,y in zip(u,v))
    return H,d,len(A),k,a

if __name__=="__main__":
    print('H delta reachable_and_coaccessible steps lower_times_10000',flush=True)
    for H in range(2,17,2):
        for d in range(2):
            print(*bound(H+d,d),flush=True)
