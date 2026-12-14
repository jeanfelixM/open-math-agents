"""Exact rational checks for asymmetric laws fair at several initial barriers.

The algebraic identity behind (2) is checked after clearing denominators.
Only Python's standard library is needed.
"""
from fractions import Fraction as Q


def poly(xs):
    return {i: Q(x) for i, x in enumerate(xs) if x}


def add(*args):
    out = {}
    for arg in args:
        for i, x in arg.items():
            out[i] = out.get(i, 0) + x
    return {i: x for i, x in out.items() if x}


def mul(*args):
    out = {0: Q(1)}
    for arg in args:
        new = {}
        for j, y in arg.items():
            for i, x in out.items():
                new[i+j] = new.get(i+j, 0) + x*y
        out = {i: x for i, x in new.items() if x}
    return out


def scale(p, x=1, shift=0):
    return {i+shift: x*y for i, y in p.items() if x*y}


def star(p):
    return {-i: x for i, x in p.items()}


def moment(p, m=1):
    return sum(i**m * x for i, x in p.items())


def solve(matrix, target):
    a = [row+[z] for row, z in zip(matrix, target)]
    for i, row in enumerate(a):
        s = row[i]
        a[i] = [x/s for x in row]
        for j, old in enumerate(a):
            if i != j:
                a[j] = [x-old[i]*y for x, y in zip(old, a[i])]
    return [row[-1] for row in a]


def law(h, r):
    # The gap to the perturbation makes q_j=q_{-j} for j<2h.
    # A zero at r cancels the remaining geometric sums.
    m = 4*h+3
    base = poly(r**k for k in range(m+1))
    u = scale(base, 1/sum(base.values()))
    v = add(u, scale(mul(poly([1, -2, 1]), poly([-r, 1])),
                     r**(2*h+3)*(1-r)**3 / 200, 2*h))
    assert moment(u)==moment(v) and sum(u.values())==sum(v.values())==1
    q = mul(u, star(v))
    sym = lambda i: q.get(i, 0)==q.get(-i, 0)
    assert all(sym(i) for i in range(2*h+1)) and not sym(2*h+1)
    L = mul(q, {-1: -1, 0: 2, 1: -1})
    c = 1/L[0]
    p = add({0: 1}, scale(L, -c))
    assert sum(p.values())==1 and min(p.values())>0 and p!=star(p)
    assert moment(p)==moment(p, 3)==0
    return p, u, v, c


def exits(p, n):
    sites = list(range(1-n, n))
    M = [[Q(i==j)-p.get(i-j, 0) for j in sites] for i in sites]
    g = dict(zip(sites, solve(M, [Q(i==0) for i in sites])))
    h = mul(g, p)
    A = {i-n: 2*x for i, x in h.items() if i>=n}
    B = {-i-n: 2*x for i, x in h.items() if i<=-n}
    return g, A, B


def check(p, u, v, c, n):
    G, A, B = exits(p, n)
    assert sum(A.values())==sum(B.values())==1 and moment(A)==moment(B)
    assert add({0: 2}, scale(A,-1,n),scale(star(B),-1,-n)) == \
           scale(mul(add({0:1},scale(p,-1)),G),2)
    U, V = star(u), star(v)
    # Multiply (2) by u* v* (1-z^{-1})².
    right = scale(mul(U,V,poly([1,-2,1]),
                 add(mul(v,star(G)),scale(mul(u,G),-1))),-2*c,-2)
    count = 0
    for t in (Q(0), Q(1,3), Q(1,2), Q(1)):
        L = add(scale(A,t),scale(B,1-t))
        R = add(scale(B,t),scale(A,1-t))
        rnum = add(scale(V,t),scale(U,1-t))
        left = add(
            scale(mul(add({0:2},scale(L,-1,n),scale(star(R),-1,-n)),
                      add(V,scale(U,-1))),1,-1),
            scale(mul(rnum,add(star(A),scale(star(B),-1))),-1,-n-1),
            scale(mul(rnum,add(A,scale(B,-1))),1,n-1))
        assert left==right
        count += 1
    return count


if __name__=="__main__":
    total = 0
    for r in (Q(1,12), Q(1,4), Q(2,3)):
        for h in range(1,7):
            p,u,v,c = law(h,r)
            for n in range(1,h+1):
                total += check(p,u,v,c,n)
            G,A,B = exits(p,h+1)
            assert sum(A.values()) != sum(B.values())
            ratio = float(moment(p,2)/sum(abs(i)*x for i,x in p.items()))
            print(f"r={r}, max jump={max(p)}, fair through {h}, "
                  f"fails at {h+1}, second/absolute moment={ratio:.5f}")
    print(f"{total} cleared identities verified over the rationals.")
