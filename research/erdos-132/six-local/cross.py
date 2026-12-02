"""Exhaustive observer test over Q(sqrt(3)) for the two concentric squares."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


@dataclass(frozen=True)
class F:
    a: Q = Q(0)
    b: Q = Q(0)

    def __add__(x,y):
        y = field(y)
        return F(x.a+y.a,x.b+y.b)

    __radd__ = __add__

    def __neg__(x):
        return F(-x.a,-x.b)

    def __sub__(x,y):
        return x + (-field(y))

    def __rsub__(x,y):
        return field(y) + (-x)

    def __mul__(x,y):
        y = field(y)
        return F(x.a*y.a+3*x.b*y.b,x.a*y.b+x.b*y.a)

    __rmul__ = __mul__

    def __truediv__(x,y):
        y = field(y)
        norm = y.a*y.a-3*y.b*y.b
        return x*F(y.a/norm,-y.b/norm)

    def __lt__(x,y):
        z = field(y)-x
        if z.b == 0:
            return z.a>0
        if z.b>0:
            return z.a>=0 or 3*z.b*z.b>z.a*z.a
        return z.a>0 and z.a*z.a>3*z.b*z.b


def field(x):
    return x if isinstance(x,F) else F(Q(x))


def qroot(x):
    if x < 0:
        return None
    r,s = isqrt(x.numerator),isqrt(x.denominator)
    return Q(r,s) if r*r==x.numerator and s*s==x.denominator else None


def roots(x):
    if x.b == 0:
        r = qroot(x.a)
        if r is not None:
            return {F(r),F(-r)}
        s = qroot(x.a/3)
        return {F(0,s),F(0,-s)} if s is not None else set()
    n = qroot(x.a*x.a-3*x.b*x.b)
    if n is None:
        return set()
    out = set()
    for sign in (-1,1):
        r = qroot((x.a+sign*n)/2)
        if r:
            u = F(r,x.b/(2*r))
            assert u*u == x
            out.update([u,-u])
    return out


def norm(v):
    return v[0]*v[0]+v[1]*v[1]


def sub(p,q):
    return (p[0]-q[0],p[1]-q[1])


def intersections(p,q,r,s):
    x,y = sub(q,p)
    d = norm((x,y))
    t = (r-s+d)/(2*d)
    for h in roots(r/d-t*t):
        yield (p[0]+t*x-h*y,p[1]+t*y+h*x)


def circumcenter(p,q,r):
    x,y = sub(q,p)
    u,v = sub(r,p)
    det = x*v-y*u
    if det != field(0):
        j,k = norm((x,y)),norm((u,v))
        return (p[0]+(v*j-y*k)/(2*det),p[1]+(x*k-u*j)/(2*det))


def examine(angle):
    zero,one,root = field(0),field(1),F(0,Q(1))
    core = [(r,zero) for r in (-root,-one,one,root)]
    core += [(zero,r) for r in (-root,-one,one,root)]
    if angle == 60:
        core = list(product([field(Q(i,2)) for i in (-3,-1,1,3)],[-root/2,root/2]))
    old = {norm(sub(p,q)) for p,q in combinations(core,2)}
    assert len(old) == 6 and max(old) == field(12)
    candidates = set()
    for p,q in combinations(core,2):
        for r,s in product(old,repeat=2):
            candidates.update(intersections(p,q,r,s))
    for p,q,r in combinations(core,3):
        cen = circumcenter(p,q,r)
        if cen is not None:
            candidates.add(cen)
    good = {}
    for p in candidates-set(core):
        ds = {norm(sub(p,q)) for q in core}
        if max(ds)<field(12) and len(ds-old)<=2:
            good[p] = ds-old
    return candidates,good


if __name__ == "__main__":
    for angle in (60,90):
        candidates,good = examine(angle)
        singles = {d for extra in good.values() for d in extra}
        palettes = [set(p) for k in range(3) for p in combinations(singles,k)]
        largest = max(sum(extra<=pal for extra in good.values()) for pal in palettes)
        print(angle,"degrees:",len(candidates),"field candidates,",len(good),
              "admissible individually,",largest,"with a shared two-label budget.")
        if angle == 60:
            assert all(x.b == 0 and y.a == 0 for x,y in good)
        else:
            assert (len(candidates),len(good),largest) == (129,13,8)
