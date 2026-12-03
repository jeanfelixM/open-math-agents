"""Independent ten-distance grid test. Uses only Python's standard library."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd

SITES = tuple(product(range(-1, 2), repeat=2))
METRICS = {'rectangle': (1,0,0,0,0,1), 'rhombus': (1,0,0,2,1,0),
           'half-shear': (1,0,1,0,0,1), 'quarter-shear': (2,0,1,0,0,1)}


def shape(metric, x, y):
    a,b,c,d,e,f = metric
    return a*x*x+c*x*y+e*y*y, b*x*x+d*x*y+f*y*y


def directions():
    triples = {(i*i,2*i*j,j*j) for i,j in product(range(-2,3),repeat=2) if i or j}
    rays = set()
    for a,b in combinations(triples,2):
        delta = [x-y for x,y in zip(a,b)]
        den = gcd(*delta)*(1 if next(u for u in delta if u)>0 else -1)
        rays.add(tuple(u//den for u in delta))
    by_count = {}
    for ray in rays:
        j = next(idx for idx,r in enumerate(ray) if r)
        # Set the j-th coordinate to zero by subtracting a multiple of the ray.
        images = {tuple(ray[j]*x-p[j]*r for x,r in zip(p,ray)) for p in triples}
        by_count.setdefault(len(images),set()).add(ray)
    assert len(triples)==12 and len(rays)==48 and len(by_count[11])==38
    assert by_count[8]=={(0,1,0),(1,0,-1)}
    for count,s in [(9,2),(10,4)]:
        assert by_count[count]=={(1,s,0),(1,-s,0),(0,s,1),(0,s,-1)}


def witnesses():
    for name,p,nvalues in [('rectangle',(2,0),{(9,0),(9,1)}),
                           ('rhombus',(2,0),{(9,0),(10,6),(10,-6)}),
                           ('half-shear',(2,-1),{(9,0)})]:
        metric = METRICS[name]
        old = {shape(metric,x-u,y-v) for (x,y),(u,v) in combinations(SITES,2)}
        observed = {shape(metric,p[0]-x,p[1]-y) for x,y in SITES}
        assert observed-old == nvalues
        if name=='half-shear':
            assert shape(metric,2*p[0],2*p[1]) == (8,4) and (8,4) in old


def circles(metric):
    """Four concyclic sites give a determinant affine in t."""
    def determinant(sites):
        (ax,ay), *rest = sites
        rows = []
        for x,y in rest:
            dx,dy = x-ax,y-ay
            rows.append((dx, dy, *shape(metric, dx, dy)))
        (x,y,a,b),(z,w,c,d),(e,f,g,h) = rows
        return ((x*w-y*z)*g + (z*f-w*e)*a + (e*y-f*x)*c,
                (x*w-y*z)*h + (z*f-w*e)*b + (e*y-f*x)*d)
    for sites in combinations(SITES,5):
        assert any(determinant(four) != (0,0) for four in combinations(sites,4))


def candidates(metric):
    q = lambda x,y: shape(metric,x,y)
    old = {q(x,y) for x,y in product(range(-2,3), repeat=2) if x or y}
    kept = {}
    cap = 10-len(old)
    assert 0<=cap<=2
    for ax,ay in SITES:
        pts = [(x-ax,y-ay,*q(x-ax,y-ay)) for x,y in SITES if (x,y)!=(ax,ay)]
        repeat = {(x-z,y-w,c-a,e-b) for (x,y,a,b),(z,w,c,e) in combinations(pts,2)}
        for g,h in old:
            lines = repeat | {(x,y,c-g-a,e-h-b) for x,y,a,b in pts for c,e in old}
            seen = set()
            for (x,y,a,b),(z,w,c,e) in combinations(lines,2):
                det = x*w-y*z
                if not det:
                    continue
                lx,mx,ly,my = a*w-c*y, b*w-e*y, x*c-z*a, x*e-z*b
                div = gcd(det, lx, mx, ly, my) * (1 if det>0 else -1)
                D,lx,mx,ly,my = (v//div for v in (det,lx,mx,ly,my))
                key = D,lx,mx,ly,my
                if key in seen:
                    continue
                seen.add(key)
                old_scaled = {(D*a,D*b) for a,b in old}
                new = set()
                for i,j,a,b in pts:
                    label = (D*(g+a)+i*lx+j*ly, D*(h+b)+i*mx+j*my)
                    if label == (0,0): break
                    if label not in old_scaled:
                        new.add(label)
                        if len(new)>cap: break
                else:
                    # Global affine coefficients in q(i,j)+L*i+M*j+c.
                    a,b,c,d,e,f = metric
                    lx -= D*(2*a*ax+c*ay)
                    mx -= D*(2*b*ax+d*ay)
                    ly -= D*(c*ax+2*e*ay)
                    my -= D*(d*ax+2*f*ay)
                    a,b = q(ax,ay)
                    u,v = D*(g-a)-ax*lx-ay*ly, D*(h-b)-ax*mx-ay*my
                    key = (D,lx,mx,ly,my,u,v)
                    assert kept.setdefault(key,len(new)) == len(new)
    return kept


def test(name):
    metric = METRICS[name]
    circles(metric)
    kept = candidates(metric)
    ident = set()
    roots = {'rectangle': (0,3,4,Fraction(1,3),Fraction(1,4)),
             'rhombus': (0,1,-1,Fraction(1,2),Fraction(-1,2),Fraction(3,4),Fraction(-3,4)),
             'half-shear': (), 'quarter-shear': ()}[name]
    occurring = set()
    for key in kept:
        D,lx,mx,ly,my,a,b = key
        def norm(t):
            L,M,c = lx+mx*t,ly+my*t,a+b*t
            a0,a1,k0,k1,c0,c1 = metric
            A,K,C = a0+a1*t,k0+k1*t,c0+c1*t
            return C*L*L-K*L*M+A*M*M-D*(4*A*C-K*K)*c

        # A cubic is recovered from four integer evaluations by finite differences.
        f0,f1,f2,f3 = map(norm,range(4))
        u,v,w = f1-f0, f2-2*f1+f0, f3-3*f2+3*f1-f0
        p = [f0, u-Fraction(v,2)+Fraction(w,3), Fraction(v-w,2), Fraction(w,6)]
        while p and not p[-1]: p.pop()
        if not p:
            ident.add(key)
            continue
        for r in roots:
            while len(p)>1:
                q = [p[-1]]
                for c in reversed(p[1:-1]): q.append(c+r*q[-1])
                if p[0]+r*q[-1]: break
                p = q[::-1]
                occurring.add(r)
        assert len(p)==1 and p[0]
    expected = {'rectangle': {(1,-4,0,0,0,4,0),(1,4,0,0,0,4,0),(1,0,0,0,-4,0,4),(1,0,0,0,4,0,4)},
                'rhombus': set(), 'half-shear': {(1,-3,0,-2,2,2,1),(1,3,0,2,-2,2,1)},
                'quarter-shear': set()}[name]
    assert ident == expected and set(roots) == occurring
    assert Counter(kept.values()) == {'rhombus':{2:14}, 'rectangle':{2:42}, 'half-shear':{1:2}, 'quarter-shear':{}}[name]
    print(name, 'arrays',Counter(kept.values()),'identities',len(ident),
          'all roots of nonzero norm polynomials', list(map(str,sorted(occurring))),flush=True)


if __name__ == '__main__':
    directions()
    witnesses()
    for name in METRICS:
        test(name)
