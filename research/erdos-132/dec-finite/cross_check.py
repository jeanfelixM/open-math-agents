"""Independent determinants and SymPy factorization; reverse the subspace search order."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations,product
from math import comb,gcd
from sympy import Poly,Symbol

from core_spaces import generate,points
from six_sites import normalize,compatible_size
from line_cores import matching_pins,shapes
from parametric_pins import literal_family


t=Symbol('t')


def canonical(p):
    v=list(p)
    while v and v[-1]==0:v.pop()
    if not v:return ()
    g=gcd(*v)*(1 if v[-1]>0 else -1)
    return tuple(a//g for a in v)


def from_four_values(v):
    """Six times the cubic interpolating evaluations at 0,1,2,3."""
    a,b,c,d=v
    u=b-a; w=c-2*b+a; z=d-3*c+3*b-a
    return canonical([6*a,6*u-3*w+2*z,3*w-3*z,z])


@cache
def factor(c):
    if len(c)<2:return frozenset()
    f=Poly.from_list(list(reversed(c)),t)
    return frozenset(canonical(tuple(map(int,reversed(v.all_coeffs())))) for v,e in f.factor_list()[1])


def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))


def check(a):
    coords=[tuple(sum(c*x**i for i,c in enumerate(p)) for x in range(4)) for p in a]
    L={subtract(y,x) for x,y in combinations(coords,2)}
    collisions=set()
    for u,v in combinations(L,2):collisions.update(factor(from_four_values(subtract(u,v))))
    count=Counter();generic=0;needed=6-2*(8-len(L))
    for i,j in combinations(range(6),2):
        xi,xj=coords[i],coords[j]
        for u,v in product(L,repeat=2):
            flat=[from_four_values([xj[e]-xi[e]+a*u[e]+b*v[e] for e in range(4)])
                  for a,b in [(-1,-1),(1,-1),(-1,1)]]
            if () in flat:continue
            yes=2;one=Counter()
            for h in range(6):
                if h in (i,j):continue
                xk=coords[h];pool=set()
                for w in L:
                    # In the lifted plane (x, length^2-x^2), pins give lines.
                    det=[]
                    for e in range(4):
                        X,Y,Z=xi[e],xj[e],xk[e]
                        A,B,C=u[e]**2-X**2,v[e]**2-Y**2,w[e]**2-Z**2
                        det.append((Y-X)*(C-A)-(Z-X)*(B-A))
                    P=from_four_values(det)
                    if not P:
                        yes+=1;break
                    pool.update(q for q in factor(P) if min(q)<0<max(q))
                else:
                    one.update(pool-set(flat)-collisions)
            if yes>=needed:generic+=1
            else:
                count.update(q for q,n in one.items() if yes+n>=needed)
    upper=generic+max(count.values(),default=0)
    assert 2*(upper//comb(needed,2))<=6,(a,upper)
    return collisions,upper


if __name__=='__main__':
    dim7,v7=generate(7,8,reverse=True)
    line7=set()
    for b in dim7:
        shape=points(b,7)
        assert len(shape[0])==1
        line7.add(normalize(tuple(z[0] for z in shape)))
    line7.discard(None)
    expected={a for a in shapes() if len({y-x for x,y in combinations(a,2)})<=8}
    assert line7==expected and len(line7)==22
    print('Independent seven-site shape certificate:',v7,len(line7),flush=True)
    spaces,visited=generate(6,8,reverse=True)
    special=set();dim=Counter();largest=0
    for b in sorted(spaces):
        shape=points(b,6);d=len(shape[0]);dim[d]+=1
        if d==1:
            special.add(normalize(tuple(p[0] for p in shape)));continue
        assert d==2
        collisions,u=check(literal_family(shape));largest=max(largest,u)
        for c in collisions:
            ratio=F(-c[0],c[1]);assert len(c)==2
            if ratio>0:special.add(normalize(tuple(x+y*ratio for x,y in shape)))
    special.discard(None)
    for p in special:
        if p==tuple(range(6)):continue
        old,pins=matching_pins(p)
        assert compatible_size(pins,8-len(old))<=6
    print('Independent lifted determinants and SymPy factors passed.',visited,dim,len(special),largest, factor.cache_info())
