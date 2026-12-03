"""Exact one-variable fibers for seven-chord templates of torsion 1 or 2."""
from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

from sympy import Poly, QQ
from sympy.polys.rings import ring

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"seven-variable"))
from variable import eliminate, inverse, max_extra, select_masks


R,s = ring("s",QQ)


@cache
def phase(n):
    """Twice the cosine and sine over sin(theta) for the angle n theta."""
    if n < 0:
        x,y = phase(-n)
        return x,-y
    if n == 0:
        return R(2),R.zero
    if n == 1:
        return s,R.one
    x,y = phase(n-1)
    a,b = phase(n-2)
    return s*x-a,s*y-b


@cache
def small_hosts(e):
    f = R.one
    for m in range(e,33,e):
        g = phase(m)[0]-2
        h = g.exquo(g.gcd(g.diff(s)))
        f *= h.exquo(f.gcd(h))
    return f


def check(e, sites, witness=False):
    # Apply one common rotation to all triples, so pin coordinates computed
    # with different old-anchor triples are already in the same frame.
    mid = max(a for a,b in sites)//2
    sites = [(a-mid,b) for a,b in sites]
    P = [(-1)**b*phase(a)[0] for a,b in sites]
    Q = [(-1)**b*phase(a)[1] for a,b in sites]
    labels = sorted({2-(-1)**((u-v)%e)*phase(i-j)[0]
                     for (i,u),(j,v) in combinations(sites,2)},key=str)
    assert len(labels)==7
    tris = select_masks(sites,[(1,0,0,list(range(6)))],7)
    assert all(any(set(tri)<=set(four) for tri in tris) for four in combinations(range(6),4))
    out = {}
    v = 4-s*s
    for i,j,h in tris:
        A,B = P[i]-P[j],Q[i]-Q[j]
        C,E = P[i]-P[h],Q[i]-Q[h]
        D = A*E-B*C
        old = {D*l for l in labels}
        for a,b,c in product(labels,repeat=3):
            X,Y = (b-a)*E-(c-a)*B,A*(c-a)-C*(b-a)
            N = D*a+P[i]*X+Q[i]*Y
            if N==D or N==2*D:
                continue
            F = v*(X*X-(N-D)*D)+Y*Y
            values = [N-X*p-Y*q for p,q in zip(P,Q)]
            generic,factors = eliminate(F,(D,N-D,N-2*D),values,old,1,small_hosts(e),lambda q:True)
            assert not generic
            for f in factors:
                reduced = {q%f for q in labels}
                if len(reduced)!=7 or R.zero in reduced:
                    continue
                inv = inverse(D%f,f)
                out.setdefault(f,set()).add((X*inv%f,Y*inv%f))
    cap = 1  # At generic phases the centre adds at most one squared label.
    actual = 0
    for f,points in out.items():
        if not Poly(f.as_expr()).count_roots(-2,2):
            continue
        actual += 1
        vinv = inverse(v%f,f)
        anchors = [(p/2%f,v*q/2%f) for p,q in zip(P,Q)]
        old = {l%f for l in labels}
        def distance(p,q):
            return ((p[0]-q[0])**2+vinv*(p[1]-q[1])**2)%f
        extras = points|{(R.zero,R.zero)}
        size = max_extra(extras,anchors,old,distance)
        if witness and size>=3:
            for pins in combinations(extras,3):
                whole = [*anchors,*pins]
                if len({distance(a,b) for a,b in combinations(whole,2)})<=8:
                    print("Three-pin witness at trace factor",f,"in scaled coordinates",pins,flush=True)
                    break
        cap = max(cap,size)
    return len(out),actual,cap


if __name__=="__main__":
    templates = []
    for row in (HERE/"width-catalog.txt").read_text().splitlines():
        order,width,chords,*pairs = row.split()
        if int(order)<=2 and int(chords)==7:
            templates.append((int(order),[tuple(map(int,p.split(":"))) for p in pairs]))
    assert len(templates)==16
    ids = [a for a in sys.argv[1:] if a!="--witness"]
    expected = [1,1,1,1,1,1,1,1,1,2,2,2,3,2,1,2]
    for j in map(int,ids or range(len(templates))):
        count,real,cap = check(*templates[j],witness="--witness" in sys.argv)
        print("template",j,"factors",count,"real factors",real,"extras including centre",cap,flush=True)
        assert cap==expected[j]
