"""Use all three projected antipodal-pair angles with dyadic enclosures."""
from bisect import bisect_left, bisect_right
from math import isqrt
import json
import sys
from sympy import Poly, Rational
from fibers import read_poly

S = 2**80


def add(a,b): return a[0]+b[0], a[1]+b[1]
def neg(a): return -a[1],-a[0]
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    p = [x*y for x in a for y in b]
    return min(p)//S, -(-max(p)//S)
def sqrt(a):
    assert a[1]>=0
    return isqrt(max(0,a[0])*S), isqrt(a[1]*S)+1
def constant(k): return k*S,k*S
def disjoint(a,b): return a[0]>b[1] or b[0]>a[1]
def reciprocal(a):
    assert a[0]*a[1]>0
    return S*S//a[1], -((-S*S)//a[0])
def div(a,b): return mul(a,reciprocal(b))


def cosines(critical):
    names={read_poly(h).monic() for h in critical}
    out={}
    for h in names:
        x=h.gens[0]
        if Poly(h.as_expr().subs(x,-x),x,domain=h.domain).monic() not in names: continue
        if h.degree()==1: continue   # coincident antipodal pairs.
        n=h.degree()//2
        assert h.degree()==2*n
        c=[2,2*x]
        for i in range(2,n+1): c.append((2*x*c[-1]-c[-2]).expand())
        f=Poly(h.nth(n)+sum(h.nth(n+j)*c[j] for j in range(1,n+1)),x)
        assert f.is_irreducible
        roots=f.intervals(eps=Rational(1,16*S))
        for k,((lo,hi), _) in enumerate(roots):
            if hi<=-1 or lo>=1: continue
            a,b=int((lo*S).floor()),int((hi*S).ceiling())
            if a==b==0: continue   # a perpendicular pair repeats an old label.
            out[(a,b)]=(str(h.as_expr()),k)
    roots=sorted(out)
    assert all(roots[j][1]<roots[j+1][0] for j in range(len(roots)-1))
    return roots


def main(path,output=None):
    with open(path,encoding="utf-8") as file: data=json.load(file)
    assert data["row"]==0
    C=cosines(data["critical"])
    lowers=[c[0] for c in C]; uppers=[c[1] for c in C]
    opposite=[]
    for c in C:
        d=neg(c)
        candidates=range(bisect_left(uppers,d[0]),bisect_right(lowers,d[1]))
        assert len(candidates)==1
        opposite.append(candidates[0])
    V=[sqrt(sub(constant(1),mul(c,c))) for c in C]
    shapes=[]
    for a,c in enumerate(C):
        if c[1]*2 < S: continue  # smallest gap <= pi/3.
        for b in range(a):       # full seven labels give distinct gap cosines.
            d=C[b]
            if d[1]<=0: continue  # second smallest gap < pi/2.
            e=sub(mul(V[a],V[b]),mul(c,d))
            for j in range(bisect_left(uppers,e[0]),min(b,bisect_right(lowers,e[1]))):
                if j in (opposite[a],opposite[b]): continue
                shapes.append((a,b,j))
    print("antipodal cosine roots",len(C),"candidate sorted gap triples",len(shapes),flush=True)
    if output:
        with open(output,"x",encoding="utf-8") as file:
            json.dump({"scale":S,"cosines":C,"shapes":shapes},file,separators=(",",":"))
    return C,shapes


if __name__=="__main__":
    main(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)
