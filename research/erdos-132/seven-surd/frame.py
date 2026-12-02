"""Exhaust real eight-distance extensions of a six-site quadratic frame."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from sympy import QQ, sqrt

K=QQ.algebraic_field(sqrt(3))
I,O,T=K.one,K.zero,K.unit
row=(-I,O,I,T)
frame=[(a,O) for a in row]+[(O,I),(O,-I)]
def dist(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2
old={dist(p,q) for p,q in combinations(frame,2)}
assert old=={I,2*I,3*I,4*I,4*I-2*T,4*I+2*T}


def coeff(x):
    a=list(x.to_list())
    return tuple(Fraction(int(c.numerator),int(c.denominator)) for c in ([0]*(2-len(a))+a)[::-1])


def sign(x):
    a,b=coeff(x)
    if b<0: return -sign(-x)
    if a>=0: return int(a>0 or b>0)
    return 1 if 3*b*b>a*a else -1


def rational_root(x):
    if x<0: return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return Fraction(a,b) if a*a==x.numerator and b*b==x.denominator else None


def square_root(x):
    """Return a square root in K, if there is one."""
    a,b=coeff(x)
    if not b:
        for w,r in ((I,a),(T,a/3)):
            u=rational_root(r)
            if u is not None: return w*K.convert(u)
        return None
    norm=rational_root(a*a-3*b*b)
    if norm is None: return None
    for r in ((a+norm)/2,(a-norm)/2):
        u=rational_root(r)
        if u:
            root=K.convert(u)+K.convert(b/(2*u))*T
            assert root*root==x
            return root
    return None


def footprints():
    cases=set()
    for a,b in combinations(row,2):
        for u,v in product(old,repeat=2):
            x=(u-v+b*b-a*a)/(2*(b-a))
            cases.add((x,u-(x-a)**2))
    for a in row:
        for b,c in combinations([q for q in row if q!=a],2):
            x=(b+c)/2
            for u in old: cases.add((x,u-(x-a)**2))
    rational=set()
    other=set()
    for x,h in cases:
        if sign(h)<0: continue
        L={(x-a)**2+h for a in row}
        if len(L-old)>2: continue
        y=square_root(h)
        if y is None:
            # Two vertical labels M±2sqrt(h) are distinct and outside K.
            if L<=old: other.add((x,h))
            continue
        for t in (y,-y):
            p=x,t
            if p in frame: continue
            if len(old|{dist(p,q) for q in frame})<=8: rational.add(p)
    print("different x,y² seeds",len(cases),"admissible K-sites",len(rational),
          "admissible non-K footprints",len(other),flush=True)
    return rational,other


def maximum(points,core,old_labels,distance):
    data=[(p,{distance(p,c) for c in core}-old_labels) for p in points]
    best=[]
    def visit(group,available,used):
        nonlocal best
        if not best or len(group)>len(best[0]): best=[group]
        elif len(group)==len(best[0]): best.append(group)
        for j,(p,labels) in enumerate(available):
            if len(group)+len(available)-j<len(best[0]): break
            extra=(used|labels|{distance(p,q) for q in group})-old_labels
            if len(extra)>2: continue
            future=[(q,B) for q,B in available[j+1:] if len((extra|B|{distance(p,q)})-old_labels)<=2]
            visit(group+[p],future,extra)
    visit([],data,set())
    return best


def main():
    rational,other=footprints()
    assert len(rational)==19 and not other
    best=maximum(rational,frame,old,dist)
    assert len(best)==1 and len(best[0])==6
    print("maximum K additions",len(best[0]),"labeled sets",len(best),flush=True)
    for g in best[:4]:
        print(sorted((str(K.to_sympy(a)),str(K.to_sympy(b))) for a,b in g),flush=True)
    for x,h in other:
        print("non-K footprint",K.to_sympy(x),K.to_sympy(h))
    return best

if __name__=="__main__": main()
