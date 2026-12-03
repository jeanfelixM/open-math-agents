"""Two distinct three-label free radii on the edge-bisector axes of a hexagon."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from sympy import Poly, QQ, Rational, symbols, resultant, factor_list
import sys

u,v=symbols("u v")
old=(3,9,12)                     # three times the old squared lengths
signs=(-1,0,1)
anchor=((12,0),(6,18),(-6,18),(-12,0),(-6,-18),(6,-18))
S=2**80


def symbolic(t): return tuple(3+t*t+3*a*t for a in signs)
def integral(k):return k*S,k*S
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def times(a,k):return (k*a[0],k*a[1]) if k>=0 else (k*a[1],k*a[0])
def multiply(a,b):
    p=[x*y for x in a for y in b];return min(p)//S,-(-max(p)//S)
def square(a):
    p=[x*x for x in a]
    return (0 if a[0]<=0<=a[1] else min(p)//S,-(-max(p)//S))
def touch(a,b):return a[0]<=b[1] and b[0]<=a[1]
def hull(a,b):return min(a[0],b[0]),max(a[1],b[1])
def at(t):return [plus(plus(integral(3),square(t)),times(t,3*a)) for a in signs]


@cache
def irreducibles(p):
    if not p:return frozenset()
    return frozenset(f.monic() for f,_ in p.factor_list()[1])


def mixed_projection(seven=False):
    out=set();curves=set()
    q=(*old,*symbolic(u),*symbolic(v))
    for a,b in product(signs,repeat=2):
        H=u*u-v*v+3*a*u-3*b*v
        for g,_ in factor_list(H)[1]:
            if g in (u-v,u+v):continue
            for c,l in product((1,) if seven else (-2,-1,1,2),q):
                f=u*u+v*v-c*u*v-l
                p=Poly(resultant(g,f,v),u,domain=QQ)
                if not p:curves.add((g,c,l));continue
                out.update(irreducibles(p))
    if seven:assert not curves and len(out)==51
    else:
        assert curves=={(u+v-3,-2,9),(u+v+3,-2,9),(u-v-3,2,9),(u-v+3,2,9)}
        assert sum(q.degree()>1 for q in out)==78
    return out


def line_projection(value):
    # An outsider sees one of eight known labels at each of three fixed
    # anchors. The two antipodal anchors give X directly.
    P=list(dict.fromkeys(Poly(p,u,domain=QQ) for p in (*old,*symbolic(u),*symbolic(value))))
    assert len(P)==8
    factors=set();persistent=[]
    for a,b,c in product(P,repeat=3):
        if a+b==Poly(12,u,domain=QQ):continue  # on the core circumference
        x=b-a;y=x-4*(c-a)
        f=3*(x-12)**2+y*y-144*a
        if f:
            factors.update(irreducibles(f));continue
        for ax,ay in anchor:
            L=144*a+6*(12-ax)*x-2*ay*y
            eq=[L-144*l for l in P]
            if any(not e for e in eq):continue
            for e in eq:factors.update(irreducibles(e))
            break
        else:persistent.append((x,y))
    graph=[0]*len(persistent)
    for i,(x,y) in enumerate(persistent):
        for j,(xx,yy) in enumerate(persistent[:i]):
            dist=3*(x-xx)**2+(y-yy)**2
            eq=[dist-144*l for l in P]
            if any(not e for e in eq):
                graph[i]|=1<<j;graph[j]|=1<<i
            else:
                for e in eq:factors.update(irreducibles(e))
    n=len(persistent)
    while n and not clique((1<<len(graph))-1,graph,n):n-=1
    assert n<11,(value,n)
    return factors,n


def roots(fs):
    res={}
    for p in fs:
        for (lo,hi),m in p.intervals(eps=Rational(1,16*S),inf=0):
            if hi<=0:continue
            b=int((lo*S).floor()),int((hi*S).ceiling())
            assert b not in res
            res[b]=p.degree()
    ordered=sorted(res)
    assert all(x[1]<y[0] for x,y in zip(ordered,ordered[1:]))
    return res


def possible_mixed(a,b,seven=False):
    U,V=at(a),at(b)
    if not any(touch(x,y) for x in U for y in V):return False
    palette=[*(integral(k) for k in old),*U,*V]
    ab=multiply(a,b);s=plus(square(a),square(b))
    test=all if seven else any
    return test(any(touch(minus(s,times(ab,c)),l) for l in palette) for c in (-2,-1,1,2))


def clique(mask, graph, n):
    if n==1:return bool(mask)
    while mask.bit_count()>=n:
        bit=mask&-mask;mask^=bit
        if clique(mask&graph[bit.bit_length()-1],graph,n-1):return True
    return False


def pin_cap(U,V):
    palette=[*(integral(k) for k in old),*at(U),*at(V)]
    labels=[times(p,144) for p in palette]
    groups=[]
    for ia,ib,ic in product(range(len(palette)),repeat=3):
        if {ia,ib}=={0,1}:continue  # always on circle
        a,b,c=[palette[j] for j in (ia,ib,ic)]
        x=minus(b,a);y=minus(x,times(minus(c,a),4))
        norm=plus(times(square(minus(x,integral(12))),3),square(y))
        if not touch(norm,times(a,144)):continue
        for ax,ay in anchor:
            obs=plus(times(a,144),minus(times(x,6*(12-ax)),times(y,2*ay)))
            if not any(touch(obs,l) for l in labels):break
        else:
            # Every palette length is at least 1/2 in real distance units.
            # X=12x,Y=12 sqrt(3)y; widths <1 in both are more than adequate.
            for i,(px,py) in enumerate(groups):
                mx,my=hull(px,x),hull(py,y)
                if max(mx[1]-mx[0],my[1]-my[0])<S:
                    groups[i]=mx,my;break
            else:groups.append((x,y))
    graph=[0]*len(groups)
    for i,(x,y) in enumerate(groups):
        for j,(xx,yy) in enumerate(groups[:i]):
            d=plus(times(square(minus(x,xx)),3),square(minus(y,yy)))
            if any(touch(d,l) for l in labels):graph[i]|=1<<j;graph[j]|=1<<i
    n=len(groups);mask=(1<<n)-1
    while n and not clique(mask,graph,n):n-=1
    return n


def main():
    roots0=roots(mixed_projection())
    counts=Counter();cases=set()
    for a in roots0:
        for b in roots0:
            if a>=b or roots0[a]==roots0[b]==1:continue
            if possible_mixed(a,b):cases.add((a,b))
    print("mixed positive root boxes",len(roots0),"exceptional pairs",len(cases),flush=True)
    for line in (3-u,3+u):
        fs,persistent=line_projection(line)
        new=roots(fs)
        print("line",line,"generic pins",persistent,"positive roots",len(new),flush=True)
        for a,degree in new.items():
            if degree==1:continue
            b=minus(integral(3),a) if line==3-u else plus(integral(3),a)
            if b[1]<=a[0]:continue
            cases.add((a,b))
    for pair in cases:counts[pin_cap(*pair)]+=1
    print("finite ordered cases",len(cases),"off-circle site caps including centre",sorted(counts.items()),flush=True)
    assert counts=={2:287,3:12,4:2,7:2}


def seven_test():
    rs=roots(mixed_projection(seven=True))
    pairs=[(a,b) for a,b in combinations(sorted(rs),2) if possible_mixed(a,b,seven=True)]
    assert len(rs)==46 and pairs==[(integral(1),integral(2))]
    assert set(symbolic(1))&set(symbolic(2))=={1,7}
    print("seven-free test: 51 factors, 46 positive roots, only parameter pair (1,2); two shared labels",flush=True)


if __name__=="__main__":
    seven_test()
    if "--seven-only" not in sys.argv:main()
