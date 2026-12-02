"""Trilaterate pins for eight vertices of two rotated regular pentagons."""

from itertools import product
from math import prod
from sympy import QQ
from sympy.polys.rings import ring


K=QQ.cyclotomic_field(5)
W=K.unit
R,z=ring("z",K)
omega=[W**j for j in range(5)]
old=[z*(2-omega[j]-omega[-j]) for j in (1,2)]
old.extend(2*z-z*z*omega[j]-omega[-j] for j in range(5))
bad=z*(z**10-1)


def univariate():
    factors=set()
    survived=[]
    generic=0
    for triangle in [(0,1,2),(0,1,3)]:
        i,j,k=triangle
        A=omega[-j]-omega[-i]; B=omega[j]-omega[i]
        C=omega[-k]-omega[-i]; D=omega[k]-omega[i]
        delta=A*D-B*C
        for a,b,c in product(range(7),repeat=3):
            u,v=old[a]-old[b],old[a]-old[c]
            X=(u*D-v*B).quo_ground(delta)
            Y=(v*A-u*C).quo_ground(delta)
            if not X or X*Y==z*z: continue
            F=(X-z*omega[i])*(Y-z*omega[-i])-old[a]*z
            # All ten full-pentagon squared distances scaled by z^2.
            V=[(X-z*w)*(Y-z*omega[-t]) for t,w in enumerate(omega)]
            V.extend((X-z*z*w)*(Y-omega[-t]) for t,w in enumerate(omega))
            hits=[[p-z*l for l in old] for p in V]
            hits=[row for h,row in enumerate(hits) if h not in triangle]
            sure=sum(not all(row) for row in hits)
            rows=[row for row in hits if all(row)]
            target=3-sure  # six old hits total, of which the three anchors are known
            if not F:
                if target<=0:
                    generic+=1
                    survived.append((triangle,(a,b,c)))
                    continue
                # Among the first len(rows)-target+1 rows, some hit must occur.
                F=prod(p for row in rows[:len(rows)-target+1] for p in row)
            f=F.exquo(F.gcd(F.diff(z))).monic()
            f=f.exquo(f.gcd(bad*X*(X*Y-z*z)))
            if f.degree()<1: continue
            for f0,mult in f.factor_list()[1]:
                if sum(any(p%f0==0 for p in row) for row in rows)>=target:
                    factors.add(f0.monic())
    print("generic six-hit seeds",generic,survived)
    print("exceptional factors",len(factors))
    for f in sorted(factors,key=lambda p:str(p.as_expr())):
        print(f.as_expr())
    assert generic == len(factors) == 0


def direct_finite_check(p=101):
    """Independent sample over a split finite field, allowing independent p and pbar."""
    w=next(x for x in range(2,p) if pow(x,5,p)==1)
    roots={pow(w,k,p) for k in range(5)}
    maximum=0
    for angle in range(1,p):
        if pow(angle,10,p)==1: continue
        phases=roots|{angle*x%p for x in roots}
        sites=[(x,pow(x,-1,p)) for x in phases]
        labels={(a-c)*(b-d)%p for a,b in sites for c,d in sites if a!=c}
        assert len(labels)==7
        for u,v in product(range(p),repeat=2):
            if u*v%p == 1 or (u,v)==(0,0): continue
            matches=sum((u-a)*(v-b)%p in labels for a,b in sites)
            maximum=max(maximum,matches)
    print("direct finite-field sample",p,"maximum old hits",maximum)
    assert maximum == 4


if __name__=="__main__":
    univariate()
    direct_finite_check()
