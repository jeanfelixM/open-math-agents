"""Use dyadic interval trilateration for a finite set of angle triples."""
from collections import Counter
from itertools import combinations, product
from math import isqrt
import json
import runpy
import sys
from pathlib import Path

ar=runpy.run_path(str(Path(__file__).with_name("angle-sieve.py")),run_name="angles")
S,add,sub,neg,mul,sqrt,C,disjoint,inv=[ar[k] for k in
    ("S","add","sub","neg","mul","sqrt","constant","disjoint","reciprocal")]
def scale(a,k): return a[0]*k,a[1]*k
def quarter(a): return a[0]//4,-(-a[1]//4)
def sq(a):
    p=max(a[0]*a[0],a[1]*a[1])
    v=0 if a[0]<=0<=a[1] else min(a[0]*a[0],a[1]*a[1])
    return v//S,-(-p//S)
def norm(p): return add(sq(p[0]),sq(p[1]))
def dist(p,q): return norm((sub(p[0],q[0]),sub(p[1],q[1])))
def dot(u,v): return add(mul(u[0],v[0]),mul(u[1],v[1]))
def perp(u): return neg(u[1]),u[0]
def hull(a,b): return min(a[0],b[0]),max(a[1],b[1])
def overlaps_old(v,old): return any(not disjoint(v,t) for t in old)


def boxes(gaps):
    a,b,c=gaps
    old=[C(4)]
    for h in gaps: old.extend([add(C(2),scale(h,2)),sub(C(2),scale(h,2))])
    lengths=sorted(sqrt(v) for v in old)
    sep=min(lengths[0][0]//2,min(y[0]-x[1] for x,y in zip(lengths,lengths[1:])))
    assert sep>0
    if sep<10**3: raise ArithmeticError("phase precision insufficient")
    axes=[(C(1),C(0)),(a,sqrt(sub(C(1),sq(a)))),(neg(c),sqrt(sub(C(1),sq(c))))]
    anchors=[p for u in axes for p in (u,(neg(u[0]),neg(u[1])))]
    groups=[]
    for i,u in enumerate(axes):
        tangent=perp(u)
        for j,v in enumerate(axes):
            if j==i: continue
            du=dot(u,v); dv=inv(dot(tangent,v))
            for li,lj in product(range(7),repeat=2):
                # On-circle points have complementary old squared labels
                # at any old-hit antipodal pair.
                if li and lj and (li-1)//2==(lj-1)//2 and li!=lj: continue
                A,B=old[li],old[lj]
                radial=sub(quarter(scale(add(A,B),2)),C(1))
                along=quarter(sub(B,A))
                for lk in range(7):
                    if li==lj==lk: continue   # centre of the circle
                    base=quarter(sub(add(A,B),scale(old[lk],2)))
                    # The third old site may be v or -v.
                    for pro in (base,neg(base)):
                        side=mul(sub(pro,mul(along,du)),dv)
                        if disjoint(add(sq(along),sq(side)),radial): continue
                        x=add(mul(along,u[0]),mul(side,tangent[0]))
                        y=add(mul(along,u[1]),mul(side,tangent[1]))
                        ds=[dist((x,y),q) for q in anchors]
                        new=[d for d in ds if not overlaps_old(d,old)]
                        ext=None if not new else (max(d[0] for d in new),min(d[1] for d in new))
                        if ext is not None and ext[0]>ext[1]: continue
                        # Every member of a box-hull has pairwise distance
                        # below the proven separation, so at most one fits.
                        for k,(px,py,rule) in enumerate(groups):
                            xx,yy=hull(x,px),hull(y,py)
                            if 2*max(xx[1]-xx[0],yy[1]-yy[0])<sep:
                                rule=None if ext is None or rule is None else hull(rule,ext)
                                groups[k]=(xx,yy,rule)
                                break
                        else: groups.append((x,y,ext))
    return groups,old


def main(path):
    with open(path,encoding="utf-8") as file: data=json.load(file)
    assert data["scale"]==S
    cosines=list(map(tuple,data["cosines"]))
    stats=Counter(); out=[]
    for shape in data["shapes"]:
        groups,old=boxes([cosines[i] for i in shape])
        stats[len(groups)]+=1
        if len(groups)>=10: out.append((shape,len(groups)))
    print("all canonical antipodal angle triples",sum(stats.values()),"candidate pin boxes",
          sorted(stats.items()),"possible ten-pin shapes",out,flush=True)
    assert not out
    return out


if __name__=="__main__": main(sys.argv[1])
