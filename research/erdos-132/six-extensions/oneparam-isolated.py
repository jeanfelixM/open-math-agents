"""Exact one-variable fibers outside cyclic hosts of order at most 32."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
import sys

from math import comb
from sympy import QQ,Poly,Symbol,oo
from sympy.polys.rings import ring

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"seven-variable"))
from variable import eliminate,inverse,max_extra,symmetries,select_masks,palette_rows


@cache
def templates(chords=8):
    d=run_path(str(HERE/"oneparam-catalog.py"))
    out=set()
    for line in (HERE/"width-catalog.txt").read_text().splitlines():
        E,W,K,*raw=line.split()
        e,w,k=map(int,(E,W,K))
        if k!=chords or (k==7 and e<=2):
            continue
        sites=tuple(tuple(map(int,s.split(":"))) for s in raw)
        from math import gcd
        for u in range(e):
            if gcd(u,e)==1:
                forms=[(a,b*u%e) for a,b in sites]
                out.add((e,w,k,d["canon"](e,forms,{-1,1})))
    return sorted(out)


def real_case(template,details=False):
    e,W,k,sites=template
    assert e<=2 and k==8
    R,s=ring("s",QQ)
    @cache
    def cs(j):
        if j<0: return cs(-j)
        if j==0: return R(2)
        if j==1: return s
        return s*cs(j-1)-cs(j-2)
    @cache
    def sn(j):
        if j<0: return -sn(-j)
        if j==0: return R.zero
        if j==1: return R.one
        return s*sn(j-1)-sn(j-2)
    # Rotate a closest triple so one anchor sits at 1.
    tri=min(combinations(range(6),3),key=lambda tr:max(sites[i][0] for i in tr)-min(sites[i][0] for i in tr))
    i,j,h=tri
    t,r=sites[i]; sites=[(u-t,(v-r)%e) for u,v in sites]
    P=[(-1)**v*cs(u) for u,v in sites]
    Q=[(-1)**v*sn(u) for u,v in sites]
    labels=list(dict.fromkeys(2-(-1)**((v-b)%e)*cs(u-a)
                              for (u,v),(a,b) in combinations(sites,2)))
    assert len(labels)==8
    trivial=R.one
    for order in range(e,33,e):
        t=cs(order)-2
        t=t.exquo(t.gcd(t.diff(s)))
        trivial*=t.exquo(t.gcd(trivial))
    A,B=P[i]-P[j],Q[i]-Q[j]
    C,E=P[i]-P[h],Q[i]-Q[h]
    D=A*E-B*C; v=4-s*s
    old={D*l for l in labels}
    out={}
    for a,b,c in product(labels,repeat=3):
        X=(b-a)*E-(c-a)*B; Y=A*(c-a)-C*(b-a)
        N=D*a+P[i]*X+Q[i]*Y
        if N==D or N==2*D: continue
        F=v*(X*X-(N-D)*D)+Y*Y
        vals=[N-X*pj-Y*qj for pj,qj in zip(P,Q)]
        generic,qs=eliminate(F,(D,N-D,N-2*D),vals,old,0,trivial,lambda q:True)
        assert not generic
        for q in qs:
            inv=inverse(D%q,q)
            out.setdefault(q,set()).add((X*inv%q,Y*inv%q))
    cap=0
    for q,points in out.items():
        s0=Symbol("s")
        if not Poly(q.as_expr(),s0,domain=QQ).count_roots(-2,2):
            continue
        if details:
            print("s-factor",q,"points",sorted((str(x),str(y)) for x,y in points),flush=True)
        if len(points)<10:
            cap=max(cap,len(points)); continue
        inv=inverse(v%q,q)
        core=[(a/2%q,v*b/2%q) for a,b in zip(P,Q)]
        Pold={p%q for p in labels}
        assert len(Pold)==8 and len(set(core))==6
        dist=lambda a,b:((a[0]-b[0])**2+inv*(a[1]-b[1])**2)%q
        cap=max(cap,max_extra(points,core,Pold,dist))
    return len(out),cap


def tangent_case(template,details=False):
    e,W,k,sites=template
    assert 3<=e<=7 and k in (7,8)
    if e in (3,4,6):
        K=QQ
        trace=K.convert({3:-1,4:0,6:1}[e])
    else:
        x=Symbol("x")
        f=Poly(x*x+x-1 if e==5 else x**3+x*x-2*x-1,x)
        K=QQ.alg_field_from_poly(f,"c")
        trace=K.unit
    delta=K.convert(4)-trace*trace
    R,u=ring("u",K)
    den=1+u*u*delta
    H=den**W
    def multiply(left,right):
        a,b=left;c,d=right
        return a*c-b*d*delta,a*d+b*c
    omega=[(K.one,K.zero)]
    for j in range(e):
        omega.append(multiply(omega[-1],(trace/K.convert(2),K.one/K.convert(2))))
    assert omega[-1]==omega[0]
    @cache
    def power(m):
        # (1+J*u)^m, where J^2=-delta.
        a=R.zero;b=R.zero
        for j in range(m+1):
            term=u**j*K.convert(comb(m,j))*(-delta)**(j//2)
            if j%2: b+=term
            else: a+=term
        return a,b
    @cache
    def phase(i,b):
        x,y=power(2*abs(i))
        if i<0: y=-y
        a,c=multiply((x,y),omega[b%e])
        factor=den**(W-abs(i))
        return a*factor,c*factor
    # H times the real and J-coordinates of each unit site.
    P,Q=zip(*(phase(i,b) for i,b in sites))
    labels=list(dict.fromkeys(2*H-2*phase(a-c,b-d)[0]
                              for (a,b),(c,d) in combinations(sites,2)))
    assert len(labels)==k
    trivial=R.one
    for m in range(e,33,e):
        f=power(m)[1]
        trivial*=f.exquo(f.gcd(trivial))
    # For eight chords, every anchor is an old hit. For seven chords the
    # selected masks cover every set of four old hits up to a core symmetry.
    def setup(tr):
        i,j,h=tr
        A,B=P[i]-P[j],Q[i]-Q[j]
        C,E=P[i]-P[h],Q[i]-Q[h]
        return A,B,C,E,A*E-B*C
    if k==8:
        masks=[min(combinations(range(6),3),key=lambda tr:setup(tr)[-1].degree())]
        actions=[(1,0,0,list(range(6)))]
    else:
        actions=symmetries(e,sites)
        masks=select_masks(sites,actions,k,e)
    out={}
    persistent=[]
    for tri in masks:
        i,j,h=tri
        A,B,C,E,D=setup(tri)
        den_factors=D.factor_list()[1] if k==7 else []
        for a,b,c in product(labels,repeat=3):
            X=(b-a)*E-(c-a)*B;Y=A*(c-a)-C*(b-a)
            d=D
            # The true determinant is nonzero at every admissible real
            # phase; removing shared factors reduces coefficient growth.
            for factor,valuation in den_factors:
                for _ in range(valuation):
                    if X%factor or Y%factor: break
                    X=X.exquo(factor);Y=Y.exquo(factor);d=d.exquo(factor)
            HD=H*d
            old={d*l for l in labels}
            N=a*d+P[i]*X+Q[i]*Y
            if N==HD or N==2*HD: continue
            F=H*(X*X*delta+Y*Y)-4*d*(N-HD)*delta
            vals=[N-r*X-s*Y for r,s in zip(P,Q)]
            if k==8:
                generic,qs=eliminate(F,(H,D,N-HD,N-2*HD),vals,old,0,trivial,lambda q:True)
            else:
                generic,qs=small_support(F,(trivial,H,D,N-HD,N-2*HD),vals,old,1)
            if generic:
                for sign,offset,b,_ in actions:
                    pa,pb=phase(offset,b)
                    U=pa*X-sign*pb*Y
                    V=pb*X*delta+sign*pa*Y
                    denominator=2*HD
                    if not any(U*d==x*denominator and V*d==y*denominator
                               for x,y,d in persistent):
                        persistent.append((U,V,denominator))
            for q in qs:
                inv=inverse(2*HD%q,q)
                for sign,offset,b,_ in actions:
                    a0,b0=phase(offset,b)
                    x=(a0*X-sign*b0*Y)*inv%q
                    y=(b0*X*delta+sign*a0*Y)*inv%q
                    out.setdefault(q,set()).add((x,y))
    assert len(persistent)<=1
    cap=len(persistent)
    for q,points in out.items():
        if K==QQ and not Poly(q.as_expr(),Symbol("u"),domain=QQ).count_roots(-oo,oo):
            continue
        for U,V,denominator in persistent:
            if denominator%q:
                inv=inverse(denominator%q,q)
                points.add((U*inv%q,V*inv%q))
        if details:
            print("u-factor",q,"points",sorted((str(x),str(y)) for x,y in points),flush=True)
        if len(points)<2:
            cap=max(cap,len(points)); continue
        inv=inverse(H%q,q)
        core=[(a*inv%q,b*inv*delta%q) for a,b in zip(P,Q)]
        Pold={p*inv%q for p in labels}
        assert len(Pold)==k and len(set(core))==6
        dist=lambda a,b:((a[0]-b[0])**2+(a[1]-b[1])**2/delta)%q
        cap=max(cap,max_extra(points,core,Pold,dist))
    return len(out),cap


def small_support(F,banned,values,old,room):
    rows=list(palette_rows(values,old,room))
    if not F and not rows:
        return True,set()
    initial=[F] if F else rows.pop(0)
    result=set()
    for seed in initial:
        if not seed or seed.degree()<1:
            continue
        f=seed.monic()
        for row in rows:
            if f.degree()<1: break
            rem=f.ring.one
            for item in row:
                rem=rem*(item%f)%f
                if not rem: break
            f=f.gcd(rem)
        if f.degree()<1:
            continue
        f=f.exquo(f.gcd(f.diff(f.ring.gens[0])))
        for item in banned:
            f=f.exquo(f.gcd(item))
            if f.degree()<1: break
        if f.degree()>0:
            result.update(q.monic() for q,_ in f.factor_list()[1])
    return False,result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int,nargs="?")
    parser.add_argument("--chords",type=int,choices=(7,8),default=8)
    parser.add_argument("--details",action="store_true")
    args=parser.parse_args()
    for n in range(args.first,(args.first if args.last is None else args.last)+1):
        template=templates(args.chords)[n]
        factors,cap=(real_case if template[0]<=2 else tangent_case)(template,args.details)
        print("row",n,"torsion",template[0],"factors",factors,"upper",cap,flush=True)
        if args.chords==8:
            assert cap==int(n in (27,31,39,47,48,49,50)), (n,cap)
        else:
            assert cap <= (1,2,1,1,1,2,0,0,0,0,1)[n], (n,cap)
