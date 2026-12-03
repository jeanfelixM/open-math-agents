"""Generic pin identities and exceptional degree bounds for one-angle cores."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from sympy import QQ, cyclotomic_poly, primitive_root, Symbol
from sympy.polys.rings import ring


def chord_rows(sites,e):
    seen = set()
    result = []
    for (x,a),(y,b) in combinations(sites,2):
        diff = min((x-y,(a-b)%e),(y-x,(b-a)%e))
        if diff not in seen:
            result.append(diff)
            seen.add(diff)
    return result


def triangles(k):
    if k==8:
        return [(0,1,2)]
    uncovered = list(map(set,combinations(range(6),4)))
    result = []
    while uncovered:
        best = max(combinations(range(6),3),key=lambda tr:sum(set(tr)<=s for s in uncovered))
        result.append(best)
        uncovered = [s for s in uncovered if not set(best)<=s]
    return result


def sample(e,sites,ds,p,offset):
    assert (p-1)%e==0
    eta = pow(int(primitive_root(p)),(p-1)//e,p)
    for t in range(offset,p):
        def phase(x,a):
            return pow(t,x,p)*pow(eta,a,p)%p
        P = [phase(x,a) for x,a in sites]
        Q = [pow(r,-1,p) for r in P]
        old = [(2-phase(x,a)-phase(-x,-a))%p for x,a in ds]
        if len(set(P))==6 and len(set(old))==len(ds) and 0 not in old:
            return p,P,Q,old
    raise ArithmeticError


def modular_filter(data,tr,seed,k):
    p,P,Q,old = data
    i,j,h = tr
    a,b,c = (old[i] for i in seed)
    A,B,C,D = Q[i]-Q[j],P[i]-P[j],Q[i]-Q[h],P[i]-P[h]
    det = A*D-B*C
    x = ((b-a)*D-(c-a)*B)*pow(det%p,-1,p)%p
    y = (A*(c-a)-C*(b-a))*pow(det%p,-1,p)%p
    if (x-P[i])*(y-Q[i])%p!=a:
        return "norm"
    values = {(x-r)*(y-s)%p for r,s in zip(P,Q)}
    return "palette" if len(values-set(old))>8-k else None


@cache
def formal_ring(e):
    R,eta,t=ring("eta,t",QQ)
    u=Symbol("eta")
    f=R.from_expr(cyclotomic_poly(e,u))
    return R,eta,t,f


def exact_data(e,W,sites,ds):
    R,eta,t,cyclo=formal_ring(e)
    scale=t**W
    def phase(x,a):
        return t**(W+x)*eta**(a%e) % cyclo
    P=[phase(x,a) for x,a in sites]
    Q=[phase(-x,-a) for x,a in sites]
    L=[(2*scale-phase(x,a)-phase(-x,-a))%cyclo for x,a in ds]
    return cyclo,scale,P,Q,L


def exact_check(data,tr,seed,k):
    f,H,P,Q,L=data
    i,j,h=tr
    a,b,c=(L[t] for t in seed)
    A,B,C,D=Q[i]-Q[j],P[i]-P[j],Q[i]-Q[h],P[i]-P[h]
    den=(A*D-B*C)%f
    assert den
    x=((b-a)*D-(c-a)*B)%f
    y=(A*(c-a)-C*(b-a))%f
    if (H*(x*y+den**2)-den*(x*Q[i]+y*P[i]+a*den))%f:
        return "norm",None
    if not x or not y or not (x*y-den**2)%f:
        return "always circular or central",None
    old={(den*v)%f for v in L}
    actual={(a*den+x*(Q[i]-I)+y*(P[i]-J))%f for I,J in zip(Q,P)}
    if len(actual-old)>8-k:
        return "palette",None
    return "persistent",(x,y,den)


def analyze(template):
    e,W,k,sites=template
    ds=chord_rows(sites,e)
    assert len(ds)==k
    # 2521 is prime and 2520 is divisible by every torsion order 1..7.
    # Two distinct parameter values provide inexpensive nonidentity witnesses.
    slices=[sample(e,sites,ds,2521,o) for o in (11,103)]
    data=exact_data(e,W,sites,ds)
    f=data[0]
    counts=Counter()
    pins=[]
    for tr in triangles(k):
        for labels in product(range(k),repeat=3):
            reason=None
            for sl in slices:
                reason=modular_filter(sl,tr,labels,k)
                if reason:
                    break
            if reason:
                counts[reason]+=1
                continue
            reason,coord=exact_check(data,tr,labels,k)
            counts[reason]+=1
            if coord:
                x,y,d=coord
                if not any(not (x*D-X*d)%f and not (y*D-Y*d)%f for X,Y,D in pins):
                    pins.append(coord)
    # Each nonpersistent seed vanishes on a nonzero norm or a single
    # mandatory palette product. Degrees below refer to the free phase T.
    limit=(10*counts["norm"]+(48 if k==8 else 90)*counts["palette"])*W
    return len(pins),limit,counts


def main():
    here=Path(__file__).parent
    _,templates=run_path(str(here/"oneparam-catalog.py"))["main"]()
    by_chords={7:Counter(),8:Counter()}
    total=Counter()
    exceptions=[]
    for i,template in enumerate(templates):
        e,W,k,sites=template
        if k not in by_chords:
            continue
        pins,limit,counts=analyze(template)
        by_chords[k][pins]+=1
        total[k]+=limit
        if pins:
            exceptions.append((i,pins,template))
    for k in sorted(by_chords):
        print("Chords",k,"families by persistent noncentral off-circle positions",sorted(by_chords[k].items()),
              "isolated seed incidence bound",total[k])
    print("Persistent templates:",exceptions)


if __name__=="__main__":
    main()
