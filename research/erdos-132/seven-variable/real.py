"""Use real projection coordinates for torsion-free and antipodal families."""
from collections import Counter
from functools import cache
from itertools import combinations,product
import sys
from sympy import QQ
from sympy.polys.rings import ring
from variable import eliminate,inverse,max_extra,read_patterns,select_masks,symmetries


R,s=ring("s",QQ)
@cache
def cosine(j):
    if j<0: return cosine(-j)
    if j==0: return R(2)
    if j==1: return s
    return s*cosine(j-1)-cosine(j-2)
@cache
def sine(j):
    if j<0: return -sine(-j)
    if j==0: return R.zero
    if j==1: return R.one
    return s*sine(j-1)-sine(j-2)


@cache
def real_possible(q):
    # Map (-2,2) onto the positive half-line, then apply the sign criterion.
    n=q.degree()
    transformed=sum((c*(2*(s-1))**j*(1+s)**(n-j) for (j,),c in q.items()), R.zero)
    coeff=transformed.values()
    return min(coeff)<0<max(coeff)


def compute(n):
    d,sites=read_patterns()[n]
    assert d<=2
    A=[(-1)**b*cosine(j) for j,b in sites]
    B=[(-1)**b*sine(j) for j,b in sites]
    chords=list(dict.fromkeys(2-(-1)**((u-v)%2)*cosine(i-j)
                              for (i,u),(j,v) in combinations(sites,2)))
    k=len(chords); room=8-k
    actions=symmetries(d,sites); masks=select_masks(sites,actions,k)
    trivial=R.one
    for m in range(d,33,d):
        h=cosine(m)-2
        h=h.exquo(h.gcd(h.diff(s)))
        trivial*=h.exquo(h.gcd(trivial))
    survive={}
    v=4-s*s
    for step,(i,j,h) in enumerate(masks,1):
        a,b=A[i]-A[j],B[i]-B[j]
        c,e=A[i]-A[h],B[i]-B[h]
        D=a*e-b*c
        old={t*D for t in chords}
        for u,w,t in product(chords,repeat=3):
            X=(w-u)*e-(t-u)*b; Y=(t-u)*a-(w-u)*c
            N=D*u+A[i]*X+B[i]*Y
            if N==D or N==2*D: continue
            F=v*(X*X-(N-D)*D)+Y*Y
            vals=[N-X*aj-Y*bj for aj,bj in zip(A,B)]
            generic,qs=eliminate(F,(D,N-D,N-2*D),vals,old,room,trivial,real_possible)
            if generic:
                raise ValueError(("generic pin",n,i,j,h,u,w,t,X,Y,D))
            for q in qs:
                inv=inverse(D%q,q)
                px,py=X*inv%q,Y*inv%q
                pts=survive.setdefault(q,set())
                for epsilon,offset,r,_ in actions:
                    eta=QQ((-1)**r,2)
                    P=eta*(cosine(offset)*px-epsilon*sine(offset)*py)%q
                    Q=eta*(v*sine(offset)*px+epsilon*cosine(offset)*py)%q
                    pts.add((P,Q))
        print("progress",n,step,len(masks),"possible factors",len(survive),flush=True)
    bounds=Counter()
    for q,points in survive.items():
        inv=inverse(v%q,q)
        core=[(a/2%q,v*b/2%q) for a,b in zip(A,B)]
        old={p%q for p in chords}
        assert len(old)==k and len(core)==len(set(core))==7
        dist=lambda a,b:((a[0]-b[0])**2+inv*(a[1]-b[1])**2)%q
        high=max_extra(points|{(R.zero,R.zero)},core,old,dist)
        if high>=3:
            assert n==0 and high==3 and q==s*s+2*s-1
        bounds[(q.degree(),len(points),high)]+=1
    print("summary",n,d,k,len(masks),len(survive),sorted(bounds.items()),flush=True)
    assert all(high<10 for _,_,high in bounds)
    return bounds


if __name__=="__main__":
    for n in map(int,sys.argv[1:]): compute(n)
