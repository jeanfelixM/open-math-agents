from check import *

@cache
def parts(n,h,l):
    if n==0: return ((),)
    if l<=0: return ()
    return tuple((i,)+p for i in range(min(n,h),0,-1) for p in parts(n-i,i,l-1))

@cache
def sums(nu,l):
    p=[0]
    for v in nu+(0,)*(l-len(nu)): p += [x+v for x in p]
    return tuple(p)

@cache
def hole(S):
    lo=S[0]
    hi=S[-1]
    h,l=hi[0],len(lo)
    candidates=[nu for nu in parts(sum(lo),h,l) if nu not in S and lo<nu<hi]
    if not candidates: return ()
    bds=tuple(map(max,zip(*(sums(mu,l) for mu in S))))
    return tuple(nu for nu in candidates if all(x<=y for x,y in zip(sums(nu,l),bds)))

def run(Lmax,area,nlim):
    seen=set()
    holes=set()
    k=0
    for L in range(1,Lmax+1):
        for A,B,U in paths(L,nlim,area):
            if len(A)<2:continue
            groups={}
            k+=1
            for v,S in imms(A,B,U).items():
                if not S or any(i>j>k for i,j,k in combinations(v,3)):continue
                F=tuple(sorted(S))
                groups[F]=v
                if F not in seen:
                    seen.add(F)
                    if hole(F):
                        if not holes or sum(F[0])<min(sum(x[0]) for x in holes):
                            print('HOLE',A,B,U,v,F,hole(F),flush=True)
                        holes.add(F)
            for F,v in groups.items():
                if F not in holes:continue
                for E,w in groups.items():
                    if E!=F and set(E)-set(F) and set(E)<=set(F)|set(hole(F)):
                        print('INCLUSION',A,B,U,v,F,w,E,flush=True)
                        return
        print('at length',L,'tested',k,'distinct sets',len(seen),'holes',len(holes),flush=True)
if __name__=='__main__':run(8,14,5)

