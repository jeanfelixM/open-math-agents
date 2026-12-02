"""Independent small-prime replay for the three-old-hit hosts."""

from itertools import combinations
from math import gcd,isqrt


def representatives(m):
    shapes=set()
    def rec(gaps,left):
        if len(gaps)==6:
            if left<gaps[0]: return
            G=tuple(gaps+[left])
            if G!=min(t[i:]+t[:i] for t in (G,G[::-1]) for i in range(7)): return
            s=[0]
            for gap in G[:-1]: s.append(s[-1]+gap)
            if gcd(m,*s)!=1: return
            if len({min(b-a,m-b+a) for a,b in combinations(s,2)})<=8:
                shapes.add(tuple(s))
            return
        low=gaps[0] if gaps else 1
        for g in range(low,left-(6-len(gaps))*low+1): rec(gaps+[g],left-g)
    rec([],m)
    return shapes


def check(m,start=1000):
    p=next(x for x in range(start,start+10000) if (x-1)%m==0
           and all(x%j for j in range(2,isqrt(x)+1)))
    g=next(x for x in range(2,p) if pow(x,m,p)==1 and len({pow(x,k,p) for k in range(m)})==m)
    unit=[pow(g,k,p) for k in range(m)]
    sites=[(v,pow(v,-1,p)) for v in unit]
    def distance(a,b):
        return (a[0]-b[0])*(a[1]-b[1])%p
    old={distance(sites[0],v) for v in sites[1:]}
    shapes=representatives(m)
    needed=2*min(len({distance(sites[i],sites[j]) for i,j in combinations(s,2)}) for s in shapes)-9
    assert needed>=3
    allpoints={(0,0)}
    for r in old:
        for t in range(1,p):
            x=(1+t)%p; y=(1+r*pow(t,-1,p))%p
            if x*y%p==1: continue
            if sum(distance((x,y),a) in old for a in sites)<needed: continue
            for u,v in sites: allpoints.add((u*x%p,v*y%p))
    high=0
    for s in shapes:
        core=[sites[i] for i in s]
        old={distance(a,b) for a,b in combinations(core,2)}
        sets=[((),old)]
        for q in allpoints:
            labels=old|{distance(q,v) for v in core}
            if len(labels)>8: continue
            extra=[]
            for chosen,S in sets:
                more=S|labels|{distance(q,v) for v in chosen}
                if len(more)<=8: extra.append((chosen+(q,),more))
            sets.extend(extra)
        high=max(high,max(len(chosen) for chosen,_ in sets))
    return p,len(shapes),high


if __name__=='__main__':
    for m,expected in ((7,1),(8,1),(9,4),(10,8),(11,20)):
        assert len(representatives(m))==expected
    for m in range(12,33):
        want=5 if m==12 else 2 if m in (18,24,30) else 1
        for start in (1000,3000,6000):
            p,total,w=check(m,start)
            if w==want: break
        print(m,p,total,w,flush=True)
        assert w==want
