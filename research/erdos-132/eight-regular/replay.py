"""Independent mask and modular regression check for hosts 12 through 32.

The large-prime norm certificate is regular.py. Here the prime is deliberately
small so that every point on a possible modular anchor-circle is scanned.
"""

from itertools import combinations
from math import gcd,isqrt


def representatives(m):
    seen=set()
    def rec(gaps,left):
        if len(gaps)==7:
            final=gaps+[left]
            if left<gaps[0]: return
            G=tuple(final)
            if G!=min(t[i:]+t[:i] for t in (G,G[::-1]) for i in range(8)): return
            p=[0]
            for gap in G[:-1]: p.append(p[-1]+gap)
            if gcd(m,*p)!=1: return
            distances={min(v-u,m-v+u) for u,v in combinations(p,2)}
            if len(distances)<=8: seen.add(tuple(p))
            return
        minimum=gaps[0] if gaps else 1
        for g in range(minimum,left-(7-len(gaps))*minimum+1):
            rec(gaps+[g],left-g)
    rec([],m)
    return seen


def run(m):
    p=next(x for x in range(1000,6000) if (x-1)%m==0
           and all(x%j for j in range(2,isqrt(x)+1)))
    g=next(x for x in range(2,p) if pow(x,m,p)==1 and len({pow(x,k,p) for k in range(m)})==m)
    unit=[pow(g,k,p) for k in range(m)]
    sites=[(v,pow(v,-1,p)) for v in unit]
    distance=lambda a,b: (a[0]-b[0])*(a[1]-b[1])%p
    old={distance(sites[0],v) for v in sites[1:]}
    shapes=representatives(m)
    minlabels=min(len({distance(sites[i],sites[j]) for i,j in combinations(s,2)}) for s in shapes)
    needed=2*minlabels-8
    assert needed>=4
    allpoints={(0,0)}
    for r in old:
        for t in range(1,p):
            x=(1+t)%p; y=(1+r*pow(t,-1,p))%p
            if x*y%p==1: continue
            if sum(distance((x,y),a) in old for a in sites)<needed: continue
            for v,w in sites: allpoints.add((v*x%p,w*y%p))
    high=0
    for s in shapes:
        core=[sites[i] for i in s]
        old={distance(a,b) for a,b in combinations(core,2)}
        maybe=[(q,{distance(q,v) for v in core}|old) for q in allpoints]
        maybe=[(q,d) for q,d in maybe if len(d)<=8]
        # Add each point sequentially, including its distances to all prior pins.
        sets=[((),old)]
        for q,palette in maybe:
            extra=[]
            for chosen,labels in sets:
                more=labels|palette|{distance(q,v) for v in chosen}
                if len(more)<=8: extra.append((chosen+(q,),more))
            sets.extend(extra)
        high=max(high,max(len(chosen) for chosen,_ in sets))
    print(m,len(shapes),high,flush=True)
    assert high==(4 if m==12 else 1)


if __name__=='__main__':
    for m in range(12,33): run(m)
