"""Small executable test of constant-state transducer powering and first returns.

Usage: python3 -B verify-queue-transducers.py [--long]
The algorithm deliberately uses a small threshold for easy verification.
Polynomial matrices are sparse. No path in the products stores a full
intermediate queue. The last event of each round has to be a removal.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from sys import argv
from math import comb

def solve(q, allowed, N, H, K=None):
    """Count all lengths 0..N with allowed pairs of residues mod q."""
    C = 2*N
    if K is None:
        # At most N removals in a complete path. The first round takes >=1.
        K = 1+(N-1)//(H+1)
    Q = range(q)
    controls = list(product(Q, repeat=2))
    empty = [((a,a,False), ()) for a in Q]
    s0 = empty[0]
    # The pair (x,y) is stage+pushes, stage+pops, modulo q.
    # A prefix mode of '+' forbids reading an input until a separator.
    # Record the last removal explicitly so the final condition is local.
    def one(s):
        x,y,mode=s
        xp,yp=(x+1)%q,(y+1)%q
        yield None,xp,1,(xp,y,'+')
        if (xp,yp) in allowed:
            yield None,None,2,(xp,yp,'|')
        if mode!='+':
            for letter in Q:
                if (letter,yp) in allowed:
                    yield letter,None,1,(x,yp,'-')

    @lru_cache(maxsize=None)
    def step(state):
        if len(state)==3:
            return tuple(one(state))
        p,l,bit,_=state
        edges=[]
        # Order the non-synchronizing moves at every composition.
        for u,v,c,p2 in step(p):
            if v is None:
                if not bit:
                    edges.append((u,None,c,(p2,l,False,None)))
                continue
            for b,d,e,l2 in one(l):
                if b==v:
                    edges.append((u,d,c+e,(p2,l2,False,None)))
        for b,d,e,l2 in one(l):
            if b is None:
                edges.append((None,d,e,(p,l2,True,None)))
        return tuple(edges)

    def start(ctrl,guess):
        x,y,f=ctrl
        s=(x,y,'+' if f else '|')
        for u,v in guess:
            s=(s,(u,v,'|'),False,None)
        return s

    def end(state,guess):
        rows=[]
        while len(state)>3:
            state,t,_,_=state
            rows.append(t)
        rows.append(state)
        rows.reverse()
        if any(t[2]!='-' for t in rows):return None
        if any(t[:2]!=u for t,u in zip(rows,guess)):return None
        return (*rows[-1][:2],False)

    # Matrix entry M[a][cost,b] is a coefficient of the a,b polynomial.
    def matrix():
        return defaultdict(Counter)

    def unrestricted(k):
        B=matrix()
        for guess in product(controls,repeat=k-1):
            for x,y in controls:
                for f in (False,True):
                    # Only possible starts of a round at a low boundary.
                    if f and (x-y-1)%q:continue
                    ctrl=(x,y,f)
                    possible=[h for h in range(1,H+1) if (x-y-h)%q==0 and (not f or h==1)]
                    if not possible:continue
                    L=max(possible)
                    dp=[Counter() for _ in range(C+1)]
                    dp[0][start(ctrl,guess),(),()]=1
                    for cost in range(C+1):
                        for (s,u,v),freq in dp[cost].items():
                            if len(u) in possible and (not f or u==(x,)):
                                dst=end(s,guess)
                                if dst is not None:
                                    assert (dst[0]-dst[1]-len(v))%q==0
                                    B[ctrl,u][cost,(dst,v)]+=freq
                            for b,d,e,t in step(s):
                                if cost+e>C:continue
                                a=u if b is None else u+(b,)
                                z=v if d is None else v+(d,)
                                if len(a)>L or len(z)>H or (f and a and a!=(x,)):continue
                                dp[cost+e][t,a,z]+=freq
                        dp[cost].clear()
            step.cache_clear()
        return B

    def subtract_product(D,A,B):
        for src,row in A.items():
            for (p,mid),a in row.items():
                for (u,dst),b in B.get(mid,{}).items():
                    if p+u<=C:
                        D[src][p+u,dst]-=a*b
        for row in D.values():
            assert all(x>=0 for x in row.values())
            for key in list(row):
                if row[key]==0:del row[key]

    unrestricted_counts=[None]
    first=[None]
    total=matrix()
    removed=[]
    for k in range(1,K+1):
        B=unrestricted(k)
        unrestricted_counts.append(B)
        F=matrix()
        for src,row in B.items():F[src].update(row)
        before=sum(sum(v.values()) for v in B.values())
        for i in range(1,k):
            subtract_product(F,first[i],unrestricted_counts[k-i])
        first.append(F)
        for src,row in F.items():total[src].update(row)
        after=sum(sum(v.values()) for v in F.values())
        removed.append((before,after))
    for src in empty:
        x=(src[0][0]+1)%q
        total[src][1,((x,src[0][1],True),(x,))]+=1
        if (x,x) in allowed:
            total[src][2,empty[x]]+=1
    dp=[Counter() for _ in range(C+1)]
    dp[0][s0]=1
    for p in range(C):
        for src,a in dp[p].items():
            for (u,dst),b in total.get(src,{}).items():
                if p+u<=C:dp[p+u][dst]+=a*b
    return [dp[2*n][empty[n%q]] for n in range(N+1)],removed

def brute(N,q,allowed):
    result=[]
    for n in range(N+1):
        good=0
        def permitted(v,unused):
            if not unused:
                yield v
            else:
                i=(len(v)+1)%q
                for x in unused:
                    if (i,x%q) in allowed:
                        yield from permitted(v+(x,),unused-{x})
        for v in permitted((),set(range(1,n+1))):
            if not any(max(v[:i])>v[i]>min(v[i+1:]) for i in range(1,n-1)):
                good+=1
        result.append(good)
    return result

def main():
    long="--long" in argv
    for q,R,N,H in [(1,{(0,0)},10,1),(2,{(0,0),(1,1)},12 if long else 9,2),
                    (2,{(0,1),(1,0)},12 if long else 9,2),
                    (3,{(0,0),(1,1),(2,2),(1,0),(2,0),(0,1)},7 if long else 6,2)]:
        got,counts=solve(q,R,N,H)
        print('q',q,'pairs',sorted(R),'H',H,'counts',got,
              'unrestricted and first returns',counts,flush=True)
        if q==1:
            assert got==[comb(2*n,n)//(n+1) for n in range(N+1)]
        else:
            assert got==brute(N,q,R)
if __name__=='__main__':main()
