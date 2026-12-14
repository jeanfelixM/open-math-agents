"""Restrict a token graph by both height and the number of bit changes.
All inequalities and final bounds use integers.
"""
from math import isqrt

def graph(H,d,weight=4):
    # word low bit first with a leading 1 as sentinel. The vertex's low bit
    # stores the phase flag. Edges stay inside the potential sublevel set.
    start,end=((2,2) if d==0 else (5,6))
    def inside(t):
        w=t>>1
        h=w.bit_length()-1
        r=((w^(w>>1))&((1<<(h-1))-1)).bit_count() if h>0 else 0
        return h+weight*r<=H
    def adj(s):
        w=s>>1
        h=w.bit_length()-1
        yield (w^((1<<h)-1))<<1
        t=((w+(3<<h))<<1)|1
        if inside(t):yield t
        if not s&1 and h and (w&1)==d:
            t=(((w>>1)+(1<<(h-1)))<<1)|1
            if inside(t):yield t
            if h>=2 and ((w>>1)&1)==d:
                yield (w>>2)<<1
    # Every queue has a separator transition and can therefore be continued.
    seen={start:0}
    vertices=[start]
    A=[]
    for s in vertices:
        row=[]
        for t in adj(s):
            j=seen.get(t)
            if j is None:
                j=len(vertices)
                seen[t]=j
                vertices.append(t)
            row.append(j)
        A.append(row)
    iend=seen[end]
    del seen,vertices
    rev=[[] for _ in A]
    for i,adjacent in enumerate(A):
        for j in adjacent:rev[j].append(i)
    good={iend:0}
    coacc=[iend]
    for t in coacc:
        for i in rev[t]:
            if i not in good:
                good[i]=len(coacc);coacc.append(i)
    del rev
    assert 0 in good
    return [tuple(good[t] for t in A[s] if t in good) for s in coacc]

def certify(H,d,weight=4,steps=250):
    A=graph(H,d,weight)
    def mv(u):
        return [sum(map(u.__getitem__,row)) for row in A]
    u=[1]*len(A)
    for _ in range(steps):u=mv(u)
    v=mv(mv(u))
    assert min(u)>0
    a=isqrt(min((y*10**10)//x for x,y in zip(u,v)))
    assert all(10**10*y>=a*a*x for x,y in zip(u,v))
    return H,d,weight,steps,len(A),a

if __name__=='__main__':
    print("H shift weight steps states lower_times_100000")
    for d in (0,1):
        print(*certify(42+d,d),flush=True)
