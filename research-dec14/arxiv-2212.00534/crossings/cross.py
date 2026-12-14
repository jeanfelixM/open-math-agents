"""Truth table of one color, top-left to bottom-right (closed-port convention).
A box has odd length in sites, encoded by two bits per site, upper then lower.
Color chosen on even-numbered gaps. Input is two unconditioned iid words.
"""
from functools import cache
from itertools import product,combinations
from collections import Counter
import sys

@cache
def ports(w,parity):
    S=[0]
    for b in w:S.append(S[-1]+b)
    active=tuple(range(parity,len(S),2))
    E=[]
    L=R=0
    for i in active:
        if S[i]==min(S[:i+1]):L|=1<<(i//2)
        if S[i]==min(S[i:]):R|=1<<(i//2)
        for j in active:
            if i<j and S[i]==S[j]==min(S[i:j+1]):
                E.append((1<<(i//2))|(1<<(j//2)))
    return tuple(E),L,R

def top(u,d,parity,strict=False):
    a,l,_=ports(u,parity)
    b,_,r=ports(d,parity)
    if strict: # allow closed corner as a port only via some internal edge
        if not parity and not any(e&1 for e in a+b):l &= ~1
        if parity and not any(e&(1<<(len(u)//2)) for e in a+b):r &= ~(1<<(len(u)//2))
    while True:
        t=l
        for e in a+b:
            if l&e:l|=e
        if l==t:return bool(l&r)

@cache
def cross(l,parity,strict):
    num=1<<(2*l)
    data=bytearray(num)
    for i in range(num):
        u=tuple(2*((i>>(2*k))&1)-1 for k in range(l))
        d=tuple(2*((i>>(2*k+1))&1)-1 for k in range(l))
        data[i]=top(u,d,parity,strict)
    return data

def events(n,start,minimum,strict):
    boxes=[(a,b) for a in range(n) for b in range(a+minimum,n+1,2)]
    arrays=[(a,(1<<(2*(b-a)))-1,cross(b-a,(a+start)%2,strict)) for a,b in boxes]
    counts=Counter()
    for i in range(1<<(2*n)):
        r=sum(d[(i>>(2*a))&mask]<<j for j,(a,mask,d) in enumerate(arrays))
        counts[r]+=1
    return boxes,counts

def upset_counts(k,c):
    v=[c.get(i,0) for i in range(1<<k)]
    for j in range(k):
        for i in range(1<<k):
            if i & (1<<j)==0:v[i]+=v[i|(1<<j)]
    return v

def tests(wide,start,minimum,strict):
    boxes,c=events(wide,start,minimum,strict)
    k=len(boxes)
    print("scan",wide,start,minimum,strict,len(boxes),len(c))
    for negated in (0,1):
        nv=(1<<k)-1 if negated else 0
        v=upset_counts(k,{i^nv:s for i,s in c.items()})
        def words(x):
            return [boxes[i] for i in range(k) if x>>i&1]
        def check(x,y):
            t=v[0]*v[x|y]-v[x]*v[y]
            if t<0:
                print("neg",negated,words(x),words(y),v[x],v[y],v[x|y],v[0],t,flush=True)
                return True
        for i,j in combinations(range(k),2):
            if check(1<<i,1<<j):return True
        for i in range(k):
            for y in range(1,1<<k):
                if not y&(1<<i) and check(1<<i,y):return True
        if k<=16:
            for x in range(1,1<<k):
                z=(1<<k)-1-x
                y=z
                while y>x:
                    if check(x,y):return True
                    y=(y-1)&z
    print("no negative intersections",flush=True)
    return False

if __name__=="__main__":
    for n in range(3,8):
        for s in (0,1):
            for m,st in ((3,False),(1,False),(3,True)):
                tests(n,s,m,st)

