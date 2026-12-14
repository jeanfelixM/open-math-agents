from short_overlap import *
from swaps import event

def boundary(k,p,L,w,strict):
    q,a,b=interface(k,p)
    z=[0]; u=[]; d=[]; vertex=None
    if not p:vertex=0
    for i in range(L):
        top=(w>>(2*i))&1; bottom=(w>>(2*i+1))&1
        if p^(i&1):
            vertex=len(z);z.append(vertex)
            if top:join(z,vertex,u.pop()if u else 0)
            if bottom and d:join(z,vertex,d.pop())
        else:
            if top:u.append(vertex)
            if bottom:d.append(vertex)
    target=len(z);z.append(target)
    for x in d[:max(0,len(d)-b)]:
        if not strict or p or x!=0:join(z,x,target)
    y=[0]+([0]*a+u)[-a:]if a else [0]
    if not q:y.append(vertex)
    y+=list(reversed(d))[:b]+[len(z)+i for i in range(max(0,b-len(d)))]+[target]
    y=[z[i]if i<len(z)else i for i in y];y=tuple(y.index(i)for i in y)
    assert y in noncrossing(k+2)
    defect=0
    if strict:
        if p:defect=max(0,a-len(u))
        elif L==0:defect=a+1
        elif 0 in d and len(d)<=b:defect=k-b+len(d)
    return y,defect

def run(n,p):
    data=[event(n,p,h)for h in (False,True)]
    flips=sum(3<<(2*i)for i in range(n)if p^(i&1))
    for k in range(1,n+1):
        L=n-k;M=1<<(2*L);N=1<<(2*k)
        q,a,b=interface(k,p)
        for h in range(2):
            count=0
            for u in range(M):
                y,t=boundary(k,p,L,u,h)
                if h and not p and t and L:
                    assert y[t]==0 and all(y[i]==i and y.count(i)==1 for i in range(t+1,k+1))
                if h and p and t:assert all(y[i]==0 for i in range(1,t+1))
                lower=upper=mx=0;good=1
                for i in range(L-1,-1,-1):
                    upper+=2*(((u^flips)>>(2*i))&1)-1
                    lower+=2*(((u^flips)>>(2*i+1))&1)-1
                    good&=upper<=0 and lower<=0
                if L and good and not p:
                    assert y==tuple(0 if i<=a+1-q else i for i in range(k+2))and t==0
                for w in range(N):
                    x=response(k,p,w,t)
                    v=connected(x,y)
                    if v!=data[h][((w*M)+u)^flips]:raise ValueError((n,p,k,h,u,w,y,t,x,v))
                count+=N
        print(n,p,k,count*2,flush=True)
for n in (1,3,5,7,9):
 for p in (1,0):run(n,p)
