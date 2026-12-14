from collections import defaultdict, Counter
from itertools import permutations, combinations
from functools import cache
from fractions import Fraction as Q
import math
def parts(n, hi=None, low=1):
    if hi==None or hi>n: hi=n
    if n==0:
        yield ()
        return
    for i in range(low,hi+1):
        for p in parts(n-i, i,low):yield (i,)+p
@cache
def grade(p):return sum(p)
def sortedt(p):return tuple(sorted(p,reverse=True))
@cache
def perm(p):
    p1=[]
    for a in p:
        i=len(p1)
        p1+=list(range(i+1,i+a))+[i]
    return p1
def shape(v):
    seen=set()
    out=[]
    for i in range(len(v)):
        if i in seen:continue
        j=i;d=0
        while j not in seen:
            d+=1
            seen.add(j)
            j=v[j]
        out.append(d)
    return sortedt(out)
@cache
def overlaps(a,rho,d=None):
    k=sum(rho);w=perm(rho)
    if d==None:d=a
    ans=Counter()
    for j in range(1,min(d,k,a)+1):
        for subset in combinations(range(1,a),j-1):
            for target in permutations(range(k),j):
                maps=dict(zip((0,)+subset,target))
                ind=k
                for l in range(a):
                    if l not in maps:
                        maps[l]=ind
                        ind+=1
                cyc=list(maps[q] for q in range(a))
                v=w+list(range(k,ind))
                u=dict(zip(cyc,cyc[1:]+cyc[:1]))
                ans[shape([u.get(q,q) for q in v])]+=a
        for p in ans:
            if sum(p)==a+k-j:
                assert ans[p]%j==0
                ans[p]//=j
    return ans
@cache
def ch(p,d=None):
    if len(p)<2:return {p:1}
    a=p[-1];rho=p[:-1]
    ans=Counter()
    for term,m in ch(rho,d).items():ans[sortedt(term+(a,))]+=m
    for q,c in overlaps(a,rho,d).items():
        rem=None if d==None else d+sum(q)-sum(p)
        for t,m in ch(q,rem).items():ans[t]-=c*m
    return {t:m for t,m in ans.items() if m}
def split(p):return sortedt(x for a in p for x in ((a//2,a//2) if a%2==0 else (a,)))
def z(p):return math.prod(a**m*math.factorial(m) for a,m in Counter(p).items())
@cache
def obs(k,d=None):
    ans=Counter()
    for p in parts(k,low=3):
        q=split(p)
        for t,v in ch(q,d).items():ans[t]+=Q(v,z(p))
    return {t:m for t,m in ans.items() if m}
def show(poly):
    for t,v in sorted(poly.items(), key=lambda x:(-sum(x[0]),-max(x[0],default=0),x)):
        print(f'{str(v):>9}','*'.join(str(a)+('^'+str(m) if m>1 else '') for a,m in Counter(t).items()))
if __name__=="__main__":
    for m in range(3,19):
        o=obs(m,2);print(m)
        show({q:v for q,v in o.items() if len(q)<=2})
