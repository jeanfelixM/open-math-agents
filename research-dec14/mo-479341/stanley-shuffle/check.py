"""Independent finite checks for the noncrossing matching shuffle.

Python 3.10+ without optimization. Sites are zero-based, odd-lane first.
Enumerate by the partner of site zero and its two complete subintervals.
"""
from functools import lru_cache
from collections import Counter, deque
from itertools import combinations
from math import comb, factorial
from fractions import Fraction


def cat(n):
    return comb(2*n,n)//(n+1)


@lru_cache(None)
def diagrams(n):
    if n==0:
        return ((),)
    return tuple((2*i+1,)+tuple(x+1 for x in l)+(0,)+tuple(y+2*i+2 for y in r)
                 for i in range(n) for l in diagrams(i) for r in diagrams(n-1-i))


def compose(g,h):
    return tuple(g[i] for i in h)


def closure(moves):
    e=tuple(range(len(moves[0])))
    seen={e}
    q=deque([e])
    while q:
        x=q.popleft()
        for g in moves:
            y=compose(g,x)
            if y not in seen:
                seen.add(y)
                q.append(y)
    return seen


def sgn(p):
    return (-1)**sum(x>y for x,y in combinations(p,2))


def phase(g):
    r=g[0]%2
    assert all((u-v)%2==r for u,v in enumerate(g))
    assert sgn([x//2 for x in g[::2]])==sgn([x//2 for x in g[1::2]])
    return r


def group(n):
    g=closure(diagrams(n))
    count=1 if n==1 else factorial(n)**2//2
    assert Counter(map(phase,g))=={0:count,1:count}
    return len(g)


def local_norm():
    # Bound norm on the centered subspace by testing
    # 16 I - A^t A + (9/18) J >= 0, A the sum of the five translations.
    moves=[compose(w,(1,0,3,2,5,4)) for w in diagrams(3)]
    vertices=sorted(closure(moves))
    assert len(vertices)==18
    step=[{compose(g,x) for g in moves} for x in vertices]
    assert all(len(s)==5 for s in step)
    a=[[Fraction(16*(i==j)-len(x&y))+Fraction(1,2)
        for j,y in enumerate(step)] for i,x in enumerate(step)]
    pivots=[]
    for i in range(18):
        x=a[i][i]
        assert x>=0
        if not x:
            assert not any(a[i][i:])
            continue
        pivots.append(x)
        for j in range(i+1,18):
            for k in range(i+1,18):
                a[j][k]-=a[i][k]*a[j][i]/x
    # Equality on the constant vector and a nonzero centered vector.
    assert len(pivots)==15, len(pivots)
    return len(pivots)


def roles(n,i,d):
    return tuple(a%(2*n) for a in
                 (2*i-1,2*i,2*i+1,2*i+2,2*i+3,2*(i+d),2*(i+d)+1,2*(i+d)+2))


def passes(w,sites):
    return w[sites[0]]==sites[7] and all(w[x] in sites[1:-1] for x in sites[1:-1])


def selections(n):
    idx={(i,d):roles(n,i,d) for i in range(n) for d in range(2,n-1)}
    assert all(len(set(s))==8 for s in idx.values())
    designated=Counter()
    for i in range(n-2):
        for j in range(i+1,n):
            key=(n-1,2) if (i,j)==(0,n-1) else (i,max(j-i,2))
            t=[a//2 for a in idx[key][1:-1:2]]
            assert min(t)==i and j in t
            designated[key]+=1
    assert max(designated.values())==2
    # Two role lists can pass the same coloring iff all common roles agree.
    compatible={}
    for k,s in idx.items():
        compatible[k]=[l for l,t in idx.items() if k!=l and
                       all(x not in t or t[r]==x for r,x in enumerate(s))]
    allowed=set(diagrams(n))
    tests=Counter()
    pairs=Counter()
    trials=0
    for w in allowed:
        for k,s in idx.items():
            if not passes(w,s):
                continue
            tests[k]+=1
            old=[l for l in compatible[k] if passes(w,idx[l])]
            for l in old:
                assert set(s).isdisjoint(idx[l])
                pairs[k,l]+=1
            for pattern in diagrams(3):
                g=list(w)
                for r,y in enumerate(pattern):
                    g[s[r+1]]=s[y+1]
                g=tuple(g)
                assert g in allowed and passes(g,s)
                assert old==[l for l in compatible[k] if passes(g,idx[l])]
                trials+=1
    assert all(tests[i,d]==5*cat(d-2)*cat(n-d-2) for i,d in idx)
    assert all(num%25==0 for num in pairs.values())
    return trials,sum(pairs.values())


def height_checks(n):
    # The integer comparison uses second moments under exact counting.
    height_count=Counter()
    for w in diagrams(n):
        h=0
        top=0
        area=0
        for i,j in enumerate(w):
            h+=1 if i<j else -1
            assert h>=0
            area+=h
            top=max(h,top)
        assert h==0 and area==sum(j-i for i,j in enumerate(w) if i<j)
        height_count[top]+=1
    assert Counter(w[0] for w in diagrams(n))=={
        2*j+1:cat(j)*cat(n-1-j) for j in range(n)}
    if n<=8:
        high=Counter()
        low=Counter()
        dyck=Counter()
        for up in combinations(range(2*n+1),n):
            v=[1 if j in up else -1 for j in range(2*n+1)]
            heights=[0]
            for a in v:
                heights.append(heights[-1]+a)
            top,bot=max(heights),min(heights)
            high[top]+=1
            low[-bot]+=1
            p=heights.index(bot)
            circ=v[p:]+v[:p]
            assert circ[-1]==-1
            h=m=0
            for x in circ[:-1]:
                h+=x
                assert h>=0
                m=max(m,h)
            assert m<=top-bot and h==0
            dyck[m]+=1
        assert dyck==Counter({a:b*(2*n+1) for a,b in height_count.items()})
        for h in range(1,n+2):
            assert sum(v for a,v in high.items() if a>=h)==(comb(2*n+1,n-h) if n>=h else 0)
            assert sum(v for a,v in low.items() if a>=h)==comb(2*n+1,n-h+1)


if __name__=="__main__":
    print("group sizes", [group(n) for n in range(1,6)])
    print("local norm 4/5, residual rank",local_norm())
    total=0
    for n in range(1,11):
        assert len(set(diagrams(n)))==len(diagrams(n))==cat(n)
        height_checks(n)
        if n>=4:
            t,p=selections(n)
            print("n",n,"resamplings",t,"ordered compatible pairs",p)
            total+=t
    print("all checks passed, resamplings",total)

