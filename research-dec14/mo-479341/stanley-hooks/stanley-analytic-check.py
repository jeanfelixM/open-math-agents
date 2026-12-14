"""Small exact checks for the prefix theorem and the two-edge increment. Standard Python."""
from functools import lru_cache
from itertools import combinations
from math import comb
from collections import defaultdict

@lru_cache(None)
def mates(n):
    if n == 0:
        return ((),)
    return tuple((2*j+1,) + tuple(x+1 for x in l) + (0,)
                 + tuple(x+2*j+2 for x in r)
                 for j in range(n) for l in mates(j) for r in mates(n-1-j))

def orders(n):
    return [tuple(x//2 for x in a[::2]) for a in mates(n)]

def witness(epsilon):
    coeffs = {tuple(range(6)): 1}
    for a,b,w in [(0,1,-1),(3,4,-1),(1,4,epsilon),(1,2,-1),(4,5,-1)]:
        other = {}
        for f,v in coeffs.items():
            other[tuple(b if i==a else a if i==b else i for i in f)] = w*v
        assert set(other).isdisjoint(coeffs)
        coeffs.update(other)
    assert len(coeffs)==32 and set(coeffs)<=set(orders(6))
    t=defaultdict(int)
    one=defaultdict(int)
    for f,v in coeffs.items():
        for i,j in enumerate(f):
            one[i,j] += v
        for a,b in combinations(range(6),2):
            t[a,b,f[a],f[b]] += v
    assert all(v==0 for v in one.values())
    for i,j in combinations(range(6),2):
        for a,b in combinations(range(6),2):
            d=(int(i==0)-int(i==1))*(int(j==3)-int(j==4))
            e=(int(a==1)-int(a==2))*(int(b==4)-int(b==5))
            assert t[i,j,a,b] == d*e and t[i,j,b,a] == epsilon*d*e

def elimination(rows, p=65521):
    basis = {}
    for r in rows:
        while r:
            x=min(r)
            if x not in basis:
                factor=pow(r[x],-1,p)
                basis[x]={j:(v*factor)%p for j,v in r.items()}
                break
            c=r[x]
            for j,v in basis[x].items():
                a=(r.get(j,0)-c*v)%p
                if a:
                    r[j]=a
                else:
                    r.pop(j,None)
    return len(basis)

def rank_tests(n):
    fns = orders(n)
    pairs=list(combinations(range(n),2))
    def rows(kind):
        for f in fns:
            r = {}
            if kind=='exterior':
                r.update({(0,i,f[i]):1 for i in range(n)})
            for i,j in pairs:
                a,b=f[i],f[j]
                if kind=='ordered':
                    r[1,i,j,a,b]=1
                elif a<b:
                    r[1,i,j,a,b]=1
                else:
                    r[1,i,j,b,a]= -1 if kind=='exterior' else 1
            yield r
    a,b,c=(elimination(rows(k)) for k in ('unordered','exterior','ordered'))
    target=1+(n-1)**2+(comb(n,2)-n)**2
    delta=n*(n-3)*(n-4)*(n-5)//12
    assert a==b==target and c==target+delta
    gaps=sum(all(3<=v-u and (v-u)%2==1 for u,v in zip(S,S[1:]+(S[0]+2*n,)))
             for S in combinations(range(2*n),4))
    assert gaps==delta
    print('n=%d, ranks %d, %d, %d. Increment %d.'%(n,a,b,c,delta),flush=True)

if __name__=='__main__':
    witness(1)
    witness(-1)
    print('Both 32-term identities pass.')
    for n in range(4,9):
        rank_tests(n)
