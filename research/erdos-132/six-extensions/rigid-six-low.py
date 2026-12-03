"""Certified six-chord regular-polygon core extensions. Standard library only."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt
import sys


def masks(m):
    result = set()
    for indices in combinations(range(1,m),5):
        if gcd(m,*indices)>1: continue
        sites = 0,*indices
        old = {min(b-a,m-b+a) for a,b in combinations(sites,2)}
        if len(old)==6:
            result.add(min(tuple(sorted((s*(x-b))%m for x in sites)) for b in sites for s in (-1,1)))
    return sorted(result)


def witness():
    # Each coordinate below is (a+b sqrt(3))/2; each squared length has denominator four.
    core=[((2,0),(0,0)), ((0,1),(1,0)), ((1,0),(0,1)),
          ((-1,0),(0,1)), ((0,-1),(1,0)), ((-2,0),(0,0))]
    other=[((0,0),(0,0)), ((1,0),(-2,1)), ((-1,0),(-2,1)),
           ((-1,1),(1,1)), ((1,-1),(1,1)), ((0,0),(0,2))]
    def dist(p,q):
        a,b=p[0][0]-q[0][0],p[0][1]-q[0][1]
        c,d=p[1][0]-q[1][0],p[1][1]-q[1][1]
        return a*a+3*b*b+c*c+3*d*d,2*a*b+2*c*d
    o=((0,0),(0,0))
    assert len({dist(p,q) for p,q in combinations(core,2)})==6
    assert all(dist(p,o)!=(4,0) for p in other)
    assert Counter(dist(p,q) for p,q in combinations(core+other,2))=={
        (4,0):18,(8,-4):12,(16,-4):12,(12,0):6,(8,4):6,(8,0):6,(16,0):3,(16,-8):3}


class Host:
    def __init__(self,m):
        self.m = m
        degree = 4*sum(gcd(i,m)==1 for i in range(1,m+1))
        den = 32*320**(degree-1)
        self.S = 1 << (2*den.bit_length()+160)
        self.sep = self.S//den
        self.zero = (0,0)
        self.one = self.S,self.S
        self.origin = self.zero,self.zero
        pi = self.sub(self.times(self.atan(5),16), self.times(self.atan(239),4))
        angle = self.divide_int(self.times(pi,2),m)
        assert 0<angle[0]<angle[1]<self.S
        unit = self.trig(angle,False),self.trig(angle,True)
        self.verts = [(self.one,self.zero)]
        for i in range(1,m):
            self.verts.append(self.complex_mul(self.verts[-1],unit))
        self.old = [self.times(self.sub(self.one,z[0]),2) for z in self.verts[:m//2+1]]
        self.solutions = lru_cache(maxsize=None)(self.solve)

    @staticmethod
    def add(a,b): return a[0]+b[0],a[1]+b[1]
    @staticmethod
    def sub(a,b): return a[0]-b[1],a[1]-b[0]
    @staticmethod
    def neg(a): return -a[1],-a[0]
    @staticmethod
    def times(a,n): return n*a[0],n*a[1]
    @staticmethod
    def divide_int(a,n): return a[0]//n,-(-a[1]//n)
    def mul(self,a,b):
        v = (a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return min(v)//self.S,-(-max(v)//self.S)
    def sq(self,a):
        lo = 0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2)
        return lo//self.S, -(-max(a[0]**2,a[1]**2)//self.S)
    def inv(self,a):
        assert a[0]>0
        return self.S**2//a[1],-(-self.S**2//a[0])
    def sqrt(self,a):
        assert a[1]>=0
        return isqrt(max(0,a[0])*self.S),isqrt(a[1]*self.S)+1
    def complex_mul(self,a,b):
        return (self.sub(self.mul(a[0],b[0]),self.mul(a[1],b[1])),
                self.add(self.mul(a[0],b[1]),self.mul(a[1],b[0])))
    def dist(self,a,b):
        return self.add(self.sq(self.sub(a[0],b[0])),self.sq(self.sub(a[1],b[1])))
    def atan(self,k):
        total=self.zero; power=k; n=0
        while True:
            d=(2*n+1)*power
            term=(self.S//d,-(-self.S//d))
            if term[1]<=1: return (total[0]-1,total[1]+1)
            total=(self.add if n%2==0 else self.sub)(total,term)
            n+=1; power*=k*k
    def trig(self,x,sine):
        n=int(sine); term=x if sine else self.one;total=term;x2=self.sq(x);sgn=-1
        while True:
            term=self.divide_int(self.mul(term,x2),(n+1)*(n+2));n+=2
            if term[1]<=1: return total[0]-1,total[1]+1
            total=(self.add if sgn==1 else self.sub)(total,term);sgn=-sgn
    @staticmethod
    def hull(a,b):
        return tuple((min(u[0],v[0]),max(u[1],v[1])) for u,v in zip(a,b))
    def tiny(self,a):
        return 2*max(i[1]-i[0] for i in a)<self.sep
    def same(self,a,b):
        return self.tiny(self.hull(a,b))

    def solve(self,gap,k,l):
        """Two-circle intersections with first anchor 1 and second exp(2pi i gap/m)."""
        D,A,B=self.old[min(gap,self.m-gap)],self.old[k],self.old[l]
        inv=self.inv(D)
        t=self.divide_int(self.mul(self.sub(self.add(A,D),B),inv),2)
        radial=self.sub(self.mul(A,inv),self.sq(t))
        if radial[1]<0: return ()
        side=self.sqrt(radial)
        v=self.verts[gap];d=self.sub(v[0],self.one),v[1]
        roots=[]
        for h in (side,self.neg(side)):
            x,y=self.complex_mul(d,(t,h));p=self.add(self.one,x),y
            if any(self.same(p,v) for v in (self.origin,self.verts[k],self.verts[-k])): continue
            assert self.tiny(p)
            ds=tuple(self.dist(p,v) for v in self.verts)
            roots.append((p,ds))
        return tuple(roots)

    @staticmethod
    def certainly_new(ds,old):
        return [v for v in ds if all(u[0]>v[1] or v[0]>u[1] for u in old)]

    @staticmethod
    def labels(palettes):
        intervals=sorted({v for palette in palettes for v in palette})
        end=None; ids={}; current=-1
        for v in intervals:
            if end is None or v[0]>end: current+=1;end=v[1]
            else: end=max(end,v[1])
            ids[v]=current
        return [frozenset(ids[v] for v in palette) for palette in palettes]

    def check(self,mask):
        m=self.m;idx={min(b-a,m-b+a) for a,b in combinations(mask,2)};assert len(idx)==6
        old=[self.old[k] for k in idx]; groups=[]
        for a,b in combinations(mask,2):
            offsets=[(c-a)%m for c in mask]
            for k,l in product(idx,repeat=2):
                for p,ds in self.solutions(b-a,k,l):
                    new=self.certainly_new((ds[j] for j in offsets),old)
                    if len(self.labels([new])[0])>2: continue
                    z=self.complex_mul(self.verts[a],p)
                    assert self.tiny(z)
                    for j,g in enumerate(groups):
                        union=self.hull(g,z)
                        if self.tiny(union): groups[j]=union;break
                    else: groups.append(z)
        observations=[self.certainly_new((self.dist(g,self.verts[j]) for j in mask),old) for g in groups]
        palettes=self.labels(observations)
        allowed=set(p for p in palettes if len(p)<=2)
        unions=allowed|{a|b for a,b in combinations(allowed,2) if len(a|b)<=2}
        cap=max((sum(p<=s for p in palettes) for s in unions),default=0)
        assert cap<=6
        # Try every common core palette, its subsets of pins, and the optional centre.
        maximal=set()
        for s in unions:
            maximal.add(tuple(i for i,p in enumerate(palettes) if p<=s))
        best=1  # the unique centre alone contributes at most one new label
        checked=set()
        for ids in maximal:
            for n in range(len(ids),0,-1):
                if n+1<=best: break
                for chosen in combinations(ids,n):
                    if chosen in checked: continue
                    checked.add(chosen)
                    mutual=[self.dist(groups[i],groups[j]) for i,j in combinations(chosen,2)]
                    evidence=[v for i in chosen for v in observations[i]]+self.certainly_new(mutual,old)
                    if len(self.labels([evidence])[0])>2: continue
                    best=max(best,n)
                    centre=self.certainly_new([self.one]+[self.dist(groups[i],self.origin) for i in chosen],old)
                    if len(self.labels([evidence+centre])[0])<=2: best=max(best,n+1)
        return cap,best


if __name__=='__main__':
    witness()
    for m in list(map(int,sys.argv[1:])) or range(6,33):
        shapes=masks(m)
        if not shapes: continue
        host=Host(m)
        pairs=[host.check(s) for s in shapes]
        caps=Counter(p[0] for p in pairs);total=Counter(p[1] for p in pairs)
        print(m,len(shapes),'common palette caps',sorted(caps.items()),'outside caps (centre allowed)',sorted(total.items()),flush=True)
        assert max(caps)<10
        host.solutions.cache_clear()
