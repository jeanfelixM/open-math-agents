"""Exhaustive certificate for finite cyclic eight-point cores."""

import sys
from functools import cache
from math import gcd
from sympy import totient
from masks import masks


@cache
def field(m, low):
    degree=int(totient(2*m if low else m))
    threshold=1<<((32 if low else 9)*degree)
    power=1
    while 2*m*power<=threshold: power*=3
    for k in range(1,100000):
        p=1+2*m*power*k
        if power*power<=p: raise ArithmeticError('small prime factor bound')
        # A prime divisor of p must be 1 modulo power by the order of a.
        if pow(2,p-1,p)!=1: continue
        if not any(pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//3,p)-1,p)==1
                   for a in range(2,30)): continue
        size=2*m if low else m
        for a in range(2,1000):
            root=pow(a,(p-1)//size,p)
            if len({pow(root,j,p) for j in range(size)})==size:
                return p,root
    raise ArithmeticError('no certified prime')


class Arithmetic:
    def __init__(self,p):
        self.p=p
        q=p-1; s=0
        while q%2==0:
            s+=1; q//=2
        self.q,self.s=q,s
        v=2
        while pow(v,(p-1)//2,p)!=p-1: v+=1
        self.v=v; self.c=pow(v,q,p)
    @cache
    def sqrt(self,a):
        p=self.p
        if a==0: return 0
        t=pow(a,self.q,p)
        if pow(t,1<<(self.s-1),p)!=1: return None
        c,s=self.c,self.s
        r=pow(a,(self.q+1)//2,p)
        while t!=1:
            u=t;j=0
            while u!=1: u=u*u%p;j+=1
            b=pow(c,1<<(s-j-1),p)
            c=b*b%p
            r=r*b%p; t=t*c%p; s=j
        assert r*r%p==a
        return r
    def sqrt2(self,a):
        root=self.sqrt(a)
        if root is not None: return root
        return self.p*self.sqrt((a*pow(self.v,-1,self.p))%self.p)
    def add(self,a,b):
        p=self.p
        return (a%p+b%p)%p+p*((a//p+b//p)%p)
    def sub(self,a,b):
        p=self.p
        return (a%p-b%p)%p+p*((a//p-b//p)%p)
    def scale(self,a,s):
        p=self.p
        return (a%p*s)%p+p*((a//p*s)%p)
    def mul(self,a,b):
        p=self.p
        if a<p and b<p: return a*b%p
        return (a%p*(b%p)+self.v*(a//p)*(b//p))%p+p*((a%p*(b//p)+a//p*(b%p))%p)
    def dist(self,a,b):
        return self.mul(self.sub(a[0],b[0]),self.sub(a[1],b[1]))
    def quadratic(self,j,b,c):
        p=self.p
        assert j%p
        d=self.sqrt2((b*b-4*j*c)%p)
        den=pow(2*j,-1,p)
        return {self.scale(self.add(-b%p,self.scale(d,sgn)),den) for sgn in (-1,1)}


def pin_library(m,min_old):
    low=min_old<6
    p,g=field(m,low)
    ar=Arithmetic(p)
    root=g*g%p if low else g
    W=[pow(root,i,p) for i in range(m)]
    sites=[(W[i],W[-i]) for i in range(m)]
    chord=[(2-a-b)%p for a,b in sites]
    all_old=set(chord[1:])
    rotations={(0,0)}
    for j in range(1,m//2+1):
        A,B=(1-W[-j])%p,(1-W[j])%p
        den=pow(2*A,-1,p)
        for a in all_old:
            for b in all_old:
                E=(b-a-chord[j])%p
                d=ar.sqrt((E*E-4*a*chord[j])%p)
                if d is None: continue
                for e in {d,-d}:
                    u=(E+e)*den%p
                    assert u
                    z=(1+u)%p
                    y=(1+a*pow(u,-1,p))%p
                    if z*y%p==1: continue
                    if sum((z-v)*(y-w)%p in all_old for v,w in sites) >= max(3,2*min_old-8):
                        rotations.add((z,y));rotations.add((y,z))
    all_pins={(z*a%p,y*b%p) for z,y in rotations for a,b in sites}
    extra_free=set()
    if low:
        for a in range(m):
            v,w=pow(g,a,p),pow(g,-a,p)
            U={(v*b+w*c)%p for c,b in sites}
            for line in U:
                for old in all_old:
                    for r in ar.quadratic(1,-line,1-old):
                        if r not in (0,1,p-1): all_pins.add((ar.scale(r,v),ar.scale(r,w)))
            if m==8 and a%2:
                # If two free pins coexist, they have a common positive radius.
                for gap in all_old:
                    for old in all_old:
                        for r in ar.quadratic(gap,0,-old):
                            if r not in (0,1,p-1):
                                extra_free.add((ar.scale(r,v),ar.scale(r,w)))
                    for line in U:
                        for r in ar.quadratic(gap-1,line,-1):
                            if r not in (0,1,p-1):
                                extra_free.add((ar.scale(r,v),ar.scale(r,w)))
    return ar,sites,chord,all_pins,extra_free


def max_extensions(ar,pins,extra,old,cap):
    @cache
    def between(i,j):
        d=ar.dist(pins[i],pins[j])
        return frozenset() if d in old else frozenset((d,))
    def expand(chosen,available,used):
        best=len(chosen)
        for k,i in enumerate(available):
            if len(chosen)+len(available)-k<=best: break
            labels=used|extra[i]
            for j in chosen: labels|=between(i,j)
            if len(labels)>cap: continue
            future=[j for j in available[k+1:] if len(labels|extra[j]|between(i,j))<=cap]
            best=max(best,expand(chosen+[i],future,labels))
        return best
    return expand([],list(range(len(pins))),frozenset())


def one_free_completion(m,ar,sites,core,old,data,size):
    """Test a final free pin after a largest compatible anchored set is fixed."""
    p,g=field(m,True)
    ph=[pow(g,i,p) for i in range(2*m)]
    cap=8-len(old)
    records=[]
    def collect(chosen,available,used):
        if len(chosen)==size:
            records.append((chosen,used)); return
        for k,(w,e) in enumerate(available):
            more=(used|e|{ar.dist(w,a) for a in chosen})-old
            if len(more)<=cap:
                future=[(v,f) for v,f in available[k+1:]
                        if len((more|f|{ar.dist(w,v)})-old)<=cap]
                collect(chosen+[w],future,more)
    collect([],data,set())
    assert records and all(len(e)==4 for points,e in records)
    axes=[]
    for j in range(m):
        u,v=ph[j],ph[-j]
        proj={(u*y+v*x)%p for x,y in core}
        if len(proj)==4: axes.append((u,v,proj))
    for points,S in records:
        e,f=list(S)[:2]
        for u,v,proj in axes:
            for a in proj:
                for b in proj-{a}:
                    r=ar.scale(ar.sub(f,e),pow((a-b)%p,-1,p))
                    w=ar.scale(r,u),ar.scale(r,v)
                    if {ar.dist(w,c) for c in core}==S and all(ar.dist(w,c) in old|S for c in points):
                        return 1
    return 0


def run(m):
    shapes=masks(m)
    if not shapes: return
    minimum=min(q.bit_count() for x,q in shapes)
    ar,sites,chord,anchored,free=pin_library(m,minimum)
    # Distance along the coordinate ring is evaluated once per host vertex.
    tables={w:[ar.dist(w,a) for a in sites] for w in anchored|free}
    maximum=0
    hist={}
    witness=None
    for coords,bits in shapes:
        old={chord[j] for j in range(1,m//2+1) if bits>>j&1}
        cap=8-len(old)
        possible=[]
        for w,vals in tables.items():
            e=frozenset(vals[j] for j in coords)-old
            if len(e)<=cap: possible.append((w,e))
        def solve(data):
            return max_extensions(ar,[w for w,e in data],[e for w,e in data],old,cap)
        n=solve(possible)
        if len(old)==4:
            assert m in (8,9)
            data=[(w,e) for w,e in possible if w in anchored]
            size=solve(data)
            core=[sites[i] for i in coords]
            n=max(n,size+one_free_completion(m,ar,sites,core,old,data,size))
        hist[n]=hist.get(n,0)+1
        if witness is None or n>maximum:
            maximum=n; witness=coords
    print(m,'masks',len(shapes),'library',len(tables),'max extra',maximum,'witness',witness,
          'histogram',sorted(hist.items()),flush=True)
    assert maximum<9
    return maximum


if __name__=='__main__':
    for entry in sys.argv[1:] or list(range(8,33)): run(int(entry))
