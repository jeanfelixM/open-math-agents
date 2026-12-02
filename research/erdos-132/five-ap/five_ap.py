"""Certify eight-distance planar completions of the fixed five-term progression."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


A=tuple(range(-2,3))
O=frozenset(F(i*i) for i in range(1,5))
BISECTORS={F(a+b,2) for a,b in combinations(A,2)}


def known_pins(palette):
    """All positive-height locations, ignoring sign, using a fixed rational palette."""
    pins=set()
    for u,v in product(palette,repeat=2):
        x=F(u-v,8)
        h=F(u+v,2)-4-x*x
        if h>0 and all((x-j)**2+h in palette for j in (-1,0,1)):
            pins.add((x,h))
    return pins


def four_new_palettes():
    """Affine polynomials are stored as (constant, slope)."""
    constants=tuple((a,F(0)) for a in sorted(O))
    families=set()
    for start,old in product(A,O):
        vals=tuple((old+j*j-start*start, F(2*(start-j))) for j in A if j!=start)
        families.add(tuple(sorted(constants+vals)))
    for x in BISECTORS:
        vals={(F(j*j)-2*j*x,F(1)) for j in A}
        if len(vals)==4:
            families.add(tuple(sorted(constants+tuple(vals))))
    palettes=set();generic_max=0;special_count=0
    for template in sorted(families):
        assert len(template)==len(set(template))==8
        generic=0;exceptional=set()
        for u,v in product(template,repeat=2):
            # h(t)=(u+v)/2-4-((u-v)/8)^2 is identically zero only if
            # u-v is constant, u+v is constant, and the constant height vanishes.
            if u[1]==v[1]==0 and F(u[0]+v[0],2)-4==F(u[0]-v[0],8)**2:
                continue
            params=None
            for j in (-1,0,1):
                f=tuple(F((2-j)*u[i]+(2+j)*v[i],4)+(j*j-4 if i==0 else 0) for i in (0,1))
                if f in template:continue
                roots={F(g[0]-f[0],f[1]-g[1]) for g in template if f[1]!=g[1]}
                params=roots if params is None else params & roots
                if not params:break
            if params is None:generic+=1
            else:exceptional.update(params)
        generic_max=max(generic_max,2*generic)
        assert 2*generic<12
        special_count+=len(exceptional)
        for t in exceptional:
            vals=frozenset(a+b*t for a,b in template)
            if len(vals)==8 and min(vals)>0:
                palettes.add(vals)
    return palettes, (len(families),generic_max,special_count)


def core_extra(x,h):
    return frozenset((x-a)**2+h for a in A)-O


def small_seeds():
    pts=set()
    for a,b in combinations(A,2):
        for u,v in product(O,repeat=2):
            x=F(u-v+b*b-a*a,2*(b-a))
            h=u-(x-a)**2
            if h>0:pts.add((x,h))
    for x,a,u in product(BISECTORS,A,O):
        h=u-(x-a)**2
        if h>0:pts.add((x,h))
    seeds={p:core_extra(*p) for p in pts if len(core_extra(*p))<=3}
    assert len(seeds)==103 and min(map(len,seeds.values()))==2
    return seeds


def at_most_three_palettes():
    seeds=small_seeds();sets={};
    for e in set(seeds.values()):
        pins=seeds.copy()
        for x,oldval,j in product((F(-1,2),F(0),F(1,2)),O|e,A):
            h=oldval-(x-j)**2
            if h>0:
                ex=core_extra(x,h)
                if len(ex)<=3 and len(ex|e)<=4:pins[x,h]=ex
        unions={e}
        for ex in set(pins.values()):
            unions|={s|ex for s in unions if len(s|ex)<=4}
        for s in unions:
            pts={p for p,ex in pins.items() if ex<=s}
            sets.setdefault(s,set()).update(pts)
    return sets


def quadratic_value(x,h,z,k,sign):
    a=(x-z)**2+h+k
    sq=h*k
    numerator=isqrt(sq.numerator);denominator=isqrt(sq.denominator)
    if numerator**2==sq.numerator and denominator**2==sq.denominator:
        return a-2*sign*F(numerator,denominator)
    return None


def all_values(p,q):
    x,h,s=p;z,k,t=q
    val=quadratic_value(x,h,z,k,s*t)
    if val is not None:return val
    rad=h*k
    base=rad.numerator*rad.denominator;factor=1
    for d in range(2,isqrt(base)+1):
        while base%(d*d)==0:
            factor*=d;base//=d*d
    return ((x-z)**2+h+k,F(-2*s*t*factor,rad.denominator),base)


def unfinished_palette(palette,pins):
    signed=sorted((x,h,s) for x,h in pins for s in (-1,1))
    edge={(p,q):all_values(p,q) for p,q in combinations(signed,2)}
    answer=set()
    for subset in combinations(signed,12):
        new={edge[p,q] for p,q in combinations(subset,2)} - palette
        if len(palette)+len(new)<=8:
            answer.add(frozenset(palette|new))
    return answer


def all_cliques_of_size(adj, size):
    """Generate every specified-size clique, in increasing vertex order."""
    def search(vertices,need,chosen):
        if need==0:
            yield tuple(chosen)
            return
        while vertices.bit_count()>=need:
            bit=vertices & -vertices
            vertices-=bit
            i=bit.bit_length()-1
            yield from search(vertices & adj[i],need-1,chosen+[i])
    yield from search((1<<len(adj))-1,size,[])


def completions(palette, pins):
    signed=sorted((x,h,s) for x,h in pins for s in (-1,1))
    adj=[0 for _ in signed];labels={}
    for i,j in combinations(range(len(signed)),2):
        x,h,s=signed[i];z,k,t=signed[j]
        d=quadratic_value(x,h,z,k,s*t)
        if d in palette:
            adj[i]|=1<<j;adj[j]|=1<<i;labels[i,j]=d
    results=Counter()
    for number in range(12,len(signed)+1):
        count=0
        for block in all_cliques_of_size(adj,number):
            count+=1
            hist=Counter((b-a)**2 for a,b in combinations(A,2))
            for i in block:
                x,h,_=signed[i]
                hist.update((x-a)**2+h for a in A)
            hist.update(labels[i,j] for i,j in combinations(block,2))
            n=5+number
            assert sum(hist.values())==n*(n-1)//2
            rare=tuple(sorted(d for d,m in hist.items() if m<=n))
            results[n,rare]+=1
        if not count:break
    return results


if __name__=='__main__':
    full,template_stats=four_new_palettes()
    low=at_most_three_palettes()
    print('Four-new templates, max generic signed pins, sum of exceptional parameters:',template_stats)
    print('Four-new distinct positive palettes:',len(full))
    short=[(len(v),s) for s,v in low.items() if len(s)<4]
    print('Lower-union palette count and maximum signed pins:',len(short),2*max(n for n,s in short))
    rescued=set()
    for n,e in short:
        if 2*n>=12:
            assert len(e)==3
            rescued.update(unfinished_palette(O|e,low[e]))
    print('Completions of partial palettes:',rescued)
    assert all(len(s)==8 and all(isinstance(d,F) for d in s) for s in rescued)
    full.update(rescued)
    full.update(O|s for s,pins in low.items() if len(s)==4 and 2*len(pins)>=12)
    results=Counter();large=0;wins=0
    for palette in sorted(full,key=lambda s:tuple(sorted(s))):
        pins=known_pins(palette)
        if len(pins)<6:continue
        large+=1
        out=completions(palette,pins)
        if out:
            wins+=1;print('Winning fixed palette:',sorted(palette),len(pins),sorted(out.items()))
        results.update(out)
    print('Tested full palettes, palettes with >=12 candidate signed pins, winning palettes:',len(full),large,wins)
    print('All fixed-AP results:',sorted(results.items()))
