"""Combine the real shape and cubic certificates with exact rational special cases."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd,lcm
from collections import Counter

from core_spaces import generate,points
from line_cores import matching_pins
from parametric_pins import family_report,literal_family,saturation_count


def normalize(xs):
    if any(b<=a for a,b in zip(xs,xs[1:])):
        return None
    k = lcm(*(x.denominator for x in xs))
    sites = tuple(int(k*(x-xs[0])) for x in xs)
    g = gcd(*sites)
    sites = tuple(x//g for x in sites)
    return min(sites,tuple(sites[-1]-x for x in reversed(sites)))


def extra_palettes(pins,capacity,initial=frozenset()):
    palettes = {initial}
    for extra in set(pins.values()):
        palettes |= {s|extra for s in palettes if len(s|extra)<=capacity}
    return palettes


def compatible_size(pins,cap):
    return 2*max((sum(e<=s for e in pins.values()) for s in extra_palettes(pins,cap)),default=0)


def arithmetic_progression():
    core = tuple(range(6))
    old, candidates = matching_pins(core)
    # A noncentral pin with <2 old hits needs an equidistant pair, so x is
    # a bisector; it also needs >=1 old hit, since only x=5/2 gives <=3 pins' lengths.
    for a,b in combinations(core,2):
        x=F(a+b,2)
        for i,d in product(core,old):
            y2=d-(x-i)**2
            extra=frozenset((x-c)**2+y2 for c in core)-old
            if y2>0 and len(extra)<=3:
                candidates[x,y2]=extra
    offmid={z:e for z,e in candidates.items() if z[0]!=F(5,2)}
    assert len(offmid)==58
    assert min(map(len,offmid.values()))==2
    demanding=[]
    for s in extra_palettes(offmid,3):
        count=2*sum(e<=s for e in offmid.values())
        if count<=4:
            continue
        assert len(s)==3
        known=old|s
        central=2*sum(w>F(1,4) and w+2 in known and w+6 in known for w in known)
        demanding.append((tuple(sorted(s)),count,central))
        assert count+central<=10
    return sorted(demanding)


if __name__ == '__main__':
    fam,visited=generate(6,8)
    rational=set();summary=Counter(); maxima={};saturated=[]
    for b in sorted(fam):
        shape=points(b,6)
        dimension=len(shape[0]);summary[dimension]+=1
        if dimension==1:
            rational.add(normalize(tuple(p[0] for p in shape)))
            continue
        assert dimension==2
        linear=literal_family(shape)
        old,weight,base,counts,collisions=family_report(linear)
        upper=max([base]+[base+n for p,n in counts.items() if min(p)<0<max(p)])
        assert base==0 and upper<6*weight
        maxima[old]=max(maxima.get(old,0),upper)
        if old==7:
            for f,m in counts.items():
                if m>=18 and min(f)<0<max(f):
                    assert m==18
                    number=saturation_count(linear,f)
                    assert number<3
                    saturated.append(number)
        for p in collisions:
            assert len(p)==2
            t=F(-p[0],p[1])
            if t>0:
                rational.add(normalize(tuple(x+y*t for x,y in shape)))
    rational.discard(None)
    print('Visited subspaces, terminal dimensions:',visited,sorted(summary.items()))
    print('Positive-parameter maximum counts of anchor-pair witnesses:',sorted(maxima.items()))
    print('Parameter factors reaching 18 witnesses and largest midpoint count:',len(saturated),max(saturated))
    print('Normalized rational specializations:',len(rational))
    print('Six-term arithmetic progression, exceptional palettes:',arithmetic_progression())
    cap=0
    for p in sorted(rational):
        old,pins=matching_pins(p)
        if len(old)==5:
            assert p==tuple(range(6))
            continue
        assert 6<=len(old)<=8
        number=compatible_size(pins,8-len(old))
        cap=max(cap,number)
        assert number<=10,(p,number)
    print('Non-AP rational cores, maximum compatible pin count:',cap)
