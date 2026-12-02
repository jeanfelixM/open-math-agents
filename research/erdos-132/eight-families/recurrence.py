"""Exact real-parameter obstruction for off-circle pins on progression cores."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import prod
from sys import argv

from sympy import QQ
from sympy.polys.rings import ring


R,s = ring("s",QQ)


@cache
def cosine(k):
    if k==0: return R(2)
    if k==1: return s
    return s*cosine(k-1)-cosine(k-2)


def patterns(k):
    if k==9:
        yield (1,8),False,[j-2 for j in (0,2,3,4,5,6,7,9)],()
        return
    if k==8:
        # Delete h from 0..8, up to reversing the progression (h=1..4).
        for h in range(1,5):
            anchor=[j-5 for j in range(9) if j!=h]
            yield (h,),False,anchor,()
        return
    for count in (1,2):
        for E in combinations(range(8),count):
            if E>tuple(sorted(7-i for i in E)): continue
            good=[j for j in range(8) if j not in E]
            start=next((j for j in range(6) if {j,j+1,j+2}<=set(good)),None)
            special=start is None
            if special:
                assert E==(2,5)
                start=0
            yield E,special,[j-start for j in good],tuple(j-start for j in E)


def conditioned(f,q):
    if not q: return f
    if f is None: return q.sqf_part()
    return f.gcd(q)


def run(k):
    # The full set of formal chord labels can be used whenever v has order
    # greater than 16 or infinite. All lower orders are independently finite.
    spacing=(1,2,3,4,5,6,7,9) if k==9 else tuple(range(1,k+1))
    old=[2-cosine(j) for j in spacing]
    types=list(patterns(k))
    result=Counter()
    survivors=[]
    remaining=set()
    generic=[]
    torsion=prod((cosine(j)-2).sqf_part() for j in range(1,17)).sqf_part()
    for special in {t[1] for t in types}:
        D=1+s if special else R.one
        L=D*(2-s)
        scaled=[D*a for a in old]
        for labels in product(range(len(old)),repeat=3):
            y0,y1,y2=[scaled[a] for a in labels]
            if special:
                y2=y1+(old[labels[2]]-old[labels[0]])
            Y={0:y0,1:y1,2:y2}
            for j in range(3,9):
                Y[j]=Y[j-3]+(1+s)*(Y[j-1]-Y[j-2])
            for j in range(-1,-9,-1):
                Y[j]=Y[j+3]-(1+s)*(Y[j+2]-Y[j+1])
            N=y2-s*y1+y0
            if N==L or N==2*L: continue
            x=N-(2-s)*y0
            y=2*(N-(2-s)*y1)-s*x
            F=(4-s*s)*x*x+y*y-4*(4-s*s)*(N-L)*L
            forbidden=(N-L)*(N-2*L)*L
            f=F.sqf_part() if F else None
            if f is not None:
                f=f.exquo(f.gcd(torsion))
                f=f.exquo(f.gcd(forbidden))
                if f.degree()<1: continue
            def meet_old(cur,j):
                if Y[j] in scaled: return cur
                factors=[Y[j]-d for d in scaled]
                if cur is None: return prod(factors).sqf_part()
                # The support of cur is squarefree; only a modular product is needed.
                rem=R.one
                for term in factors:
                    rem=(rem*(term%cur))%cur
                    if not rem: break
                return cur.gcd(rem)
            for key,sp,good,miss in types:
                if sp!=special: continue
                cur=f
                if len(miss)==2: cur=conditioned(cur,Y[miss[0]]-Y[miss[1]])
                for j in sorted(good,key=lambda j: min(abs(j),abs(j-2))):
                    if cur is not None and cur.degree()<1: break
                    cur=meet_old(cur,j)
                if cur is None:
                    generic.append((key,labels))
                    continue
                if not F and cur.degree()>0:
                    cur=cur.exquo(cur.gcd(torsion))
                    cur=cur.exquo(cur.gcd(forbidden))
                if cur.degree()>0:
                    result[key]+=1
                    remaining.update(p for p,m in cur.factor_list()[1])
                    survivors.append((key,tuple(spacing[a] for a in labels),str(cur)))
    print("spacings",k,"generic",generic,"residual seeds",dict(result),
          "irreducible factors",sorted(map(str,remaining)),flush=True)
    print("individual exceptions",survivors,flush=True)
    if k in (8,9):
        assert not generic and not remaining
    else:
        assert not generic and remaining=={s**3-3*s-1} and sum(result.values())==1
    return generic,remaining


def order_eighteen():
    K=QQ.cyclotomic_field(18)
    v=K.unit
    phase=[v**j for j in range(18)]
    pin=phase[3]+phase[4]
    pin_bar=phase[-3]+phase[-4]
    chords=[2-phase[j]-phase[-j] for j in range(10)]
    beta=5-(v+phase[-1])**2
    old=set(chords[1:8])
    assert len(old)==7 and beta not in old
    distances=[(pin-phase[j])*(pin_bar-phase[-j]) for j in range(8)]
    assert distances==[chords[7],chords[5],beta,chords[3],chords[3],beta,chords[5],chords[7]]
    palette=old|{beta}
    assert pin*pin_bar==chords[8] and not palette.intersection(chords[8:10])
    for j in range(8,18):
        labels={(phase[j]-phase[i])*(phase[-j]-phase[-i]) for i in range(8)}
        assert not labels<=palette
    def canonical(h):
        return min(tuple(sorted((s*j*h+b)%18 for j in range(8)))
                   for s in (1,-1) for b in range(18))
    classes={canonical(h) for h in (1,5,7)}
    assert len(classes)==3
    print("order 18: one noncentral pin, no additional sites, three similarity classes",flush=True)


if __name__=="__main__":
    for k in (map(int,argv[1:]) if len(argv)>1 else (8,7,9)):
        run(k)
    order_eighteen()
