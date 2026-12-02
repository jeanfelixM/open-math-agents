"""Independent integer-coordinate test at one two-square parameter."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,product


def squared(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2


def main():
    full={(x*a,y*b) for x,y in product((-1,1),repeat=2) for a,b in ((1,2),(2,1))}
    core=sorted(full-{(2,1)})
    old={squared(a,b) for a,b in combinations(core,2)}
    assert len(old)==6
    pool={(0,0)}
    for i,j,h in combinations(core,3):
        a,b=2*(j[0]-i[0]),2*(j[1]-i[1])
        c,e=2*(h[0]-i[0]),2*(h[1]-i[1])
        det=a*e-b*c
        assert det
        for l,m,n in product(old,repeat=3):
            # All three anchors have the same squared norm.
            u,v=l-m,l-n
            point=Fraction(u*e-v*b,det),Fraction(a*v-c*u,det)
            if squared(point,(0,0))==5 or squared(point,i)!=l: continue
            if len(old|{squared(point,p) for p in core})<=8: pool.add(point)
    options=[]
    for p in pool:
        labels={squared(p,c) for c in core}-old
        if len(labels)<=2: options.append((p,labels))
    best=[]
    def search(group,choices,palette):
        nonlocal best
        if not best or len(group)>len(best[0]): best=[group]
        elif len(group)==len(best[0]): best.append(group)
        for j,(p,labels) in enumerate(choices):
            if len(group)+len(choices)-j<len(best[0]): break
            add=(palette|labels|{squared(p,q) for q in group})-old
            if len(add)>2: continue
            future=[(q,B) for q,B in choices[j+1:] if len((add|B|{squared(p,q)})-old)<=2]
            search(group+[p],future,add)
    search([],options,set())
    def canonical(pts):
        ans=None
        for a,b in combinations(pts,2):
            dx,dy=b[0]-a[0],b[1]-a[1]
            den=squared(a,b)
            norm=[(Fraction((p[0]-a[0])*dx+(p[1]-a[1])*dy,den),
                   Fraction((p[1]-a[1])*dx-(p[0]-a[0])*dy,den)) for p in pts]
            for conj in (-1,1):
                shape=tuple(sorted((x,conj*y) for x,y in norm))
                rev=tuple(sorted((1-x,-y) for x,y in shape))
                ans=min(shape,rev) if ans is None else min(ans,shape,rev)
        return ans
    classes={canonical(core+g) for g in best}
    inner={(-1,0),(1,0),(0,-1),(0,1)}
    assert {frozenset(g) for g in best}=={
        frozenset(inner|{(3*a,0),(0,3*b)}) for a,b in product((-1,1),repeat=2)}
    assert len(classes)==4
    for group in best:
        counts=Counter(squared(p,q) for p,q in combinations(core+group,2))
        assert set(counts)=={2,4,8,10,16,18,20,26}
        assert {k for k,v in counts.items() if v<=13}=={8,16,18,20,26}
    print("old labels",sorted(old),"candidate off-circle sites",len(options),
          "maximum off-circle",len(best[0]),"labeled winners",len(best),"similarity classes",len(classes),
          "witness",sorted(best[0]),flush=True)
    assert len(best[0])==6


if __name__=="__main__": main()
