"""Count sign imbalances in signed dihedral sectors in odd orders."""
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1] / 'stanley-six'))
from build_blocks import matchings, image


def check(n):
    assert n%2==1
    words=matchings(n)
    index={w:i for i,w in enumerate(words)}
    rot=[index[image(w,1,1)] for w in words]
    refl=[index[image(w,0,-1)] for w in words]
    sign=[]
    for w in words:
        perm=[w[2*i]//2 for i in range(n)]
        sign.append((-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:]))
    assert all(sign[i]==sign[rot[i]]==sign[refl[i]] for i in range(len(words)))
    m=(n-1)//2
    assert sum(sign)==(-1)**m*comb(2*m,m)//(m+1)
    traces={}
    for rv,jv in ((1,1),(1,-1),(-1,1),(-1,-1)):
        used=set()
        positive=negative=0
        for first in range(len(words)):
            if first in used:continue
            coefs={}
            u=first
            good=True
            for k in range(2*n):
                for v,c in ((u,rv**k),(refl[u],jv*rv**k)):
                    if v in coefs and coefs[v]!=c:good=False
                    coefs[v]=c
                u=rot[u]
            assert u==first and not used.intersection(coefs)
            used.update(coefs)
            if good:
                positive+=sign[first]>0
                negative+=sign[first]<0
        traces[(rv,jv)]=(positive,negative)
    print(n,traces,flush=True)
    return traces


if __name__=='__main__':
    for n in (3,5,7,9):check(n)
