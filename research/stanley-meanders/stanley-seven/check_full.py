"""Direct order-seven 429-by-429 determinant versus the product of the six blocks."""
from itertools import permutations
import json
from math import prod
from pathlib import Path
import numpy as np
import sympy as sp

from certify_seven import action, PVALS
from certify_cyclotomic import orbit_lists, template, coefficients

def permutations_for_matchings(n):
    for pi in permutations(range(n)):
        chords=[sorted((2*i,2*pi[i]+1)) for i in range(n)]
        if any(a<c<b<d or c<a<d<b for i,(a,b) in enumerate(chords) for c,d in chords[i+1:]):
            continue
        yield pi

def value(pi,inv,t,p):
    perm=[inv[k] for k in pi]
    seen=set()
    result=1
    for i in range(7):
        if i in seen:continue
        j=i
        length=0
        while j not in seen:
            seen.add(j)
            length+=1
            j=perm[j]
        result=result*(t if length==1 else PVALS[length-2])%p
    return result

def determinant(m,p):
    a=np.array(m,dtype=np.int64)%p
    result=1
    for i in range(len(m)):
        nonzero=np.flatnonzero(a[i:,i])
        if not len(nonzero):return 0
        pivot=i+int(nonzero[0])
        if i!=pivot:
            a[[i,pivot]]=a[[pivot,i]]
            result=-result
        h=int(a[i,i])
        result=result*h%p
        multipliers=a[i+1:,i]*pow(h,-1,p)%p
        a[i+1:,i+1:]=(a[i+1:,i+1:]-multipliers[:,None]*a[i,i+1:])%p
    return result

def evaluate(poly,t,p):
    return sum(c*pow(t,k,p) for k,c in enumerate(poly))%p

def main():
    directory=Path(__file__).parent
    signed=json.loads((directory/'seven-certificates.json').read_text())['blocks']
    perms=list(permutations_for_matchings(7))
    assert len(perms)==429
    inverses=[tuple(pi.index(j) for j in range(7)) for pi in perms]
    words,r,_=action()
    cycles=orbit_lists(r)
    for p,t in [(281,17),(337,31),(379,51)]:
        raw=[[value(u,v,t,p) for v in inverses] for u in perms]
        actual=determinant(raw,p)
        expected=prod(evaluate(v['specialized_low_first'],t,p) for v in signed.values())%p
        for d in (7,14):
            m=template(words,cycles,d)
            root=pow(int(sp.primitive_root(p)),(p-1)//d,p)
            for k in range(1,d//2+1):
                if sp.gcd(k,d)!=1:continue
                f=coefficients(m,d,p,pow(root,k,p))
                expected=expected*evaluate(f,t,p)**2%p
        assert expected==actual and actual!=0,(p,t,actual,expected)
        print(f'p={p}, t={t}: full determinant and factor product = {actual}',flush=True)

if __name__=='__main__':main()
