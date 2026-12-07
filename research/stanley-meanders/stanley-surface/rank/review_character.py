"""Exhaustive exact checks of both signed reflection classes and all rotations."""
from math import comb, gcd
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'stanley-six'))
from build_blocks import matchings, image


def check(n):
    m=(n-1)//2; catalan=comb(2*m,m)//(m+1); words=matchings(n)
    ind={u:i for i,u in enumerate(words)}
    R=np.array([ind[image(u,1,1)] for u in words]);J=np.array([ind[image(u,0,-1)] for u in words])
    perm=np.asarray(words)[:,::2]//2;S=np.ones(len(words),dtype=np.int8)
    for i in range(n):
        for k in range(i):S[perm[:,i]<perm[:,k]]*=-1
    base=np.arange(len(words)); power=base.copy()
    assert np.array_equal(S,S[R]) and np.array_equal(S,S[J])
    for j in range(2*n):
        d=2*n//gcd(j,2*n)
        if d==1:pred=(-1)**m*catalan
        elif d==2:pred=(-1)**m*n*catalan
        elif n%d:pred=0
        else:
            h=n//d;t=(h-1)//2;pred=2*(-1)**t*comb(h-1,t)
        assert S[power==base].sum()==pred
        assert S[power[J]==base].sum()==(1 if j%2 else (-1)**m)*catalan
        power=R[power]
    print('order',n,'all',4*n,'signed character values agree on',len(words),'matchings')


if __name__=='__main__':
    for n in (3,5,7,9,11):check(n)
