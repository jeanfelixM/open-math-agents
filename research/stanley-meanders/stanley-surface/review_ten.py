"""Independent order-ten signed-sector fiber certificate and whole-file subset-sum audit.
Enumerate balanced words directly, form the diagonal dihedral orbit sets, and trace
cycles of the overlaid arches to construct the three signed integer matrices.
Uses NumPy and python-flint. Run with assertions enabled.
"""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from flint import nmod_mat


def enumerate_dyck():
    n=10; N=2*n; out=set()
    for opens in combinations(range(N),n):
        stack=[]; m=[-1]*N; it=iter(opens); opening=next(it,-1)
        for i in range(N):
            if i==opening:
                stack.append(i); opening=next(it,-1)
            elif stack:
                j=stack.pop();m[i]=j;m[j]=i
            else:
                break
        else:
            assert not stack;out.add(tuple(m))
    assert len(out)==16796;return out


def move(u,i,sign):
    g=[-1]*20
    for a,b in enumerate(u):g[(i+a*sign)%20]=(i+b*sign)%20
    return tuple(g)


def blocks(reflection_sign=-1):
    assert reflection_sign in (-1,1)
    rem=enumerate_dyck();basis=[]
    while rem:
        u=min(rem);pos={move(u,j,1) for j in range(20)};neg={move(u,j,-1) for j in range(20)};rem-=pos|neg
        if reflection_sign==1:
            basis.append((u,pos|neg,set()))
        elif not (pos&neg):
            basis.append((u,pos,neg))
    d=len(basis);assert d=={-1:364,1:490}[reflection_sign]
    allwords=[]; cols=[];signs=[]
    for j,(u,pos,neg) in enumerate(basis):
        for group,sgn in ((pos,1),(neg,-1)):
            for v in group:allwords.append(v);cols.append(j);signs.append(sgn)
    m=np.asarray(allwords,dtype=np.int16);cols=np.asarray(cols);signs=np.asarray(signs);out=np.zeros((3,d,d),dtype=np.int64)
    # The permutation pi of even vertices makes one rotation around each overlay
    # component via two edges. Compute every even-vertex orbit length by powers.
    # A unique orbit of length 10-j and exactly j doubled edges identify type j.
    ev=np.arange(0,20,2,dtype=np.int16); rows=np.arange(len(m))[:,None]
    for i,(u,_,_) in enumerate(basis):
        pi=np.asarray(u,dtype=np.int16)[m[:,ev]]//2;fixed=(pi==ev//2).sum(axis=1); cur=pi
        first=np.ones_like(pi,dtype=np.int8); running=(cur!=ev//2)
        for j in range(2,11):
            cur=pi[rows,cur]; first+=running; running&=(cur!=ev//2)
        assert not running.any()
        for label in range(3):
            mask=(fixed==label)&((first==10-label).sum(axis=1)==10-label)
            np.add.at(out[label,i,:],cols[mask],signs[mask])
    return out


def main():
    cert=json.loads(Path(__file__).with_name('fibers-ten.json').read_text()); p=cert['prime'];assert p==4001
    fingerprints=set()
    for sec in cert['sectors']:
        fp=tuple(sec['fingerprint']);assert fp not in fingerprints;fingerprints.add(fp)
        if 'witnesses' not in sec:continue
        d=sec['dimension'];possible=set(range(d+1))
        for t,ds in sec['witnesses']:
            assert all(a>0 for a in ds) and sum(ds)==d
            allowed={0}
            for a in ds:allowed.update([x+a for x in allowed])
            possible.intersection_update(allowed)
        assert possible=={0,d} and any(t==sec['smooth'][0] and 1 in ds for t,ds in sec['witnesses'])
    sec=next(s for s in cert['sectors'] if (s['k'],s['reflection'])==(0,-1));a,b,c=blocks()
    def poly(t):return nmod_mat(((t*(a+2*c)+b+3*c)%p).tolist(),p).charpoly()
    h=poly(7);assert [h.degree(),int(h[0]),int(h[h.degree()-1])]==sec['fingerprint']
    for t,ds in sec['witnesses']:
        h=poly(t);assert h.gcd(h.derivative()).degree()==0
        assert sorted(f.degree() for f,e in h.factor()[1] for _ in range(e))==ds
    t,x=sec['smooth'];h=poly(t);assert h(x)==0 and h.derivative()(x)!=0
    print('All degree-obstruction sets and distinct fingerprints passed. Direct reconstruction of all',len(sec['witnesses']),'witness fibers, smooth point',sec['smooth'],'and t=7 fingerprint',sec['fingerprint'],'passed in sector k=0, J=-1.')

if __name__=='__main__':main()
