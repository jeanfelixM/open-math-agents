"""Independent order-eleven reconstruction on the signed (R,J)=(-1,+1) sector."""
from itertools import combinations
from math import comb
from pathlib import Path
import json
import numpy as np
from flint import nmod_mat
from sympy import nextprime


def matching_words():
    n=11
    for opens in combinations(range(2*n),n):
        it=iter(opens); opening=next(it,-1); m=[-1]*(2*n); stack=[]
        for j in range(2*n):
            if j==opening:
                stack.append(j); opening=next(it,-1)
            elif stack:
                k=stack.pop(); m[j]=k; m[k]=j
            else:
                break
        else:
            assert not stack
            yield tuple(m)


def orbit(u):
    result={}
    for j in range(22):
        for reflection in (-1,1):
            v=[-1]*22
            for i,partner in enumerate(u):
                v[(j+reflection*i)%22]=(j+reflection*partner)%22
            result.setdefault(tuple(v),set()).add((-1)**j)
    return result


def signed_blocks():
    words=sorted(matching_words()); assert len(words)==58786
    seen=set();reps=[];selected=[];columns=[];weights=[]
    for u in words:
        if u in seen:continue
        members=orbit(u)
        seen.update(members)
        if any(len(s)>1 for s in members.values()):continue
        col=len(reps);reps.append(u)
        for v,s in members.items():
            selected.append(v);columns.append(col);weights.append(next(iter(s)))
    assert len(seen)==len(words) and len(reps)==1221
    selected=np.asarray(selected,dtype=np.int16);columns=np.asarray(columns);weights=np.asarray(weights)
    d=len(reps);mat=np.zeros((3,d,d),dtype=np.int16)
    rows=np.arange(len(selected));ev=np.arange(0,22,2)
    for i,u in enumerate(reps):
        u=np.asarray(u,dtype=np.int16);evenperm=u[selected[:,::2]]//2
        same=selected[:,::2]==u[::2]; common=same.sum(axis=1)
        start=(~same).argmax(axis=1); cur=start.copy(); active=common<11
        for k in range(1,12):
            cur=evenperm[rows,cur]; hit=active & (cur==start)
            if k>=9:
                mask=hit & (k+common==11)
                np.add.at(mat[11-k,i],columns[mask],weights[mask])
            active &= ~hit
        assert not active.any()
    return mat.astype(np.int64)


def check():
    p=nextprime(4000)
    while (p-1)%22:p=nextprime(p)
    p=int(p); a,b,c=signed_blocks();n=11;d=len(a)
    def poly(t):return nmod_mat(((t*a+b+(2*t+3)*c)%p).tolist(),p).charpoly()
    f=poly(7);fp=[d,int(f[0]),int(f[d-1])];assert fp==[1221,3388,79]
    path=Path(__file__).resolve().parents[1]/'fibers-eleven.json'
    if path.exists():
        cert=json.loads(path.read_text());sec=next(s for s in cert['sectors'] if (s['k'],s['reflection'])==(11,1))
        assert cert['prime']==p and sec['fingerprint']==fp
        for t,ds in sec['witnesses']:
            f=poly(t);assert f.gcd(f.derivative()).degree()==0
            assert sorted(g.degree() for g,e in f.factor()[1] for _ in range(e))==ds
        t,x=sec['smooth'];f=poly(t);assert f(x)==0 and f.derivative()(x)!=0
        unique=set();total=0
        for s in cert['sectors']:
            z=tuple(s['fingerprint']);assert z not in unique;unique.add(z)
            d=s['dimension'];total+=d*(2 if s['reflection'] is None else 1)
            if 'witnesses' not in s:continue
            possible=set(range(d+1))
            for t,ds in s['witnesses']:
                allowed={0}
                for degree in ds:allowed.update([x+degree for x in allowed])
                assert sum(ds)==d;possible&=allowed
            assert possible=={0,d} and any(t==s['smooth'][0] and 1 in ds for t,ds in s['witnesses'])
        assert total==comb(22,11)//12
        print('All sector arithmetic tallies checked; five signed witness polynomials and the rational smooth point rederived:',sec['smooth'])
    else:
        for t in range(1,9):
            f=poly(t);print('t',t,'degrees',sorted(g.degree() for g,e in f.factor()[1] for _ in range(e)),flush=True)
    print('Independent n=11 signed block d=1221, k=11 J=+1, prime',p,'fingerprint',fp,flush=True)


if __name__=='__main__':check()
