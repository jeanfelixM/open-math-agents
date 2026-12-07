"""Independent order-nine check at p=65537, rotation +1 and reflection -1.
Generate balanced words, explicitly compose the two matchings and directly
compute 16,384 matrix characteristic polynomials. No Fourier upsampling.
"""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from flint import nmod_mat, nmod_poly

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'stanley-eight'))
from sparse_pencil import inverse_transform

def all_words():
    out=set()
    for opens in combinations(range(18),9):
        matches=[0]*18; stack=[]
        for i in range(18):
            if i in opens:
                stack.append(i)
            elif stack:
                j=stack.pop(); matches[i]=j; matches[j]=i
            else:
                break
        else:
            out.add(tuple(matches))
    assert len(out)==4862
    return out

def move(w,r,s):
    m=[0]*18
    for i,j in enumerate(w):m[(r+s*i)%18]=(r+s*j)%18
    return tuple(m)

def typed(u,v):
    todo=set(range(0,18,2)); sizes=[]
    while todo:
        i=next(iter(todo)); size=0
        while i in todo:
            todo.remove(i); i=v[u[i]]; size+=1
        sizes.append(size)
    return tuple(sorted(sizes))

def check():
    todo=all_words(); cols=[]
    while todo:
        w=min(todo); plus={move(w,r,1) for r in range(18)}; minus={move(w,r,-1) for r in range(18)}
        todo-=plus|minus
        if plus.isdisjoint(minus):cols.append((w,plus,minus))
    d=len(cols); assert d==105
    a=np.zeros((d,d),dtype=np.int64); b=np.zeros_like(a)
    for j,(_,plus,minus) in enumerate(cols):
        for i,(w,_,_) in enumerate(cols):
            for opposite,sign in ((plus,1),(minus,-1)):
                for v in opposite:
                    typ=typed(w,v)
                    if typ==(9,):a[i,j]+=sign
                    if typ==(1,8):b[i,j]+=sign
                    if typ==(1,1,7):a[i,j]+=2*sign;b[i,j]+=3*sign
    p=65537; count=16384; root=pow(3,4,p); vals=[];t=1
    for j in range(count):
        h=nmod_mat(((t*a+b)%p).tolist(),p).charpoly()
        vals.append(int(h.resultant(h.derivative())));t=t*root%p
    disc=nmod_poly(inverse_transform(vals,root,p).tolist(),p)
    print('direct check p',p,'degree',disc.degree(),'gcd',disc.gcd(disc.derivative()).degree(),
          'leading',int(disc.leading_coefficient()),'constant',int(disc(0)),flush=True)
    assert disc.degree()==10920 and disc.gcd(disc.derivative()).degree()==0

if __name__=='__main__':check()
