import numpy as np
from functools import lru_cache
import sys
from math import comb
@lru_cache(None)
def m(n):
 if n==0: return ((),)
 return tuple((2*j+1,)+tuple(x+1 for x in l)+(0,)+tuple(x+2*j+2 for x in r) for j in range(n) for l in m(j) for r in m(n-j-1))
def rank(A,p=65521):
 A=A.copy().astype(np.int64)
 i=0
 for j in range(A.shape[1]):
  a=np.flatnonzero(A[i:,j])
  if len(a)==0: continue
  A[[i,i+a[0]]]=A[[i+a[0],i]]
  if i+1<len(A):
   A[i+1:,j:] -= ((A[i+1:,j:j+1]*pow(int(A[i,j]),-1,p))%p)*A[i,j:]
   A[i+1:,j:] %=p
  i+=1
  if i==len(A): break
 return i
def gettop(n):
 f=np.asarray(m(n))[:,::2]//2
 tmp=np.argsort(f,axis=1)[:,None,:]
 rel=np.take_along_axis(np.broadcast_to(tmp, (len(f),len(f),n)),np.broadcast_to(f[None,:,:],(len(f),len(f),n)),axis=-1)
 power=rel.copy()
 idx=np.arange(n)
 c=[np.ones(rel.shape[:2],dtype=int)]
 x=power==idx
 for r in range(1,n//2+1):
  y=(power==idx)&x if r==1 else (power==idx)
  if r!=1: y = y & ~x
  x=x|y
  c.append(y.sum(axis=-1)//r)
  power=np.take_along_axis(power,rel,axis=-1)
 return c
def main(n):
 c=gettop(n)
 print(n,len(c[0]),flush=True)
 g=[np.array([comb(i,r) for i in range(n+1)],dtype=int)[c[1]] for r in range(1,n//2+1)]
 for r,G in enumerate(g,1):
  cnt=sum((comb(n,j)- (comb(n,j-1) if j>=1 else 0))**2 for j in range(r+1))
  R=rank(G)
  z=sum((comb(n-1,j))**2 for j in range(r+1))
  print('r=',r,'two-row',cnt,'full',R,'hook upper',z,'diff',R-cnt,flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]): main(n)
