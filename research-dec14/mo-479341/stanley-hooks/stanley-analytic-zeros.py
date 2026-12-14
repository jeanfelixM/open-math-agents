import numpy as np
from itertools import combinations
from functools import lru_cache
import sys
import scipy.optimize as opt
@lru_cache(None)
def links(n):
 if n==0: return ((),)
 return tuple(((0,2*j+1),)+tuple((a+1,b+1) for a,b in l)+tuple((a+2*j+2,b+2*j+2) for a,b in r) for j in range(n) for l in links(j) for r in links(n-j-1))
@lru_cache(None)
def transform(m):
 S=np.asarray(list(combinations(range(2*m),m)))
 T=np.eye(2*m,dtype='int')[S].sum(axis=1)
 U=np.asarray([np.prod(T[:,[a for a,b in L]]-T[:,[b for a,b in L]],axis=1) for L in links(m)]).T
 return (T*2.-1),np.linalg.qr(U)[0]
def sigs(A,Z):
 m=len(A)//2
 W,U=transform(m)
 Y=np.arcsinh(np.sqrt(Z[:,None]+0j)*np.asarray(A)[None,:])
 L=(Y@W.T)
 G=np.exp(L-np.max(L.real,axis=1)[:,None])
 B=(G[:,None,:]*U.T[None,:,:])@U
 return np.linalg.slogdet(B)[0]
def f(A,z,idx=0):
 m=len(A)//2
 W,U=transform(m)
 y=np.arcsinh(np.sqrt(z+0j)*np.asarray(A))
 L=W@y
 G=np.exp(L-np.max(L.real))
 B=(G[:,None]*U).T@U
 return np.linalg.det(B)
def check(m,N,seed=1337):
 R=np.random.default_rng(seed)
 Z=1j*np.logspace(-9,9,800)
 for i in range(N):
  A=R.uniform(-1,1,2*m)*np.exp(R.uniform(-1.5,1.5,2*m))
  A.sort()
  start=sigs(A,Z)
  angle=np.unwrap(np.angle(start))
  cross=np.abs(np.diff(angle)).max()
  if cross>=2.9:
   print('maybe',m,i,cross,A,flush=True)
   j=np.argmax(np.abs(np.diff(angle)))
   res=opt.root(lambda x:(f(A,x[0]+1j*x[1]).real,f(A,x[0]+1j*x[1]).imag),[0,Z[j].imag])
   print(res.x,res.fun,res.success,flush=True)
   if res.success and res.x[0]>0: return
  elif i % 100 == 0: print('regular',m,i,cross,angle[-1]/np.pi,flush=True)
if __name__=='__main__': check(*map(int,sys.argv[1:]))
