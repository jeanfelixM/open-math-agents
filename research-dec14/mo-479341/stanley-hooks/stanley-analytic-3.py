exec(open(__file__.replace('3.py','rank.py')).read().split("if __name__")[0])
def main(n):
 c=gettop(n)
 f=c[1]
 b=f*(f-1)//2
 t=b*(f-2)//3
 g1=rank(b)
 g2=rank(t)
 # Project matrices to the kernel by reducing modulo a prime on a small basis.
 p=65521
 W=ker(b,p)
 Z=ker((W.T@c[3]%p)@W%p,p)
 for mat in (c[3], f*c[2], t):
  Q=(W.T@mat%p)@W%p
  print(n,g1,g2,g2-g1,rank(Q),flush=True)
  print('restricted',rank((Z.T@Q%p)@Z%p),flush=True)
def ker(b,p):
 A=b.copy()
 i=0
 for j in range(len(A)):
  a=np.flatnonzero(A[i:,j])
  if len(a)==0: continue
  A[[i,i+a[0]]]=A[[i+a[0],i]]
  A[i,i:]=A[i,i:]*pow(int(A[i,j]),-1,p)%p
  if i+1<len(A): A[i+1:,i:] = (A[i+1:,i:] - A[i+1:,j:j+1]*A[i,i:])%p
  i+=1
 piv=np.array([np.flatnonzero(a)[0] for a in A if np.any(a)])
 j=np.setdiff1d(np.arange(len(A)),piv)
 W=np.eye(len(A),dtype=np.int64)[:,j]
 for i in range(len(piv)-1,-1,-1): W[piv[i]] = -A[i]@W % p
 assert not np.any((b@W)%p)
 return W
for n in map(int,sys.argv[1:]): main(n)
