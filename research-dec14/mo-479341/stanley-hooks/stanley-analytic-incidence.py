exec(open(__file__.replace('incidence','rank')).read().split("if __name__")[0])
def tags(n):
 c=gettop(n)
 k=len(c)-1
 for r in range(1,k+1):
  Q=[np.ones(c[0].shape,dtype=int)]+[np.zeros_like(c[0]) for j in range(k)]
  U=[np.ones(c[0].shape,dtype=int)]+[np.zeros_like(c[0]) for j in range(k)]
  for i in range(1,r+1):
   for j in range(n//i):
    for h in range(r,i-1,-1):
     Q[h]+=(-1)**(i-1)*(c[i]>j)*Q[h-i]
     U[h]+=(c[i]>j)*U[h-i]
  prev=np.array([comb(i,r-1) for i in range(n+1)],dtype=int)[c[1]]
  a=rank(prev)
  full=rank(np.array([comb(i,r) for i in range(n+1)],dtype=int)[c[1]])-a
  h=rank(Q[r]+prev)-a
  t=rank(U[r]+prev)-a
  b=rank(Q[r]+U[r]+prev)-a
  print(n,r,'h',h,'t',t,'both',b,'full',full,flush=True)
for n in map(int,sys.argv[1:]): tags(n)
