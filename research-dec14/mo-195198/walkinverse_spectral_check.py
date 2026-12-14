"""Recompute (2) through (6) in rational polynomial quotients, with repeated roots."""
from itertools import product
from walkinverse_exact import Q, poly, add, scale, mul, star, solve, exits, moment


def G(nodes):
    g={0:Q(1)}
    for t in nodes:
        g=mul(g,{0:1/(1-t),1:-t/(1-t)})
    return g


def rem(f, g):
    f=f.copy()
    d=max(g)
    while f and min(f)<0:
        k=min(f)
        f=add(f,scale(g,-f[k]/g[0],k))
    while f and max(f)>=d:
        k=max(f)
        f=add(f,scale(g,-f[k]/g[d],k-d))
    return f


def wt(g,f):
    p=rem(f,g)
    return sum(p.values())


def geom(g,z):
    # Polynomial (1-G(w)/G(z))/(w-z) modulo G, equal to 1/(w-z).
    gz=sum(a*z**k for k,a in g.items())
    p={}
    for i,a in g.items():
        for j in range(i):
            p[j]=p.get(j,0)-a*z**(i-1-j)/gz
    return p


def check_interp(g):
    for z in [Q(0),Q(1,2),Q(1),Q(3)]:
        for i in range(-2,max(g)+1):
            f={i:Q(1)}
            p=rem(f,g)
            h=mul(f,poly([-1,1]),geom(g,z))
            assert sum(a*z**k for k,a in p.items()) == sum(a*z**k for k,a in g.items())*wt(g,h)


def fn(g,vals):
    return lambda f:sum(vals[k]*x for k,x in rem(f,g).items())


def check(U,V,n):
    u=G(U); v=G(V)
    def row(g,h,i):
        p=rem({-2*n-1-i:Q(1)},h)
        return [Q(i==k) for k in range(max(g))]+[p.get(k,Q(0)) for k in range(max(h))]
    M=[row(u,v,i) for i in range(len(U))]
    for j in range(len(V)):
        y=row(v,u,j)
        M.append(y[len(V):]+y[:len(V)])
    vals=solve(M,[Q(1)]*len(M))
    A=fn(u,vals[:len(U)]); B=fn(v,vals[len(U):])
    invu=geom(u,Q(1)); invv=geom(v,Q(1))
    center=poly([1])
    center=add(center,{-n:Q(-2),-2*n:Q(1)})
    lhs=A(mul(invu,center))-B(mul(invv,center))
    rhs=(wt(u,invu)-wt(v,invv)
         -2*(A(scale(invu,1,-n))-B(scale(invv,1,-n)))
         +A(mul(star(v),scale(invu,1,-2*n)))-B(mul(star(u),scale(invv,1,-2*n))))
    assert lhs==rhs
    diff=lambda k: 1-A({-n-1-k:Q(1)})-B({-n+k:Q(1)})
    assert all(diff(-n-1-i)==0 for i in range(len(U)))
    assert all(diff(n+i)==0 for i in range(len(V)))
    top=sum(diff(i) for i in range(n))
    low=-sum(diff(i) for i in range(-n,0))
    assert lhs==top+low
    return -(top+low)/(top-low)


if __name__=="__main__":
    r,s,t=-Q(1,23),-Q(1,29),-Q(1,31)
    sets=[([r,s,t],[r,s,t]),([r,r,s],[r,s,s]),([r,r,s,t],[r,s,s,t]),
          ([r,r,s,s,t],[r,s,s,t,t]),([r,r,r,s,s,t],[r,r,s,s,t,t])]
    total=0
    for A,B in sets:
        # A consists of the inside roots, B of the reciprocals of the outside roots.
        L=mul(G(B),star(G(A)),{-1:-1,0:2,1:-1})
        p=add({0:1},scale(L,-1/L[0]))
        assert min(p.values())>0 and moment(p)==0
        for n in (1,2,3,7):
            _,a,_=exits(p,n)
            expected=sum(a.values())-1
            for signs in product([1,-1],repeat=3):
                flip=dict(zip((r,s,t),signs))
                U=[x for x in A if flip[x]>0]+[1/x for x in B if flip[x]<0]
                V=[x for x in B if flip[x]>0]+[1/x for x in A if flip[x]<0]
                if len(U)!=len(A):continue
                if n==1:check_interp(G(U));check_interp(G(V))
                got=check(U,V,n)
                assert got==expected
                total+=1
    print(f"{total} exact comparisons of harmonic and first-exit biases passed.")
