"""Independent order-nine check of the multiplicity-eleven tangent cone."""
from itertools import permutations
from flint import nmod_mat as Mat, nmod_poly as Poly

N, P = 9, 1009


def planar(f):
    mates = [0]*(2*N)
    for i, j in enumerate(f):
        a, b = 2*i, 2*j+1
        mates[a], mates[b] = b, a
    stack = []
    for i,j in enumerate(mates):
        if i < j:
            stack.append(i)
        elif stack.pop() != j:
            return None
    return tuple(mates)


def pointed_type(u, v):
    # The short components of the three allowed types are exactly common edges.
    common = sum(u[i]==v[i] for i in range(0,2*N,2))
    if common>2:
        return None
    a = next(i for i in range(0,2*N,2) if u[i]!=v[i])
    b = v[u[a]]
    length = 1
    while b!=a:
        b = v[u[b]]
        length += 1
    return common if length+common==N else None


def check():
    words = sorted(w for f in permutations(range(N)) if (w:=planar(f)) is not None)
    assert len(words)==4862
    orbit = {}
    reps = []
    sizes = []
    for w in words:
        if w in orbit:
            continue
        j = len(reps)
        reps.append(w)
        members=set()
        for sign in (-1,1):
            for k in range(2*N):
                members.add(tuple((k+sign*w[(sign*(i-k))%(2*N)])%(2*N) for i in range(2*N)))
        sizes.append(len(members))
        for u in members:
            assert u not in orbit
            orbit[u]=j
    d=len(reps)
    assert d==175 and len(orbit)==len(words)
    mats = [[[0]*d for _ in range(d)] for s in range(3)]
    for i,u in enumerate(reps):
        for v in words:
            typ=pointed_type(u,v)
            if typ is not None:
                mats[typ][i][orbit[v]]+=1
    A,B,C=(Mat(m,P) for m in mats)
    K,h=B.nullspace()
    assert h==11
    R=Mat([[K[i,j] for j in range(h)] for i in range(d)],P)
    L=Mat([[R[i,j]*sizes[i] for i in range(d)] for j in range(h)],P)
    assert (L*B).rank()==0
    T=(L*R).inv()*L
    a,c=T*A*R,T*C*R
    # Lagrange interpolation on a different prime and the direction a+t*c.
    NDISC=h*(h-1)
    def val(t):
        poly=(a+t*c).charpoly()
        return int(poly.resultant(poly.derivative()))
    x=Poly([0,1],P)
    product=Poly([1],P)
    for j in range(NDISC+1):
        product*=x-j
    disc=Poly([],P)
    for j in range(NDISC+1):
        q,r=divmod(product,x-j)
        assert not r
        disc+=q*(val(j)*pow(int(q(j)),-1,P)%P)
    assert int(disc(-1))==val(-1) and int(disc(-2))==val(-2)
    assert disc.degree()==NDISC and disc.gcd(disc.derivative()).degree()==0
    print('Independent unsigned sector',d,'nullity',h,'prime',P,'discriminant degree',disc.degree(),'gcd degree 0','leading',disc[NDISC],'constant',disc[0],flush=True)


if __name__=='__main__':
    check()
