"""Fresh finite diagnostics, independent of verify.py. Python 3.10+ and NumPy.

Compute the graph wedges in actual Darboux coordinates. Test the derivative
as a matrix identity and intertwine the compressed diagram operators with H.
All matrix residues are reduced modulo primes <= 3529, with inner dimensions
<= 924. The much larger Galois test uses arbitrary-precision Python integers.
"""
from collections import Counter
from itertools import combinations, product, count
from math import factorial, gcd, isqrt, lcm, prod
import numpy as np

def eye(k):
    return np.eye(k, dtype=np.int64)

def prime(q):
    return q >= 2 and all(q % i for i in range(2, isqrt(q)+1))

def solve(a, b, q):
    a = np.column_stack((a,b)) % q
    for j in range(len(a)):
        i = j + int(np.nonzero(a[j:,j])[0][0])
        a[[j,i]] = a[[i,j]]
        v = (a[j,j:] * pow(int(a[j,j]), -1, q)) % q
        a[:,j:] = (a[:,j:] - a[:,j,None] * v) % q
        a[j,j:] = v
    assert np.array_equal(a[:,:len(a)], eye(len(a)))
    return a[:,len(a):]

def dyck(n):
    for bits in combinations(range(2*n),n):
        stack, u = [], [0]*(2*n)
        for i in range(2*n):
            if i in bits:
                stack.append(i)
            elif stack:
                j = stack.pop()
                u[i], u[j] = j, i
            else:
                break
        else:
            yield u

def shape(u,v):
    # Follow the full uv permutation, including fixed points, before halving.
    unseen = set(range(len(u)))
    mult = Counter()
    while unseen:
        j = next(iter(unseen))
        k = 0
        while j in unseen:
            unseen.remove(j)
            j = u[v[j]]
            k += 1
        mult[k] += 1
    assert all(c % 2 == 0 for c in mult.values())
    return tuple(sorted(j for j,c in mult.items() for _ in range(c//2)))

def frame(n, q, z):
    # Rows are first all even, then all odd sites, columns all a then all b.
    r, m = n-1, (n-1)//2
    roots = {i*i%q:i for i in range(q)}
    L = lcm(8,2*n)
    assert prime(q) and pow(z,L,q)==1 and all(pow(z,j,q)!=1 for j in range(1,L))
    i, w = pow(z,L//4,q), pow(z,L//(2*n),q)
    inv = lambda x: pow(int(x),-1,q)
    F = np.zeros((n,r),dtype=np.int64)
    R, Q = eye(2*r), eye(2*r)
    Z1, Z2 = 0*Q, 0*Q
    J = np.array([[0,-1],[1,0]], dtype=np.int64)
    hc = []
    for t in range(m):
        j = t+1
        h = 2*i*inv(pow(w,j,q)-pow(w,-j,q))%q
        c = (pow(w,j,q)+pow(w,-j,q))*h*inv(2)%q
        hc.append((h,c))
        for k in range(n):
            p, s = pow(w,2*j*k,q), pow(w,-2*j*k,q)
            F[k,2*t] = roots[2*inv(n)%q]*(p+s)*inv(2)%q
            F[k,2*t+1] = -roots[2*inv(n)%q]*(p-s)*inv(2*i)%q
        a, b = slice(2*t,2*t+2), slice(r+2*t,r+2*t+2)
        R[b,b] = (c*J-eye(2))*inv(h)%q
        C = roots[(h+1)*inv(2)%q]
        S = c*inv(2*C)%q
        Q[a,a], Q[b,b] = C*eye(2), C*eye(2)
        Q[a,b], Q[b,a] = S*J, -S*J
        Z1[a,a], Z1[b,b] = h*eye(2), -h*eye(2)
        Z2[a,b], Z2[b,a] = c*J, c*J
    if n%2==0:
        F[:,-1] = [(-1)**k*roots[inv(n)] for k in range(n)]
        R[-1,-1] = -1
        Z1[r-1,r-1], Z1[-1,-1] = 1,-1
    assert np.array_equal(F.T@F%q,eye(r))
    D = F.T @ np.sign(np.arange(n)[None,:]-np.arange(n)[:,None]) @ F % q
    omega = np.block([[D,-D-eye(r)],[eye(r)-D,D]])
    g = np.diag([1]*r+[-1]*r)
    B = R@Q%q
    assert not np.any((B.T@omega@B - np.block([[0*D,eye(r)],[-eye(r),0*D]])) % q)
    assert not np.any((B.T@g@B-g)%q)
    inverse = g@B.T@g%q
    assert not np.any((inverse@g@B-Z1-Z2)%q)
    return F,inverse,Z1,Z2,hc,roots[2]

def graphs(n, us, F, inverse, q):
    r = n-1
    graphs = []
    for u in us:
        P = F[[j//2 for j in u[::2]]].T @ F % q
        graphs.append(inverse@np.vstack([eye(r),P])%q)
    graphs = np.array(graphs)
    # Expand all minors in the last column. Each column is a matching.
    rows = {():0}
    W = np.ones((1,len(us)), dtype=np.int64)
    for k in range(r):
        old = rows
        rows = {s:j for j,s in enumerate(combinations(range(2*r),k+1))}
        A = np.zeros((len(rows),len(us)),dtype=np.int64)
        for s,idx in rows.items():
            for j,v in enumerate(s):
                A[idx] += (-1)**(k-j)*W[old[s[:j]+s[j+1:]]]*graphs[:,v,k]
        W = A%q
    return rows,W

def parity(lst):
    return (-1)**sum(x>y for x,y in combinations(lst,2))

def check_graphs(n,q,data):
    r = n-1
    F,inv,Z1,Z2,_,_ = data
    us = list(dyck(n))
    types = [[shape(u,v) for v in us] for u in us]
    A = np.array([[int(len(t)==1) for t in row] for row in types])
    B = np.array([[prod(t) if len(t)==2 else 0 for t in row] for row in types])
    rows,W = graphs(n,us,F,inv,q)
    signs = np.array([(-1)**sum(j>=r for j in s) for s in rows])
    wt = W.T*signs
    assert not np.any((wt@W-n*A)%q)
    # Direct contraction and the induced once-per-slot off-diagonal action.
    small = {s:j for j,s in enumerate(combinations(range(2*r),r-2))} if r>=2 else {}
    contraction = np.zeros((len(small),len(us)),dtype=np.int64)
    diff = np.zeros_like(W)
    for s,k in rows.items():
        for j,t in enumerate(s):
            if t+r in s:
                u = tuple(v for v in s if v!=t and v!=t+r)
                contraction[small[u]] += (-1)**(s.index(t+r)-j-1)*W[k]
            for v in np.nonzero(Z2[:,t])[0]:
                if v not in s:
                    u = s[:j]+(int(v),)+s[j+1:]
                    diff[rows[tuple(sorted(u))]] += parity(u)*Z2[v,t]*W[k]
    assert not np.any(contraction%q)
    assert not np.any((wt@(diff%q))%q)
    diag = np.array([sum(Z1[t,t] for t in s) for s in rows])[:,None]
    assert not np.any((wt@((diag*W)%q)-2*B)%q)
    return A,types,rows,W,wt

def diagrams(m):
    # f, g, z_-, z, z_+ in this order. The entries are real in this basis.
    V = eye(5)
    delta = np.outer(V[3],V[3])-np.outer(V[2],V[4])-np.outer(V[4],V[2])
    if not m:
        yield eye(1).ravel()
        return
    for a in range(2):
        for rest in diagrams(m-1):
            yield np.kron(V[a],rest)
    for a in range(1,m):
        for rest in diagrams(m-2):
            t = np.kron(delta.ravel(),rest).reshape([5]*m)
            yield np.moveaxis(t,1,a).ravel()

def embed(n,rows,D,q,rt):
    # The global order of exterior coordinates is all a's followed by all b's.
    r, m = n-1,(n-1)//2
    v = pow(rt,-1,q)
    ans = []
    for extra in ([()] if n%2 else [(r-1,),(2*r-1,)]):
        E = np.zeros((len(rows),D.shape[1]),dtype=np.int64)
        for j,word in enumerate(product(range(5),repeat=m)):
            if not np.any(D[j]):
                continue
            terms = [((),1)]
            for k,letter in enumerate(word):
                a, b = 2*k, r+2*k
                A, B = (a,a+1),(b,b+1)
                cell = [[(A,v),(B,v)], [(A,v),(B,-v)], [((),1)],
                        [((a,b),v),((a+1,b+1),v)], [(A+B,-1)]][letter]
                terms = [(u+s,c*t%q) for u,c in terms for s,t in cell]
            for u,c in terms:
                u += extra
                E[rows[tuple(sorted(u))]] += c*parity(u)*D[j]
        ans.append(E%q)
    return ans

def local(x,y,h,c,rt,q):
    # Start with wedge-square minors of the conjugated four-by-four T.
    al,be = (x+y)*pow(2,-1,q)%q, (x-y)*pow(2,-1,q)%q
    d = be*c%q
    a,b = (al+be*h)%q,(al-be*h)%q
    T = np.array([[a,0,0,-d],[0,a,d,0],[0,-d,b,0],[d,0,0,b]])
    idx = list(combinations(range(4),2))
    E = np.array([[T[i,k]*T[j,l]-T[i,l]*T[j,k] for k,l in idx] for i,j in idx])%q
    M = (x*y%q)*eye(5)
    V = np.zeros((6,3),dtype=np.int64)
    V[0,:],V[5,:],V[1,:],V[4,:] = (1,1,0),(1,-1,0),(0,0,1),(0,0,1)
    V = V*pow(rt,-1,q)%q
    a3 = V.T@E@V%q
    assert not np.any((E@V-V@a3)%q)
    M[np.ix_([0,1,3],[0,1,3])] = a3
    F,H,G = al**2+be**2*(h**2+c**2),al**2+be**2,2*al*be*h
    P,R = 2*be*h*d, 2*al*d
    assert not np.any((a3-np.array([[F,G,P],[G,H,R],[-P,-R,x*y-2*d*d]]))%q)
    return M

def projected(D,ops,q):
    # Project by the actual Lefschetz polynomial, without rotation moments.
    m = len(ops)
    A = D.reshape((5,)*m+(-1,))
    for j,M in enumerate(ops):
        A = np.moveaxis(np.tensordot(M,A,axes=(1,j)),0,j)%q
    def step(A,up):
        out = np.zeros_like(A)
        for j in range(m):
            src,tgt = np.moveaxis(A,j,0),np.moveaxis(out,j,0)
            if up:
                tgt[3:5] += src[2:4]
            else:
                tgt[2:4] += src[3:5]
        return out%q
    result = A.copy()
    for j in range(1,m+1):
        A = step(A, False)
        term = A
        for _ in range(j):
            term = step(term, True)
        result += term*((-2)**j*pow(factorial(j)*factorial(j+1),-1,q)%q)
    result = result.reshape(D.shape)%q
    K = solve(D.T@D,D.T@result,q)
    assert not np.any((D@K-result)%q)
    return K

def check(n,q,z):
    data = frame(n,q,z)
    hc,rt = data[-2:]
    D = np.array(list(diagrams(len(hc)))).T
    if n<=7:
        A,types,rows,W,wt = check_graphs(n,q,data)
        mats = embed(n,rows,D,q,rt)
        C = solve(n*A, wt@np.hstack(mats), q)
        assert not np.any((W@C-np.hstack(mats))%q)
        coeffs = np.hsplit(C,len(mats))
        shapes = {t for row in types for t in row}
    for x,y in [(1,0),(0,-1),(2,-2),(3,-1),(1,-3),(3,1),(1,1)]:
        K = projected(D,[local(x,y,h,c,rt,q) for h,c in hc],q)
        if n<=7:
            values = {t:prod(x**j-y**j for j in t)%q for t in shapes}
            H = np.array([[values[t] for t in row] for row in types])
            for s,U in zip(([1] if n%2 else [x,y]),coeffs):
                assert not np.any((H@U - n*(x-y)*s*((A@U)%q)@K)%q)
    print(f'n={n} prime={q} diagrams={D.shape[1]} '+
          ('graph, derivative and transfer pass' if n<=7 else 'local wedges and global projection pass'),flush=True)

def galois(n):
    # Separate actual conjugate values by a homomorphism, not just sign patterns.
    L = lcm(2*n,4)
    units = [a for a in range(1,L) if gcd(a,L)==1]
    prime_divs = [a for a in range(2,L+1) if L%a==0 and prime(a)]
    start = 10**7//L
    for k in range(start,start+1000):
        p = k*L+1
        if not prime(p):
            continue
        candidates = (pow(j,k,p) for j in count(2))
        z = next(r for r in candidates if all(pow(r,L//a,p)!=1 for a in prime_divs))
        assert pow(z,L,p)==1
        w,i = pow(z,L//(2*n),p),pow(z,L//4,p)
        sums = [0 if j%n==0 else pow(pow(w,j,p)-pow(w,-j,p),-1,p) for j in range(2*n)]
        orbit = {n*pow(i,a,p)*sum(sums[a*j%(2*n)] for j in range(1,n))%p for a in units}
        if len(orbit)*2!=len(units):
            continue
        if n%2==0 and n>=6 and orbit & {(n-t)%p for t in orbit}:
            continue
        return p
    raise AssertionError(f'No separating prime in search window for n={n}')

def cone():
    # A homogeneous quartic in alpha,beta, degree <= 2 in t. Set beta=1,
    # h+c=k, h-c=1/k, then rescale alpha and beta by 2k to clear denominators.
    # The resulting polynomial has degree <= 8 in k.
    for k,alpha,t in product(range(1,10),range(5),range(-1,2)):
        a,b,v,d = 2*k*alpha,2*k,k*k+1,k*k-1
        tau,F,P = a*a-b*b,a*a+v*v+d*d,2*v*d
        assert (F+P*t)**2-(-P+(tau-2*d*d)*t)**2-tau*tau*(1-t*t)==4*a*a*(v+d*t)**2

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    cone()
    print('Cone polynomial identity passes the full degree grid.')
    for n,q,z in [(2,1009,192),(3,1201,90),(4,1129,31),(5,1361,160),
                  (6,1201,90),(7,1289,118),(8,1201,104),(9,3529,93)]:
        check(n,q,z)
    primes = [galois(n) for n in range(2,201)]
    print(f'Conjugate values separated through n=200, largest prime {max(primes)}.')
