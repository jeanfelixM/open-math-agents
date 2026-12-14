"""Independent exact modular diagnostics for spectrum.md and odd-distinguished.md.

Use Python 3.10+ and NumPy.  Default through 7 (429 rows).  Argument 8
also runs on the 1430-row matching matrix.  No finite data are needed
for the universal results.
"""

import itertools
from functools import lru_cache
import math
import sys
import numpy as np


def prime(n):
    return n >= 2 and all(n % k != 0 for k in range(2, math.isqrt(n)+1))


def catalan(n):
    return math.comb(2*n, n)//(n+1)


@lru_cache(None)
def diagrams(n):
    if n == 0:
        yield_from = [()]
    else:
        yield_from = []
        for j in range(1, 2*n, 2):
            for left in diagrams((j-1)//2):
                for right in diagrams(n-1-(j-1)//2):
                    yield_from.append((j,)+tuple(i+1 for i in left)+(0,)+tuple(i+j+1 for i in right))
    return tuple(yield_from)


def overlays(n):
    perms = [tuple(w[i]//2 for i in range(0, 2*n, 2)) for w in diagrams(n)]
    assert len(set(perms)) == catalan(n)
    out = []
    for row in perms:
        inv = tuple(row.index(i) for i in range(n))
        line = []
        for col in perms:
            done = [False]*n
            shape = []
            for j in range(n):
                if not done[j]:
                    count = 0
                    while not done[j]:
                        done[j] = True
                        count += 1
                        j = inv[col[j]]
                    shape.append(count)
            line.append(tuple(sorted(shape)))
        out.append(line)
    return out


def solve(a, b, p):
    """Solve a x = b over F_p. Independent of the spectral formulas."""
    m = np.concatenate((a, b), axis=1)
    n = len(a)
    for k in range(n):
        piv = k + int(np.flatnonzero(m[k:, k])[0])
        m[[piv, k]] = m[[k, piv]]
        m[k, k:] = m[k, k:]*pow(int(m[k,k]), -1, p) % p
        r = m[:, k].copy()
        r[k] = 0
        m[:, k:] -= r[:, None]*m[k, k:]
        # Keep the trailing width, since entries on the left are final.
        m[:, k:] %= p
    assert np.array_equal(m[:, :n], np.eye(n, dtype=np.int64))
    return m[:, n:]


def charpoly(a, p):
    """Make upper Hessenberg by similarity then use the continuant recurrence."""
    a = a.copy() % p
    n = len(a)
    for k in range(n-2):
        nz = np.flatnonzero(a[k+1:, k])
        if not len(nz):
            continue
        i = k+1 + int(nz[0])
        a[[k+1, i]] = a[[i, k+1]]
        a[:, [k+1, i]] = a[:, [i, k+1]]
        v = a[k+2:, k] * pow(int(a[k+1, k]), -1, p) % p
        a[k+2:, k:] -= v[:, None]*a[k+1, k:]
        a[k+2:, k:] %= p
        a[:, k+1] = (a[:, k+1] + a[:, k+2:] @ v) % p
    assert not np.any(np.tril(a, -2))
    seq = [np.array([1], dtype=np.int64)]
    for j in range(n):
        row = np.zeros(j+2, dtype=np.int64)
        row[1:] = seq[-1]
        r = 1
        for i in range(j, -1, -1):
            row[:i+1] -= int(a[i, j]) * r * seq[i]
            if i == 0:
                break
            r = r*int(a[i,i-1]) % p
            if r == 0:
                break
        seq.append(row % p)
    return seq[-1]


def divides(a, b, p):
    assert a[-1] == 1
    r = b.copy()
    for j in range(len(r)-len(a), -1, -1):
        r[j:j+len(a)] = (r[j:j+len(a)] - int(r[j+len(a)-1])*a) % p
    return not np.any(r)


def signed_sums(hs, p):
    coeff = np.array([1], dtype=np.int64)
    for e in itertools.product((-1, 0, 1), repeat=len(hs)):
        z = e.count(0)
        if z % 2:
            continue
        val = sum(a*b for a,b in zip(e, hs)) % p
        for _ in range(catalan(z//2)):
            coeff = np.convolve(coeff, [-val, 1]) % p
    return coeff


def labeled_pairings(k):
    # Labels 0,1 are the scalars. A vector paired with j has label j+2.
    def gen(word):
        if None not in word:
            yield tuple(word)
            return
        i = word.index(None)
        for t in (0,1):
            word[i] = t
            yield from gen(word)
        for j in range(i+1,k):
            if word[j] is None:
                word[i],word[j] = j+2,i+2
                yield from gen(word)
                word[j] = None
        word[i] = None
    return list(gen([None]*k))


def formal_matrix(x,y,hs,cs,p):
    k = len(hs)
    al,be = (x+y)*pow(2,-1,p)%p, (x-y)*pow(2,-1,p)%p
    tau = x*y % p
    mats = []
    for h,c in zip(hs,cs):
        d = be*c % p
        F,H,G = al*al+be*be*(h*h+c*c), al*al+be*be, 2*al*be*h
        P,R = 2*be*h*d, 2*al*d
        mats.append(((F,G,P),(G,H,R),(-P,-R,-2*d*d)))
    D = labeled_pairings(k)
    a = np.zeros((len(D),len(D)), dtype=np.int64)
    for i, out in enumerate(D):
        for j, src in enumerate(D):
            both = [u for u in range(k) if min(out[u],src[u])>=2]
            for mask in range(1<<len(both)):
                carried = set(both[t] for t in range(len(both)) if mask>>t&1)
                fixed = [u for u in carried if src[u]-2 in carried]
                if any(src[u]!=out[u] for u in fixed):
                    continue
                m = sum(q>=2 for q in out)-len(fixed)
                assert m%2==0
                height = math.prod(range(1,m+2,2))
                w = pow(height,-1,p)
                for u in range(k):
                    w *= tau if u in carried else mats[u][min(2,out[u])][min(2,src[u])]
                    w %= p
                a[i,j] = (a[i,j]+w)%p
    return a


def verify(n):
    L = math.lcm(2*n,4)
    p = next(q for q in range(1, 12000, L) if q>900 and prime(q))
    zeta = next(q for q in range(2,p) if pow(q,L,p)==1 and all(pow(q,L//d,p)!=1 for d in range(2,L+1) if L%d==0 and prime(d)))
    z,i = pow(zeta,L//(2*n),p),pow(zeta,L//4,p)
    hs,cs = [],[]
    for j in range(1,n):
        r,t = pow(z,j,p),pow(z,-j,p)
        hs.append(2*i*pow(r-t,-1,p)%p)
        cs.append(i*(r+t)*pow(r-t,-1,p)%p)
        assert (hs[-1]**2-cs[-1]**2)%p == 1
    shapes = overlays(n)
    known = set(itertools.chain(*shapes))
    def build(fun):
        vals = {part: fun(part)%p for part in known}
        return np.array([[vals[part] for part in line] for line in shapes], dtype=np.int64)
    a = build(lambda part:int(len(part)==1))
    b = build(lambda part:math.prod(part) if len(part)==2 else 0)
    # Exact characteristic test for every eigenvalue and multiplicity.
    c = charpoly(solve(a,b,p),p)
    assert np.array_equal(c,signed_sums([n*h*pow(2,-1,p)%p for h in hs],p))
    k = (n-1)//2
    probes = [(5,-2),(7,3),(1,-1)] if n<8 else [(7,3)]
    for x,y in probes:
        h = build(lambda part:math.prod(x**j-y**j for j in part))
        full = charpoly(solve(a,h,p),p)
        mat = formal_matrix(x,y,hs[:k],cs[:k],p)
        factor = np.array([1],dtype=np.int64)
        for scalar in ([1] if n%2 else [x,y]):
            factor = np.convolve(factor,charpoly(n*(x-y)*scalar*mat,p))%p
        assert divides(factor,full,p)
    print(f"n={n} prime={p} rows={len(a)} spectrum=pass transfer_degree={len(factor)-1} probes={probes}",flush=True)


def check_galois(n):
    L = math.lcm(2*n,4)
    patterns = set()
    for a in range(L):
        if math.gcd(a,L)>1:
            continue
        signs = [0]*(n-1)
        for j in range(1,n):
            u = a*j%(2*n)
            # Reflected values are equal. Count signs by the positive
            # argument up to reflection, allowing each argument twice.
            signs[a*j%n-1] = (-1)**(((a-1)//2 + u//n)%2)
        assert all(abs(q)==1 for q in signs)
        patterns.add(tuple(signs))
    assert len(patterns)==sum(math.gcd(a,L)==1 for a in range(L))//2
    if n%2==0 and n>=6:
        assert tuple(1 if j==n//2 else -1 for j in range(1,n)) not in patterns


if __name__ == '__main__':
    for n in range(2,201):
        check_galois(n)
    print("Galois sign patterns through 200 pass",flush=True)
    for n in range(2,1+(int(sys.argv[1]) if len(sys.argv)>1 else 7)):
        verify(n)
