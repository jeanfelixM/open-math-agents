"""Constructive bijection for MO 348907 and its Gaussian refinement.

No counting formulas and no enumerations in the map. All gaps, ranks and
bits use zero-based indices. Word letters use the source's labels 1..d.
Public functions forward(d,n,P,list) and backward(d,n,Q,H,list) act on tuples.
H consists of the actual marked gap numbers, in increasing order.
The method is finite but can have long alternating paths. For small inputs
see test.py. Python 3.10+ and the standard library only.
"""
from functools import lru_cache
from itertools import combinations

empty = frozenset()
pair_cache = lru_cache(maxsize=60000)


def walk(side, data, *steps):
    """Compose signed correspondences. Each step is its own two-sided pairing."""
    j = 0 if side == 0 else len(steps) - 1
    while 0 <= j < len(steps):
        exit_side, data = steps[j](side, data)
        j += 1 if exit_side else -1
        side = 1 - exit_side
    return (0 if j < 0 else 1), data


@pair_cache
def wins(r, side, data):
    """D(x) <-> tournament bits. Transpose the first two tied vertices."""
    if side == 0:
        return 1, frozenset((i,j) for i,j in combinations(range(r),2)
                            if data[i] < data[j])
    score = list(reversed(range(r)))
    for i,j in data:
        score[i] -= 1
        score[j] += 1
    for i,j in combinations(range(r),2):
        if score[i] == score[j]:
            labels = list(range(r))
            labels[i],labels[j] = j,i
            def beats(u,v):
                return ((u < v) != ((min(u,v),max(u,v)) in data))
            return 1, frozenset((a,b) for a,b in combinations(range(r),2)
                                if beats(labels[b],labels[a]))
    return 0, tuple(score)


@pair_cache
def strip(x, side, data):
    """First lower row, exponent permutation, extra bits <-> top exponents."""
    if side:
        gap = data.index(0)
        a = data[:gap]+data[gap+1:]
        y = x[:gap]+tuple(t-1 for t in x[gap+1:])
        return 0, (y, tuple(v-1 for v in a), frozenset(a[gap:]))
    y, small, bits = data
    a = tuple(s+1 for s in small)
    e = tuple(int(v in bits) for v in a)
    z = tuple(t+u for t,u in zip(y,e))
    for i,v in enumerate(z):
        if x[i] < v < x[i+1]:
            yy = y[:i]+(v-(1-e[i]),)+y[i+1:]
            return 0, (yy,small,bits ^ {a[i]})
    for i in range(len(z)-1):
        if z[i] == z[i+1]:
            aa = a[:i]+(a[i+1],a[i])+a[i+2:]
            return 0, (y, tuple(t-1 for t in aa),
                       frozenset(t for t,u in zip(aa,e) if u))
    gap = len(z)-sum(e)
    return 1, a[:gap]+(0,)+a[gap:]


@pair_cache
def triangle_to_perm(x, side, data):
    """Triangle with denominator bits <-> D(x), by induction."""
    r = len(x)
    if r == 1:
        return (0,((),empty)) if side else (1,(0,))

    def lower(which,obj):
        if which == 0:
            rows, bits = obj
            y = rows[0]
            extra = frozenset(j-i for i,j in bits if j == r-1)
            sub = rows[1:], frozenset((i,j) for i,j in bits if j < r-1)
        else:
            y, sub, extra = obj
        dest, sub = triangle_to_perm(y,which,sub)
        if dest:
            return 1,(y,sub,extra)
        rows, bits = sub
        return 0,((y,)+rows, bits | frozenset((r-1-a,r-1) for a in extra))

    return walk(side,data,lower,lambda c,v: strip(x,c,v))


@pair_cache
def interlace(d,s,v,side,data):
    """Increasing d by s array bounded by v, with bits <-> top tournament."""
    r = d+s
    x = tuple(i+v*(i>=d) for i in range(r))

    def encode(c,u):
        if c:
            rows,bits = u
            A = tuple(tuple(rows[d+b-i-1][i]-i for b in range(s))
                      for i in range(d))
            return 0,(A,bits)
        A,bits = u
        rows = tuple(tuple(i+(v if i>=d else 0 if i+t<d else A[i][i+t-d])
                           for i in range(r-t)) for t in range(1,r))
        return 1,(rows,bits)

    return walk(side,data,encode,lambda c,u: triangle_to_perm(x,c,u),
                lambda c,u: wins(r,c,u))


def transpose(A, width):
    """Exchange array width with the bound on its entries."""
    return tuple(tuple(sum(u >= width-j for u in row) for j in range(width))
                 for row in A)


def cross_shift(d,s,side,data):
    """Reindex the cross bits of a large and a small tournament."""
    out = [set(),set()]
    for group,edges in enumerate(data):
        for i,j in edges:
            if i < d <= j:
                t = (j-d+1 if group == 0 else 0) if side == 0 else (
                     j-d if group == 0 else s)
                j1 = (d+t if side==0 else d+t-1)
                if (side==0 and t==s) or (side==1 and t==0):
                    out[1].add((i,d))
                else:
                    out[0].add((i,j1))
            else:
                out[group].add((i,j))
    return 1-side,tuple(map(frozenset,out))


@pair_cache
def box_pair(d,n,s,side,data):
    """Signed correspondence in (1), before cancelling the extra bits."""
    def factor(which,i):
        step = s if i==0 else 1
        height = (n-which) if i==0 else n-1+which*s
        def move(c,obj):
            t,z = interlace(d,step,height,c ^ which,obj[i])
            return t ^ which, ((z,obj[1]) if i==0 else (obj[0],z))
        return move
    return walk(side,data,factor(0,0),factor(0,1),
                lambda c,u: cross_shift(d,s,c,u),factor(1,1),factor(1,0))


@lru_cache(maxsize=180000)
def box_cancel(d,n,s,side,A,J):
    """Cancel nonzero decorations by recursing at strictly lower volume."""
    grade = sum(map(sum,A))+sum(map(sum,J))
    c,u = side, ((A,empty),(J,empty))
    while True:
        c, ((T,b),(L,h)) = box_pair(d,n,s,c,u)
        w = sum(map(sum,T))+sum(map(sum,L))
        assert w + sum(j-i for i,j in b) + sum(j-i for i,j in h) == grade
        if not b and not h:
            assert c != side
            return T,L
        assert w < grade
        T,L = box_cancel(d,n,s,c,T,L)
        c,u = 1-c, ((T,b),(L,h))


def box(d,n,s,side,A,L):
    B,V = box_cancel(d,n,s,side,transpose(A,s),tuple((v,) for v in L))
    return transpose(B,n-1+side),tuple(t[0] for t in V)


def ascents(w):
    return tuple(i for i in range(1,len(w)) if w[i-1]<w[i])


def special(d,q):
    return {0} | {i+1 for i,t in enumerate(q) if t==d} | set(ascents(q))


def fill(d,w,bars):
    A = [[] for _ in range(d)]
    level = 0
    for i,t in enumerate(w):
        level += bars[i]+(i>0 and w[i-1]<t)
        A[d-t].append(level)
    return tuple(map(tuple,A))


def read(d,A,s):
    cells = sorted((t,i,j) for i,row in enumerate(A) for j,t in enumerate(row))
    w = tuple(d-i for t,i,j in cells)
    values = (0,)+tuple(t for t,i,j in cells)+(s,)
    req = set(ascents(w))
    bars = tuple(b-a-int(i in req) for i,(a,b) in enumerate(zip(values,values[1:])))
    assert min(bars)>=0
    return w,bars


def remove_stars(d,q,bars,L):
    """Place stars before bars or at the end of special gaps."""
    S = special(d,q)
    slots = [g for g,b in enumerate(bars) for _ in range(b+(g in S))]
    stars = [slots[t] for t in L]
    H = tuple(sorted(set(stars)-S))
    active = sorted(S | set(H))
    V = tuple(j for j,g in enumerate(active)
              for _ in range(stars.count(g)-(g in H)))
    # Each nonempty ordinary marked gap has a final bar. Delete just that one.
    vec = [0]
    k = 0
    for g,b in enumerate(bars):
        if g:
            vec.append(0)
        for l in range(b+(g in S)):
            vec.extend([0]*L.count(k))
            k += 1
            if l < b and not (g in H and l==b-1):
                vec[-1] += 1
    assert len(vec)==len(q)+d+1
    return (q,H,V),tuple(vec)


def restore_stars(d,q,H,V,vec):
    S = special(d,q)
    active = sorted(S | set(H))
    stars = H+tuple(active[j] for j in V)
    bars,L = [],[]
    slot = offset = 0
    for g in range(len(q)+1):
        count = vec[offset]
        for _ in range(stars.count(g)):
            L.append(slot+count)
            offset += 1
            count += vec[offset]
        bars.append(count+(g in H))
        slot += bars[-1]+(g in S)
        offset += 1
    assert offset==len(vec)
    return tuple(bars),tuple(L)


def decorated(d,n,s,side,obj,vec):
    if side==0:
        P,L = obj
        B,W = box(d,n,s,0,fill(d,P,vec),L)
        Q,b = read(d,B,s)
        return remove_stars(d,Q,b,W)
    Q,H,V = obj
    b,W = restore_stars(d,Q,H,V,vec)
    A,L = box(d,n,s,1,fill(d,Q,b),W)
    P,bars = read(d,A,s)
    return (P,L),bars


@pair_cache
def solve(d,n,side,obj):
    k = len(ascents(obj[0])) + (len(obj[1]) if side else 0)
    vec = (0,)*(d*n+1)
    while True:
        obj,vec = decorated(d,n,k,side,obj,vec)
        if not any(vec):
            return obj
        lower = len(ascents(obj[0])) + (0 if side else len(obj[1]))
        assert 0 <= lower < k and lower+sum(vec)==k
        obj = solve(d,n,1-side,obj)


def forward(d,n,P,L):
    """Return Q, increasing marked gap numbers, residual weak list."""
    return solve(d,n,0,(tuple(P),tuple(L)))


def backward(d,n,Q,H,V):
    """Return the long path and its weak list."""
    return solve(d,n,1,(tuple(Q),tuple(H),tuple(V)))
