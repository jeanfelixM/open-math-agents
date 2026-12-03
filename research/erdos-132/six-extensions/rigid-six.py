"""Six-site cyclotomic cores with seven or eight chords, m <= 32."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n%d for d in range(2,isqrt(n)+1))


def field(m, lower):
    p = m*((lower+m-1)//m)+1
    while not prime(p):
        p += m
    factors = [q for q in range(2,m+1) if m%q==0 and prime(q)]
    for seed in range(2,p):
        g = pow(seed,(p-1)//m,p)
        if all(pow(g,m//q,p)!=1 for q in factors):
            phases = [pow(g,i,p) for i in range(m)]
            assert len(set(phases))==m
            return p, phases, {x*x%p:x for x in range(p//2+1)}
    raise ArithmeticError


def cores(m):
    units = [u for u in range(1,m) if gcd(u,m)==1]
    covered = set()
    distance = [[1<<min((a-b)%m,(b-a)%m) for b in range(m)] for a in range(m)]
    for tail in combinations(range(1,m),5):
        sites = (0,*tail)
        mask = sum(1<<a for a in sites)
        if mask in covered or gcd(m,*tail)!=1:
            continue
        labels = 0
        for i,j in combinations(sites,2):
            labels |= distance[i][j]
        k = labels.bit_count()
        if k not in (7,8):
            continue
        for u in units:
            scaled = [u*a%m for a in sites]
            for b in scaled:
                covered.add(sum(1<<((a-b)%m) for a in scaled))
        yield sites,k


def tangent_dimension(sites,m):
    mod = 1009
    pivots = {}
    seen = {}
    for i,a in enumerate(sites):
        for j,b in enumerate(sites):
            if i==j:
                continue
            inc = [int(j==t)-int(i==t) for t in range(1,6)]
            phase = (b-a)%m
            if phase not in seen:
                seen[phase] = inc
                continue
            row = [(x-y)%mod for x,y in zip(inc,seen[phase])]
            for col in range(5):
                if not row[col]:
                    continue
                if col in pivots:
                    c = row[col]
                    row = [(t-c*s)%mod for t,s in zip(row,pivots[col])]
                else:
                    c = pow(row[col],-1,mod)
                    pivots[col] = [c*t%mod for t in row]
                    break
    return 5-len(pivots)


def positions(sites, k, fdata, triples=False):
    p,phase,roots = fdata
    anchors = [(phase[a],phase[-a]) for a in sites]
    def dist(a,b):
        return (a[0]-b[0])*(a[1]-b[1])%p
    old = {dist(a,b) for a,b in combinations(anchors,2)}
    assert 0 not in old and len(old)==k
    xy = set()
    if triples:
        # Independent direct trilateration replay, using all triples. In
        # the seven-label case at least four of the six hits are old.
        for (P,I),(Q,J),(R,K) in combinations(anchors,3):
            A,B,C,D = I-J,P-Q,I-K,P-R
            inv = pow((A*D-B*C)%p,-1,p)
            for a in old:
                for b in old:
                    for c in old:
                        x = ((b-a)*D-(c-a)*B)*inv%p
                        y = (A*(c-a)-C*(b-a))*inv%p
                        if dist((x,y),(P,I))==a:
                            xy.add((x,y))
    else:
        pairs = [(0,1)] if k==8 else [(0,1),(2,3),(4,5)]
        for i,j in pairs:
            x,y = anchors[i]; X,Y = anchors[j]
            d,e = (x-X)%p,(y-Y)%p
            invd,inv2e = pow(d,-1,p),pow(2*e,-1,p)
            for a in old:
                for b in old:
                    c = (b-a-d*e)%p
                    t = roots.get((c*c-4*d*e*a)%p)
                    if t is None:
                        continue
                    for h in {t,-t}:
                        u = (c+h)*inv2e%p
                        v = (c-e*u)*invd%p
                        xy.add(((x+u)%p,(y+v)%p))
    kept = {}
    for x,y in xy:
        if (x==0 and y==0) or x*y%p==1:
            continue
        extra = {dist((x,y),a) for a in anchors}-old
        if len(extra)<=8-k:
            kept[(x,y)] = next(iter(extra),None)
    return old,kept


def clique_size(adj, mask, best=0):
    def expand(candidates, size):
        nonlocal best
        best = max(best,size)
        while size+candidates.bit_count()>best:
            first = candidates & -candidates
            i = first.bit_length()-1
            candidates ^= first
            expand(candidates & adj[i],size+1)
    expand(mask,0)
    return best


def compatible(sites,k,fdata,check=False):
    p,_,_ = fdata
    old,kept = positions(sites,k,fdata)
    if check:
        assert (old,kept)==positions(sites,k,fdata,True)
    pts = list(kept)
    dist = {(i,j):(x-X)*(y-Y)%p
            for i,(x,y) in enumerate(pts) for j,(X,Y) in enumerate(pts[:i])}
    labels = {None}
    if k==7:
        labels |= set(kept.values()) | (set(dist.values()) - old)
    best = 0
    for label in labels:
        mask = sum(1<<i for i,pt in enumerate(pts)
                   if kept[pt] is None or kept[pt]==label)
        if mask.bit_count()<=best:
            continue
        adj = [0]*len(pts)
        for (i,j),v in dist.items():
            if v in old or v==label:
                adj[i] |= 1<<j
                adj[j] |= 1<<i
        best = clique_size(adj,mask,best)
    return best


def verify_eighteen():
    # Integral group-ring arithmetic modulo Phi_18(t)=t^6-t^3+1.
    # Values are coefficient tuples on 1,t,...,t^5.
    def monomial(k):
        coeff = [0]*18
        coeff[k%18] = 1
        for i in range(17,5,-1):
            coeff[i-3] += coeff[i]
            coeff[i-6] -= coeff[i]
        return tuple(coeff[:6])
    powers = [monomial(k) for k in range(18)]
    def norm(a,b):
        terms = [(i,1) for i in a] + [(i,-1) for i in b]
        return tuple(sum(u*v*powers[(i-j)%18][k] for i,u in terms for j,v in terms)
                     for k in range(6))
    examples = [((0,1,2,3,6,15),(0,3),8), ((0,1,2,4,8,16),(1,5),9)]
    for sites,pin,with_center in examples:
        p,phase,roots = field(18,5000)
        _,candidates = positions(sites,7,(p,phase,roots))
        residue = (sum(phase[i] for i in pin)%p,sum(phase[-i] for i in pin)%p)
        assert set(candidates)=={residue} and candidates[residue] is not None
        anchors = [(i,) for i in sites]
        old = {norm(a,b) for a,b in combinations(anchors,2)}
        new = {norm(a,pin) for a in anchors} - old
        assert len(old)==7 and len(new)==1
        assert norm(pin,()) not in {powers[0],(0,)*6}
        assert len(old|new|{powers[0],norm(pin,())})==with_center


def main():
    distribution=defaultdict(Counter)
    highest=defaultdict(list)
    centers = 0
    for m in range(6,33):
        fdata = field(m,5000)
        for sites,k in cores(m):
            dim = tangent_dimension(sites,m)
            n = compatible(sites,k,fdata)
            if k==8 and dim==0 and m%6==0:
                centers += any((a-b)%m in (m//6,5*m//6) for a,b in combinations(sites,2))
            distribution[k,dim][n] += 1
            if n>=(max([x[0] for x in highest[k,dim]],default=0)):
                if highest[k,dim] and n>highest[k,dim][0][0]:
                    highest[k,dim]=[]
                highest[k,dim].append((n,m,sites))
    for key,h in sorted(distribution.items()):
        print("chords, dimension",key,"orbit counts by upper bound",sorted(h.items()))
        high = highest[key]
        for n,m,sites in high:
            assert n==compatible(sites,key[0],field(m,5000),True)
        print("maximizers",len(high),"first",high[:4])
    assert distribution[7,0] == {0:56,1:2} and distribution[8,0] == {0:90}
    assert sum(sum(row.values()) for row in distribution.values()) == 1616
    verify_eighteen()
    print("Center permitted with rigid eight-chord cores:",centers,"of 90")


if __name__ == "__main__":
    main()
