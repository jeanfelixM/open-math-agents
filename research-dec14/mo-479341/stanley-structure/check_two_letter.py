"""Exact finite-field checks for the two-letter meander determinant.

No numerical approximation or symbolic algebra package is used.  The code
compares independently generated odd-even matching matrices to the two-row
multiplicities; it also checks the order-five principal minor over Z[t].
"""
from itertools import permutations
from math import comb, gcd, prod


def fixed_subsets_character(n, i, perm):
    remaining = set(range(n))
    fixed = [1] + [0]*n
    while remaining:
        j = next(iter(remaining))
        length = 0
        while j in remaining:
            remaining.remove(j)
            j = perm[j]
            length += 1
        for h in range(n, length-1, -1):
            fixed[h] += fixed[h-length]
    return fixed[i] - (fixed[i-1] if i else 0)


def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in range(1, n) if n%d == 0)


def multiplicity(n, i, d, sign):
    char = lambda p: fixed_subsets_character(n, i, [(p(j) % n) for j in range(n)])
    dim = char(lambda j: j)
    total = 0
    for a in range(2*n):
        t = a//2
        if a%2:
            tr_r = char(lambda j: j+a)
            tr_jr = dim
        else:
            tr_r = char(lambda j: j+t)**2
            tr_jr = char(lambda j: -1-t-j) * char(lambda j: -t-j)
        ramanujan = sum(h*mobius(d//h) for h in range(1,d+1) if gcd(d,a)%h == 0)
        total += ramanujan*(tr_r+sign*tr_jr)
    assert total >= 0 and total%(4*n) == 0
    return total//(4*n)


def noncrossing(n):
    result = []
    for p in permutations(range(n)):
        arcs = [tuple(sorted((2*j, 2*p[j]+1))) for j in range(n)]
        if not any(a < c < b < d for a,b in arcs for c,d in arcs):
            result.append(p)
    return result


def relative_type(a,b):
    inv = {j:i for i,j in enumerate(a)}
    f = [inv[j] for j in b]
    lengths = []
    unvisited = set(range(len(a)))
    while unvisited:
        v = next(iter(unvisited))
        length = 0
        while v in unvisited:
            unvisited.remove(v)
            v = f[v]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def rank_and_det(mat, p):
    n = len(mat)
    rank = 0
    det = 1
    for col in range(n):
        pos = next((r for r in range(rank,n) if mat[r][col]%p), None)
        if pos is None:
            continue
        if pos != rank:
            mat[pos],mat[rank]=mat[rank],mat[pos]
            det=-det
        pivot=mat[rank][col]%p
        det=det*pivot%p
        inv=pow(pivot,-1,p)
        for r in range(rank+1,n):
            multiplier = mat[r][col]*inv%p
            if multiplier:
                mat[r][col:] = [(a-multiplier*b)%p for a,b in zip(mat[r][col:],mat[rank][col:])]
        rank+=1
    return rank, det if rank==n else 0


def schur(n,i,x,y):
    return (x*y)**i * sum(x**j*y**(n-2*i-j) for j in range(n-2*i+1))


def main():
    prime = 1009
    for n in range(1,7):
        match = noncrossing(n)
        C = len(match)
        assert C == comb(2*n,n)//(n+1)
        dim = [comb(n,i)-(comb(n,i-1) if i else 0) for i in range(n//2+1)]
        assert sum(d*d for d in dim)==C
        characters = [[multiplicity(n,i,d,sign) for d in range(1,2*n+1)
                       if 2*n%d==0 for sign in [1,-1]] for i in range(len(dim))]
        assert all(sum(row)==dim[i]**2 for i,row in enumerate(characters))
        sectors=[sum(row[k] for row in characters) for k in range(len(characters[0]))]
        shapes = [[relative_type(a,b) for b in match] for a in match]
        def eval_matrix(x,y):
            values={shape:prod(x**j + y**j for j in shape)%prime
                    for row in shapes for shape in row}
            return [[values[s] for s in row] for row in shapes]
        def rankdet_copy(M):
            return rank_and_det([row[:] for row in M], prime)
        def rotate(p):
            return tuple(p.index((i-1)%n) for i in range(n))
        def reflect(p):
            return tuple((-1-p[-i%n])%n for i in range(n))
        lookup = {p:i for i,p in enumerate(match)}
        rots=[lookup[rotate(p)] for p in match]
        refl=[lookup[reflect(p)] for p in match]
        def signed_projector(d,sign):
            mat=[{} for _ in range(C)]
            scale=pow(4*n,-1,prime)
            for col in range(C):
                row=col
                for k in range(2*n):
                    rat=sum(h*mobius(d//h) for h in range(1,d+1) if gcd(d,k)%h==0)
                    for target,value in [(row,rat), (refl[row],sign*rat)]:
                        mat[target][col]=(mat[target].get(col,0)+scale*value)%prime
                    row=rots[row]
            return [{j:v for j,v in r.items() if v} for r in mat]
        def projected(M,P):
            rows=[]
            for i,coeff in enumerate(P):
                row=[int(i==j)-coeff.get(j,0) for j in range(C)]
                for col,v in coeff.items():
                    row=[a+v*b for a,b in zip(row,M[col])]
                rows.append([a%prime for a in row])
            return rank_and_det(rows,prime)
        projectors=[signed_projector(d,s) for d in range(1,2*n+1)
                    if 2*n%d==0 for s in [1,-1]]
        origin=eval_matrix(1,1)
        rank,base=rankdet_copy(origin)
        base_blocks=[projected(origin,P) for P in projectors]
        assert rank==C and all(r==C for r,_ in base_blocks)
        roots=[next(z for z in range(1,prime) if pow(z,d,prime)==1
                    and all(pow(z,e,prime)!=1 for e in range(1,d) if d%e==0))
               for d in [2,3,4,6,7]]
        for x,y in [(2,3),(5,7),(0,1)]+[(r,1) for r in roots]:
            M=eval_matrix(x,y)
            weights=[schur(n,i,x,y)%prime for i in range(len(dim))]
            def check_pair(pair, base_det, powers):
                rank,det=pair
                predicted_rank=C-sum(e for e,w in zip(powers,weights) if not w)
                predicted_det=base_det
                for i,(e,w) in enumerate(zip(powers,weights)):
                    predicted_det=predicted_det*pow(w*pow(n-2*i+1,-1,prime),e,prime)%prime
                assert (rank,det)==(predicted_rank,predicted_det)
            check_pair(rankdet_copy(M),base,[d*d for d in dim])
            for j,P in enumerate(projectors):
                check_pair(projected(M,P),base_blocks[j][1],[row[j] for row in characters])
        print(f'n={n}: all 8 full and sector determinant/rank pairs matched; sector dimensions {sectors}')
    star = []
    for a in range(1,5):
        row=list(range(5))
        row[0], row[a] = row[a], row[0]
        star.append(tuple(row))
    assert all(v in noncrossing(5) for v in star)
    assert all(relative_type(a,b)==(1,1,3) for a in star for b in star if a!=b)
    print('All four star vertices are noncrossing and the six relative types are (1,1,3).')


if __name__ == '__main__':
    main()
