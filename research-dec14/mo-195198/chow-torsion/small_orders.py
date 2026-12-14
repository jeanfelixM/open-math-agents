"""Exact reduced systems for the exceptional dyadic order with 2^6 - 1."""
from fractions import Fraction as Q


def factors(a):
    d = {}
    i = 2
    while i*i <= a:
        while a % i == 0:
            d[i] = d.get(i, 0)+1
            a //= i
        i += 1
    if a > 1:
        d[a] = 1
    return d


def kernel(rows):
    a = [list(map(Q, r)) for r in rows]
    if not a:
        return []
    n = len(a[0])
    piv = {}
    for r in a:
        for i in range(n):
            if not r[i]:
                continue
            if i in piv:
                r = [x-r[i]*y for x, y in zip(r, piv[i])]
            else:
                r = [x/r[i] for x in r]
                for j, v in list(piv.items()):
                    piv[j] = [x-v[i]*y for x, y in zip(v, r)]
                piv[i] = r
                break
    return [[int(i == j) if i not in piv else -piv[i][j]
             for i in range(n)] for j in range(n) if j not in piv]


def rows(h, cols):
    dics = []
    for k, r in cols:
        assert k % r == 0
        # The unknown is D/r.
        d = {p: r*v for p, v in factors(2**(k//r)+1).items()}
        d[2] = -min(k,h)
        for p,v in factors(2**abs(k-h) + (-1 if r == 1 else 1)).items():
            d[p] = d.get(p, 0)-v
        dics.append(d)
    row = [[d.get(p, 0) for d in dics] for p in set().union(*dics)]
    row += [[Q(1,2**(k//r)+1) for k,r in cols]]
    return row


if __name__ == '__main__':
    systems = 0
    for h in range(1,16):
        for T in (1,2,3):
            if T != 3 and not (h>T and h+T==6):
                continue
            cols = [(k,r) for k in range(max(h-T,1),h+T+1)
                    for r in [2,4] if k%r == 0 and k//r<=3]
            cols += [(k,1) for k in range(h+1,T+1)]
            if not any(k!=h and (k==T if r==1 else abs(k-h)==T)
                       for k,r in cols):
                continue
            mat = rows(h, cols)
            if T == 3 and h % 2:
                mat.append([int(r==4)*(int(abs(k-h)==1)-2*int(abs(k-h)==3))
                            for k, r in cols])
            assert not kernel(mat), (h,T,cols)
            systems += 1
            print(f"h={h:2d} T={T} columns={cols} rank={len(cols)}")
    assert systems == 10
    print(systems, 'exceptional dyadic systems have trivial kernels')
