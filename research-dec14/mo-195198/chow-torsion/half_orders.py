"""Supplementary exact valuation checks for a half-occupied dyadic layer."""
from split_orders import Q, chi, kernel, mcols, phase, primes, rows, val


def secondary_rows(g, r0, sign, A, cols):
    # All columns are at layers k >= 2g.
    yield [Q(1,r*(2 if b else 1)) for k,r,b in cols]
    lim=max(8*r0,max((8 if b else 2)*r for k,r,b in cols))
    def entries(j,n,p,c):
        for k,r,b in cols:
            a = k-g
            u = k%(n//2)==0 and phase(-c*(k//(n//2)),r,b)
            v = a and a%(n//2)==0 and phase(j-c*(a//(n//2)),r,b)
            left = val(2**(2*A*k)-1,p) if u else 0
            right = val(2**(2*A*abs(a))-1,p) if v else 0
            yield left-right

    done=set()
    for n in range(2,2*max(k for k,r,b in cols)+1,2):
        for p,c in primes(A,n):
            for j in range(r0,lim,2*r0):
                if sign and chi(j//r0)!=sign:
                    continue
                v=tuple(entries(j,n,p,c))
                if v not in done and any(v):
                    done.add(v)
                    yield v


if __name__ == '__main__':
    count = 0
    for A, T in ((1,2),(1,3),(1,6),(1,10),(3,2),(5,2)):
        for h in range(2,T+1,4):
            for half in (-1,1):
                for g in range(2,h+1,2):
                    cols = [u for u in mcols(A,h,T) if u[0]>=2*g]
                    if not cols:
                        continue
                    mat = list(rows(h,A,T,cols,half))
                    tests = [(0,0)] if h==g else []
                    for i in range(1,g.bit_length()):
                        r = 1<<i
                        if g%r==0:
                            tests.extend((r,c) for c in ((-1,1) if g//r%4==2 else (0,)))
                    for r0,sign in tests:
                        a = mat[:]
                        if r0:
                            a.extend(secondary_rows(g,r0,sign,A,cols))
                        else:
                            for ix,(k,r,b) in enumerate(cols):
                                if k==2*g and r!=2:
                                    a.append([int(ix==j) for j in range(len(cols))])
                        assert not kernel(a), (A,T,h,half,g,r0,sign)
                        print(f"A={A} T={T:2d} h={h:2d} class={half:2d} g={g:2d} "
                              f"r0={r0} second={sign:2d} rank=columns={len(cols):2d}")
                        count += 1
    print(count, "half-layer systems have trivial kernels")
