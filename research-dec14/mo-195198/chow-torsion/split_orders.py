"""Rational valuation matrices for the dyadic full-layer proof.

Run with Python 3 and the standard library, beside small_orders.py.
Each unknown is one multiplicity difference on its indicated phase class.
"""
from fractions import Fraction as Q
from functools import lru_cache
from small_orders import kernel,factors

def val(n,p):
    t=0
    assert n
    while n%p==0:
        t+=1
        n//=p
    return t


def chi(x):
    return 1 if x%8 in (1,7) else -1


def derivative(k,r,c,A):
    a=k//r*A
    if not c:
        return Q(1,r*(1+2**a))
    u=Q(2)**((1-a//2)//2)
    v=Q(2)**(-a//2)
    return (2*v-c*u)/(1+v-c*u)/(4*r)


def phase(a,r,c):
    return (a%r==0 and (a//r)%2==1 and
            (c==0 or chi(a//r)==c))


@lru_cache(None)
def primes(A,n):
    out=[]
    for p in factors(2**(A*n)-1):
        if any(pow(2,A*(n//q),p)==1 for q in factors(n)):
            continue
        if n%8==4:
            m=A*n//4
            v=pow(2,(m-1)//2,p)+pow(2,(-m-1)//2,p)
            assert v%p in (1,p-1)
            c=1 if v%p==1 else 3
        else:
            c=1
        out.append((p,c))
    return out


def rows(h,A,T,cols,half=0):
    # Logarithmic derivative at one and valuation at two.
    yield [derivative(k,r,b,A) for k,r,b in cols]
    yield [Q(A*min(k,h)+int(k==h),r*(2 if b else 1))
           for k,r,b in cols]
    lim=max(8,max((8 if b else 2)*r for k,r,b in cols))
    def entries(j,n,p,c):
        for k,r,b in cols:
            a = k-h
            u = k%(n//2)==0 and phase(-c*(k//(n//2)),r,b)
            v = a and a%(n//2)==0 and phase(j-c*(a//(n//2)),r,b)
            left = val(2**(2*A*k)-1,p) if u else 0
            right = val(2**(2*A*abs(a))-1,p) if v else 0
            yield left-right

    # Residue order odd. Sum over the sample phases.
    for i in range(1,T+1,2):
        for p in factors(2**(A*i)-1):
            if half:
                yield [val(2**(A*(k-h))-1,p) if r==1 and b in (0, half) else 0
                       for k,r,b in cols]
            else:
                yield [(2 if not b else 1)*val(2**(A*(k-h))-1,p) if r==1 else 0
                       for k,r,b in cols]

    # Residue order even. Use individual sample phases.
    done=set()
    for n in range(2,2*T+1,2):
        for p,c in primes(A,n):
            for j in range(1,lim,2):
                if half and chi(j)!=half:
                    continue
                v=tuple(entries(j,n,p,c))
                if v not in done and any(v):
                    done.add(v)
                    yield v


def mcols(A,h,T):
    cols=[]
    for k in range(1,h+T+1):
        for i in range(k.bit_length()):
            r=2**i
            if k%r:
                continue
            if r==1 and not (h<k<=T):
                continue
            if r>1 and not (abs(h-k)<=T):
                continue
            for b in ([-1,1] if (k//r)%4==2 else [0]):
                cols.append((k,r,b))
    return cols


def check(A,T,h,cols):
    matrix = list(rows(h,A,T,cols))
    assert not kernel(matrix), (A,T,h,cols)
    print(f"A={A} T={T:2d} h={h:2d} rows={len(matrix):2d} rank=columns={len(cols):2d}")


if __name__ == '__main__':
    count = 0
    for A,T in ((1,2),(1,6),(1,10),(3,2),(5,2)):
        for h in range(1,T):
            check(A,T,h,mcols(A,h,T))
            count += 1
    for h in range(1,16):
        for T in (1,2,3):
            if T<3 and not (h>T and h+T==6):
                continue
            cols = [(k,r,c) for k,r,c in mcols(1,h,T) if k//r<=3 and r<=4]
            if any(k!=h and (k==T if r==1 else abs(k-h)==T) for k,r,c in cols):
                check(1,T,h,cols)
                count += 1
    assert count == 27
    print(count, "dyadic systems have trivial kernels")
