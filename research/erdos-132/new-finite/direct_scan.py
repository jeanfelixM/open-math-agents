"""Independent check by testing every residue in smaller prime fields."""

from functools import cache
from math import isqrt


@cache
def scan(m):
    step = 2*m
    p = step * (1400//step + 1) + 1
    while any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        p += step
    for z in range(2, p):
        if pow(z, step, p) == 1 and len({pow(z,i,p) for i in range(step)}) == step:
            break
    else:
        raise AssertionError('no primitive root of the required order')
    full = [pow(z, 2*i, p) for i in range(m)]
    labels = {(1-v)*(1-pow(v,-1,p)) % p for v in full[1:]}
    limit = 2
    for a in (1, z):
        for r in range(2, p-1):
            pin = a*r % p
            conjugate = pow(a,-1,p)*r % p
            count = sum((v-pin)*(pow(v,-1,p)-conjugate) % p in labels for v in full)
            limit = max(limit, count)
    return limit


def check(n, h):
    k = n//2
    for s in range(1, 2*k+2):
        for t in range(2, h+1):
            assert s*t < h or (2*t-1)*s > 2*k+1
    for m in range(h,2*k+2):
        assert 2*h > m
        assert h-2*(k-m//2) > scan(m), (n,h,m,scan(m))


if __name__ == '__main__':
    check(17,11)
    for n in range(5,136):
        check(n, 2*(n+1)//3 + 1)
    print('Independent exhaustive scans passed for n=5..135 and (n,h)=(17,11).')
