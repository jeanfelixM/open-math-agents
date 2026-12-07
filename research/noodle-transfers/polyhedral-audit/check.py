"""Independent exact arithmetic replay of @vubui's Left to Solve note #1372721."""
from fractions import Fraction
from math import comb


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def rooted(n, m):
    a, b = n + 1, n + m
    return sum((k+1)*(3*k-2)//2 * choose(2*b-1-k, a-k)*choose(2*a-1-k, b-k)
               for k in range(min(a, b)+1))


def dyck_returns(n, m):
    return m*comb(2*n-m, n)//(2*n-m)


def main():
    refined, triangulated = [], []
    for n in range(1,40):
        for m in range(1,n+1):
            flags = 4*(2*n+3+m)
            lower = (rooted(n,m)+flags-1)//flags
            if lower < dyck_returns(n,m):
                refined.append((n,m))
            if m == n and lower < comb(2*n-2,n-1)//n:
                triangulated.append(n)
    assert refined == [(3,1), (3,2), (4,1)], refined
    assert triangulated == [3,4,5,6], triangulated
    ratio,n,m = min((Fraction(rooted(n,m),4*(2*n+3+m)*5**n), n, m)
                    for n in range(40,80) for m in range(n+1))
    assert ratio >= 1
    assert 5**40 >= (2*40+2)**2*4**40
    print('Small exceptions, refined and triangulated:',refined,triangulated)
    print('Smallest finite block ratio:',ratio,'at',n,m)


if __name__ == '__main__':
    main()
