"""Dyck-class and boundary-minimum check for two shared lower-row examples."""
from itertools import product
from fractions import Fraction


def crossing(rows, lo, hi, literal):
    active = list(range(lo + lo%2, hi + 1, 2))
    names = {i: i for i in active}
    ports = [set(), set()]
    for row, signs in enumerate(rows):
        h = {lo: 0}
        for i in range(lo + 1, hi + 1):
            h[i] = h[i-1] + signs[i]
        for i in active:
            if row == 0 and h[i] == min(h[t] for t in range(lo, i + 1)):
                if not literal or i != hi:
                    ports[row].add(i)
            if row == 1 and h[i] == min(h[t] for t in range(i, hi + 1)):
                if not literal or i != lo:
                    ports[row].add(i)
            for j in active:
                if i < j and h[i] == h[j] == min(h[t] for t in range(i, j + 1)):
                    x,y = names[i], names[j]
                    names = {t: x if v == y else v for t,v in names.items()}
    return int(any(names[i] == names[j] for i in ports[0] for j in ports[1]))


def test(I, J, incoming, outgoing, literal, expected):
    sites = list(range(I[0]+1, I[1]+1))
    lower = {i: (-1 if i in incoming else 1) if i%2 == 0
                else (1 if i-1 in outgoing else -1) for i in sites}
    a = b = ab = 0
    for word in product((-1, 1), repeat=len(sites)):
        upper = dict(zip(sites, word))
        f = crossing((upper, lower), *I, literal)
        g = crossing((upper, lower), *J, literal)
        a += f
        b += g
        ab += f*g
    n = 2**len(sites)
    assert (a,b,ab,n) == expected
    covariance = Fraction(ab*n - a*b, n*n)
    assert covariance == -Fraction(1,1024)
    print(I, J, ''.join('+' if lower[i] > 0 else '-' for i in sites), a,b,ab,n,covariance)


if __name__ == '__main__':
    test((0,11), (7,8), {6,8}, {0,6,10}, False, (964,1024,480,2048))
    test((-1,6), (1,4), {4}, {0}, True, (25,16,3,128))
