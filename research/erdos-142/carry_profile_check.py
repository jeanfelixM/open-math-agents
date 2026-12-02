"""Reproduce the finite carry-state counts without using Mignosi's count as input."""

from fractions import Fraction
from math import floor, gcd


def profiles(k):
    m = k - 1
    # alpha+i*theta changes its floor at a line in (alpha,theta)-space.
    # Ordering of intercepts can change only at a rational slope of denominator <= m.
    breaks = sorted({Fraction(a,b) for b in range(1,m+1) for a in range(b+1)})
    states = set()
    for left,right in zip(breaks,breaks[1:]):
        slope = (left+right)/2
        intercepts = {(-i*slope) % 1 for i in range(m+1)}
        for alpha in intercepts:
            floors = [floor(alpha+i*slope) for i in range(m+1)]
            digits = [y-x for x,y in zip(floors,floors[1:])]
            states.add(tuple(x-y for x,y in zip(digits,digits[1:])))
    return states


def cutoff(k):
    return sum((k-i)*sum(gcd(j,i)==1 for j in range(1,i+1)) for i in range(1,k))


if __name__ == '__main__':
    for k in range(3,17):
        observed = len(profiles(k))
        assert observed == cutoff(k)
        print(f'k={k:2}  carry profiles={observed}')
