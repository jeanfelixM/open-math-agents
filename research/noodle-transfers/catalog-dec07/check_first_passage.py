"""Check the killed-walk cofactor formula against exact transition probabilities."""
from fractions import Fraction as F
from math import prod

def denominator(p):
    # Leading principal minors of I-zK, in the variable t=z^2.
    prev, current = [F(1)], [F(1)]
    for i in range(1, len(p)-1):
        next_poly = current + [F(0)]*max(0,len(prev)+1-len(current))
        for j,c in enumerate(prev):
            next_poly[j+1] -= p[i] * (1-p[i+1]) * c
        prev, current = current, next_poly
    return current

def check(p, steps):
    n = len(p)
    # First hit at 1 following the mandatory first right step.
    mass = [F(0)]*(n+1)
    mass[1] = p[0]
    direct = [F(0)]*(steps+1)
    for m in range(2,steps+1):
        new = [F(0)]*(n+1)
        for i in range(1,n):
            new[i-1] += mass[i]*(1-p[i])
            new[i+1] += mass[i]*p[i]
        direct[m]=new[n]
        mass=new
    den = denominator(p)
    deflated = [F(1)]
    for k in range(1,(steps-n)//2+1):
        deflated.append(-sum(den[j]*deflated[k-j] for j in range(1,min(k+1,len(den)))))
    a=prod(p)
    for m,expected in enumerate(direct):
        actual = a*deflated[(m-n)//2] if m>=n and (m-n)%2==0 else F(0)
        assert expected==actual,(p,m,expected,actual)
    return len(direct)

if __name__ == '__main__':
    total=0
    for n in range(2,14):
        for p in ([F(1,2)]*n, [F(3,5)]+[F(1,4)]*(n-1), [F((i*i+3)%11+1, 13) for i in range(n)]):
            total+=check(p,55)
    print(f'{total} exact first-passage probabilities agreed')
