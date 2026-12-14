"""Reproduce the two-state and paired-root calculations over the rationals."""
from fractions import Fraction as Q
from itertools import product


def solve(matrix, target):
    a = [list(row) + [z] for row, z in zip(matrix, target)]
    for i, row in enumerate(a):
        s = row[i]
        assert s
        a[i] = [x/s for x in row]
        for j, old in enumerate(a):
            if i != j:
                a[j] = [x-old[i]*y for x, y in zip(old, a[i])]
    return [row[-1] for row in a]


def law(pos, neg, hold=Q(0)):
    # Equalize the two mean contributions.
    a = sum((k+1)*v for k, v in enumerate(pos))
    b = sum((k+1)*v for k, v in enumerate(neg))
    wt = {k+1: Q(v*b) for k, v in enumerate(pos) if v}
    wt.update({-k-1: Q(v*a) for k, v in enumerate(neg) if v})
    p = {k: (1-hold)*v/sum(wt.values()) for k, v in wt.items()}
    if hold:
        p[0] = hold
    assert sum(p.values()) == 1 and sum(k*v for k, v in p.items()) == 0
    return p


def convolution(*args):
    out = {0:Q(1)}
    for poly in args:
        t = {}
        for j,x in poly.items():
            for i,y in out.items():
                t[i+j] = t.get(i+j,Q(0))+x*y
        out = {k:v for k,v in t.items() if v}
    return out


def rootlaw(U,V):
    # U gives the inside roots. V gives reciprocals of the outside roots.
    gen = convolution({0:Q(2),-1:Q(-1),1:Q(-1)},
                      *[{0:Q(1),-1:-r} for r in U],
                      *[{0:Q(1),1:-r} for r in V])
    p = {k:-v/gen[0] for k,v in gen.items() if k}
    assert min(p.values())>0 and sum(p.values())==1
    assert sum(k*v for k,v in p.items())==0
    return p


def profile(p,N):
    # Direct solve for right exit from (0,N+1), followed by spatial differencing.
    M = [[Q(i == j)-p.get(j-i,0) for j in range(1,N+1)] for i in range(1,N+1)]
    b = [sum(v for k,v in p.items() if k>=N+1-i) for i in range(1,N+1)]
    h = [Q(0)]+solve(M,b)+[Q(1)]
    return [b-a for a,b in zip(h,h[1:])]


def amplitude(p,r,row):
    V = [sum(v*(1-r**(k-j))/(1-r) for k,v in p.items() if k>=j+1)
         for j in range(max(p))]
    Wprime = -r/(1-r)*sum(k*v*r**(k-1) for k,v in p.items())
    ans = sum(x*y for x,y in zip(row,V))/Wprime
    assert ans*Wprime>0
    return ans


def paired_perturbation(j,r):
    # A signed difference with fourth-order cancellation at 1 and double
    # zeros at the negative pair. It begins at the prescribed magnitude.
    D = convolution({j:Q(1)}, *([{0:Q(1),1:Q(-1)}]*4),
                    *([{0:-r,1:Q(1)}]*2), *([{0:Q(1),1:-r}]*2))
    t=Q(1,100)
    base = rootlaw([r]+[-t]*(j+6), [r]+[-t]*(j+6))
    eps = min(base[k]/abs(v) for k,v in D.items())/3
    for k,v in D.items():
        base[k]+=eps*v
        base[-k]-=eps*v
    assert min(base.values())>0 and sum(base.values())==1
    assert all(sum(k**d*v for k,v in base.items())==0 for d in (1,3))
    assert all(sum(v*z**k for k,v in base.items())==1 for z in (r,1/r))
    return base


def check_first_asymmetry(p,j,r):
    rows=[profile(p,N) for N in range(j+3)]
    pstar={-k:v for k,v in p.items()}
    for N in range(j):
        assert rows[N]==rows[N][::-1]
    d=[Q(0)]
    for a,b in zip(rows[1:],rows[2:]):
        u=b[-1]/a[-1]
        v=b[0]/a[0]
        d.append((u-v)/(u+v))
    assert not any(d[:j]) and d[j]!=0
    assert d[j]*(p[j]-p[-j])>0
    assert all(amplitude(p,r,row)==amplitude(pstar,r,row[::-1]) for row in rows[:j+1])
    N=j+1 if j%2==0 else j+2
    newmatch=amplitude(p,r,rows[N])==amplitude(pstar,r,rows[N][::-1])
    fair=sum(rows[N][:N//2+1])==Q(1,2)
    assert not (fair and newmatch)


def main():
    tests = []
    for pos,neg in product(((1,),(1,3),(0,1,2),(4,2,1,7),(0,0,1),(3,0,0,2)),
                           repeat=2):
        for hold in (Q(0),Q(1,4)):
            tests.append((law(pos,neg,hold),None,None))
    r,s,t=-Q(1,13),-Q(1,17),-Q(1,19)
    for U,V in [([r,s],[r,s]),([r,s,s,t],[r,s,t,t]),([r,s],[r,t]),
                ([r,s,s],[r,s,s]),([r,s,t,t],[r,s,t,t]),([r],[r,s,t])]:
        tests.append((rootlaw(U,V),r,rootlaw(U[1:],V[1:]) if U==V else None))
    counts = dict(profiles=0,transitions=0,amplitudes=0,deflations=0)
    for p,r,deflated in tests:
        rows=[profile(p,N) for N in range(16)]
        counts['profiles']+=len(rows)
        A=[amplitude(p,r,row) for row in rows] if r else None
        for N in range(1,len(rows)-1):
            R,Q0,H = rows[N+1],rows[N],rows[N-1]
            u=R[-1]/Q0[-1]
            v=R[0]/Q0[0]
            kap=u+v-1
            assert 0<kap<=1
            direct=[u*x+v*y-kap*z for x,y,z in zip([0]+Q0,Q0+[0],[0]+H+[0])]
            assert R==direct
            counts['transitions']+=1
            if r:
                assert A[N+1]==(u/r+v)*A[N]-kap/r*A[N-1]
                counts['amplitudes']+=1
            if deflated and N%2==0:
                coeff=r*A[N+1]/A[N-1]
                assert coeff<0
                expected=[(x-coeff*y)/(1-coeff) for x,y in zip(R,[0]+H+[0])]
                assert expected==profile(deflated,N+1)
                counts['deflations']+=1
    for j in range(1,11):
        check_first_asymmetry(paired_perturbation(j,r),j,r)
    print('10 first-asymmetry examples checked')
    print(len(tests),'other walks checked over the rationals')
    for key,value in counts.items():
        print(key,value)


if __name__=="__main__":
    main()
