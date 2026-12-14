"""Check the exact constants and the finite-difference family with rational arithmetic."""
from fractions import Fraction as Q
from math import comb
from walkinverse_exact import add, scale, exits, moment


def s(x): return x + x*x/2

def err(x): return x*s(x)/(1-x)

def f(x): return 5*(1+2*x)/(3+2*x)


def check_constants():
    a,b,c = Q(6,25),Q(27,100),Q(2,7)
    assert 1-4*b+b*b<0
    assert 2*s(a)+5*err(a)<Q(963,1000)
    assert (1+b/2)*(2+5*b/(1-b))<Q(22,5)
    assert Q(7,2)*a-Q(18,5)+Q(9,10)/a==Q(99,100)
    assert Q(7,2)-Q(9,10)/b**2<0
    assert f(a)==Q(185,87)
    assert f(a)*s(a)+5*err(a)==Q(168,625)*(Q(185,87)+Q(30,19))<1
    assert 1-c*c>Q(9,10) and s(c)/(1-c)<1
    assert Q(2)<=f(a)<=f(c)<=Q(11,5)
    assert 20/(3+2*a)**2<2
    assert s(c)<Q(1,3) and 1+c==Q(9,7)
    assert Q(9,7)*c/(1-c)+Q(1,3)/(1-c)**2 < Q(6,5)
    assert Q(2,3)+Q(11,5)*Q(9,7)+6<10<Q(45,4)
    assert Q(25,2)*a-3==0
    print("All rational endpoint and slope estimates verified.")


def example(h,k):
    delta=Q(1,2**(k+6)*(2*h+k+1)**3)
    p0={}
    perturb={}
    for j in range(k+2):
        v=(-1)**j*comb(k+1,j)
        i=2*h+j
        p0[i]=p0[-i]=2*delta*abs(v)
        perturb[i]=delta*v
        perturb[-i]=-delta*v
    p0[1]=p0[-1]=(1-sum(p0.values()))/2
    p=add(p0,perturb)
    assert sum(p.values())==1 and min(p.values())>0
    assert moment(p,2)<Q(3,2)*sum(abs(i)*q for i,q in p.items())
    assert all(moment(p,j)==moment(p0,j) for j in range(1,k+1))
    for n in range(1,h+1):
        _,A,B=exits(p,n)
        assert sum(A.values())==sum(B.values())==1
    _,A,B=exits(p,h+1)
    assert sum(A.values())<1<sum(B.values())


if __name__=="__main__":
    check_constants()
    for h in range(1,10):
        for k in (1,2,3,6,9,12):
            example(h,k)
    print("54 exact asymmetric examples passed the barrier, moment and sign checks.")
