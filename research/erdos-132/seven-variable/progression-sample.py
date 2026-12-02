"""Verify the exceptional progression directly over the real field Q(sqrt(2))."""
from itertools import combinations,product
from sympy import QQ,sqrt


def main():
    K=QQ.algebraic_field(sqrt(2))
    one=K.one
    s=K.unit-one
    v=4-s*s
    cs=[2*one,s]
    ss=[K.zero,one]
    for j in range(2,7):
        cs.append(s*cs[-1]-cs[-2])
        ss.append(s*ss[-1]-ss[-2])
    core=[(c/2,v*t/2) for c,t in zip(cs,ss)]
    sq=lambda p,q:(p[0]-q[0])**2+(p[1]-q[1])**2/v
    old={sq(p,q) for p,q in combinations(core,2)}
    assert len(old)==6
    centre=K.zero,K.zero
    pool={centre}
    for i,j,h in combinations(range(7),3):
        a,b=cs[i]-cs[j],ss[i]-ss[j]
        c,e=cs[i]-cs[h],ss[i]-ss[h]
        D=a*e-b*c
        assert D
        inv=one/D
        for l,m,n in product(old,repeat=3):
            p=(((m-l)*e-(n-l)*b)*inv,(a*(n-l)-c*(m-l))*inv)
            if sq(p,centre) in (K.zero,one) or sq(p,core[i])!=l: continue
            if len(old|{sq(p,q) for q in core})<=8: pool.add(p)
    wins=[]
    for count in range(len(pool),0,-1):
        for points in combinations(pool,count):
            labels={sq(p,q) for p,q in combinations(tuple(core)+points,2)}
            if len(labels)<=8: wins.append(points)
        if wins: break
    assert count==3
    print("seven consecutive at s=sqrt(2)-1:",len(pool),"off-circle candidates,",
          len(wins),"three-site maximizing subsets",flush=True)
    for p in wins[0]:
        print(tuple(K.to_sympy(c) for c in p))


if __name__=="__main__": main()
