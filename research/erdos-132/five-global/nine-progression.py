"""Nine circular sites in angular progression. Exact univariate gcd test."""

from itertools import permutations
from sympy import QQ
from sympy.polys.rings import ring


R,z = ring('z',QQ)


def verify(axis):
    s = 16
    scaled = lambda exponent: z**(s+exponent)+z**(s-exponent)
    U = list(dict.fromkeys(scaled(2*j-axis) for j in range(9)))
    labels = [2*z**s-scaled(2*k) for k in range(1,9)]
    D = U[0]-U[1]
    residues = []
    for a,b in permutations(labels,2):
        N=b-a
        if N in (D,-D): continue
        F=(N**2+D**2)*z**s-N*D*U[0]-a*D**2
        if not F:
            products=[]
            for h in range(2,len(U)):
                p=R.one
                for v in labels: p*=(v-a)*D-N*(U[0]-U[h])
                if p: products.append(p)
            assert products, ('generic pin',axis)
            F=min(products,key=lambda f:f.degree())
        f=F.exquo(F.gcd(F.diff(z))).monic()
        f=f.exquo(f.gcd(z*N*D*(N+D)*(N-D)))
        # A core with exactly eight chord labels must have v=z^2 of order
        # >=16 or infinite. Smaller orders cannot yield eight chord lengths.
        for k in range(1,16):
            f=f.exquo(f.gcd(z**(2*k)-1))
        for h in range(2,len(U)):
            if f.degree()<1: break
            p=R.one
            for v in labels:
                p=p*((v-a)*D-N*(U[0]-U[h]))%f
            f=f.gcd(p)
        if f.degree()>0: residues.append(f.monic())
    return set(residues)


if __name__=='__main__':
    for a in range(1,9):
        residues=verify(a)
        print('axis',a,'surviving polynomials',[f.as_expr() for f in residues],flush=True)
        assert not residues
