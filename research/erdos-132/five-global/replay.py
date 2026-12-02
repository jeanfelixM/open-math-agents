"""Second check, with direct distance formulas and finite-field certificates.

The parameter search is over algebraic closures. A finite list of rotations on
the unit circle would not suffice. The dodecagon also gets a direct modular scan.
"""

from itertools import combinations, permutations
from sympy import GF, QQ
from sympy.polys.rings import ring


K = QQ.cyclotomic_field(5)
S, x = ring('x', K)
xi = K.unit


def cross_difference(left, right):
    """x^2 times squared distance between phases x^a xi^b."""
    i,j = left
    k,l = right
    return 2*x*x - x**(2+i-k)*xi**((j-l)%5) - x**(2+k-i)*xi**((l-j)%5)


def pin_linear(site):
    """x^2 times the coefficient of r in squared distance to real r."""
    i,j = site
    return -x**(2+i)*xi**(j%5)-x**(2-i)*xi**((-j)%5)


def reduce_poly(f, target, p, root_of_unity):
    residue = {}
    for monomial, coefficient in f.items():
        value = 0
        for c in coefficient.to_list():
            value = (value*root_of_unity + int(c.numerator)*pow(int(c.denominator),-1,p)) % p
        residue[monomial] = value
    return target.from_dict(residue)


def modular_rejection(f, equations):
    for p in (101, 211, 331, 401):
        primitive = next(v for v in range(2,p) if pow(v,5,p) == 1)
        target,_ = ring('t', GF(p))
        try:
            g = reduce_poly(f,target,p,primitive)
            assert g.LC == target.domain.one
            for row in equations:
                prod = target.one
                for e in row:
                    prod = prod*reduce_poly(e,target,p,primitive) % g
                g = g.gcd(prod)
                if g.degree() == 0:
                    return True
        except ValueError:
            # A coefficient denominator vanished at this prime.
            continue
    return False


def check_pentagons(mixed):
    sites = [(1,j) for j in range(5)] + [(-1 if mixed else 0,j) for j in range(5)]
    labels = sorted({cross_difference(a,b) for a,b in combinations(sites,2)},key=str)
    B = list(dict.fromkeys(pin_linear(p) for p in sites))
    assert len(labels)==7 and len(B)==(5 if mixed else 8)
    branches = modular = 0
    for absent in range(len(B)):
        # If all entries hit, any choice of absent also handles that solution.
        keep = [b for i,b in enumerate(B) if i!=absent]
        for a,b in permutations(labels,2):
            branches += 1
            N,D = a-b,keep[0]-keep[1]
            if N in (D,-D):
                continue
            F = (N*N+D*D)*x**2+N*D*keep[0]-a*D*D
            assert F
            f = F.exquo(F.gcd(F.diff(x)))
            bad = x*(x**(20 if mixed else 10)-1)*D*N*(N-D)*(N+D)
            f = f.exquo(f.gcd(bad)).monic()
            if f.degree() == 0:
                continue
            equations = [[(e-a)*D-(v-keep[0])*N for e in labels] for v in keep[2:]]
            assert modular_rejection(f,equations), (mixed,absent,str(a),str(b))
            modular += 1
    return branches,modular


def check_reg_polygon(m):
    # 65521 is prime but need an exact primitive (2m)-th root.
    from math import isqrt
    p = next(p for p in range(4000,8001)
             if (p-1)%(2*m)==0 and all(p%d for d in range(2,isqrt(p)+1)))
    g = next(g for g in range(2,p) if len({pow(g,i,p) for i in range(2*m)})==2*m
             and pow(g,2*m,p)==1)
    powers = [pow(g,i,p) for i in range(2*m)]
    coords = [(v,pow(v,-1,p)) for v in powers[::2]]
    def dist(a,b): return (a[0]-b[0])*(a[1]-b[1])%p
    chords = {dist(coords[0],v) for v in coords[1:]}
    base = []
    need = 10-2*(8-m//2)
    for a in range(2):
        choices=[]
        for r in range(2,p-1):
            w=(r*powers[a]%p,r*powers[-a]%p)
            if sum(dist(w,v) in chords for v in coords)>=need:
                choices.append(r)
        base.append(choices)
    if m!=12:
        assert not any(base), (m,base)
        return []
    keys={(s*j):(s*(powers[j]+powers[-j]))%p for s in (-1,1) for j in (1,3,5)}
    assert not base[0] and set(base[1])==set(keys.values())
    # The complete modular lists are safe for upper bounds. The six radii
    # modeled by keys can be verified in characteristic zero (dodecagon.py).
    all_pins = [((0,0),'centre')] + [((r*powers[a]%p,r*powers[-a]%p),(a,k))
                for a in range(1,12,2) for k,r in keys.items()]
    result = []
    for h in range(1,7):
        core=[v for i,v in enumerate(coords) if i not in (0,h)]
        valid=[(w,k,{dist(w,v) for v in core}-chords) for w,k in all_pins
               if len({dist(w,v) for v in core}-chords)<=2]
        pairs=[]
        for (u,i,I),(v,j,J) in combinations(valid,2):
            if len((I|J|{dist(u,v)})-chords)<=2:
                assert i=='centre' or j=='centre'
                pairs.append(j if i=='centre' else i)
        result.append(sorted(pairs))
    assert result==[[(1,-5),(1,-3),(1,-1)],[],[(3,-3),(3,-1),(3,5)],[],
                    [(5,-5),(5,-1),(5,3)],[]]
    return result


if __name__ == '__main__':
    for mixed in (False,True):
        print('pentagon axes',mixed,'(all branches, modular eliminations)',
              check_pentagons(mixed), flush=True)
    for m in range(10,18):
        print('regular polygon',m,'admissible added pairs',check_reg_polygon(m),flush=True)
