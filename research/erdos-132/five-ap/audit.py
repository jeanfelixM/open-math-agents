"""Independent certificate with a shifted progression, consecutive pins and direct subset checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


axis=tuple(range(5))
old=frozenset(map(Q,(1,4,9,16)))


def interpolated(a,b,u,v,j):
    # f(j)-j^2 is affine in the anchor coordinate j.
    return Q((b-j)*(u-a*a)+(j-a)*(v-b*b),b-a)+j*j


def full_from_lines():
    templates=set()
    for j in axis:
        k=j+1 if j<4 else j-1
        for u in old:
            vals=[(interpolated(j,k,u,0,i),interpolated(j,k,u,1,i)) for i in axis if i!=j]
            templates.add(tuple(sorted(vals+[(z,z) for z in old])))
    for twice_x in {i+j for i,j in combinations(axis,2)}:
        constants={i*i-i*twice_x for i in axis}
        if len(constants)==4:
            templates.add(tuple(sorted([(Q(z),Q(z+1)) for z in constants]+[(z,z) for z in old])))
    palettes=set();max_generic=0
    for vals in templates:
        roots=set();unconditional=0
        for a,b in product(vals,repeat=2):
            # Use distances to anchors 0 and 1, expressed by evaluations at t=0,1.
            if a[0]==a[1] and b[0]==b[1] and a[0]==((a[0]-b[0]+1)/2)**2:
                continue
            needed=[]
            for j in (2,3,4):
                f=tuple(interpolated(0,1,a[k],b[k],j) for k in (0,1))
                if f in vals:continue
                row=set()
                for g in vals:
                    s=(f[1]-g[1])-(f[0]-g[0])
                    if s:row.add((g[0]-f[0])/s)
                needed.append(row)
            if needed:roots.update(set.intersection(*needed))
            else:unconditional+=1
        assert unconditional<6
        max_generic=max(max_generic,2*unconditional)
        for t in roots:
            s=frozenset(a+t*(b-a) for a,b in vals)
            if len(s)==8 and all(x>0 for x in s):palettes.add(s)
    return palettes,max_generic


def points_on_seed_lines():
    # Unknowns x and W=x^2+y^2. The line equation is ax+bW=c.
    lines={(-2*j,1,d-j*j) for j,d in product(axis,old)}
    lines|={(2,0,i+j) for i,j in combinations(axis,2)}
    points={}
    for (a,b,c),(d,e,f) in combinations(lines,2):
        det=a*e-b*d
        if not det:continue
        x=Q(c*e-b*f,det);W=Q(a*f-c*d,det)
        new=frozenset(W+j*j-2*x*j for j in axis)-old
        if W>x*x and len(new)<=3:points[x,W]=new
    assert len(points)==103 and all(len(e)>=2 for e in points.values())
    return points


def sparse_unions():
    seeds=points_on_seed_lines();out={}
    for initial in set(seeds.values()):
        candidates=seeds.copy()
        for x,j,d in product((Q(3,2),Q(2),Q(5,2)),axis,old|initial):
            W=d-j*j+2*x*j
            extra=frozenset(W+i*i-2*x*i for i in axis)-old
            if W>x*x and len(extra)<=3 and len(initial|extra)<=4:candidates[x,W]=extra
        # Every seed uses >=2 extras. Grow unions only via strict enlargement.
        def grow(s):
            if s in seen:return
            seen.add(s)
            valids={p for p,e in candidates.items() if not e-s}
            out.setdefault(s,set()).update(valids)
            for e in candidates.values():
                if e-s and len(e|s)<=4:grow(e|s)
        seen=set();grow(initial)
    return out


def radical_number(a,b,rad):
    # a+b*sqrt(rad), canonically encode b^2*rad and the sign of b.
    rhs=b*b*rad
    u,v=isqrt(rhs.numerator),isqrt(rhs.denominator)
    if u*u==rhs.numerator and v*v==rhs.denominator:
        return a + (1 if b>0 else -1)*Q(u,v)
    # Equality of irrational values with potentially different rational offsets
    # requires equal offsets (square the equation after isolating one radical).
    return a,b>0,rhs


def edge(p,q):
    x,w,s=p;z,v,r=q
    H=w-x*x;K=v-z*z
    return radical_number((x-z)**2+H+K,-2*r*s,H*K)


def all_positions(palette):
    ans=set()
    for u,v in product(palette,repeat=2):
        x=(u-v+1)/2
        if u>x*x and all(u+i*i-2*i*x in palette for i in (2,3,4)):
            ans.add((x,u))
    return ans


def signed(points):return tuple(sorted((x,w,t) for x,w in points for t in (-1,1)))


def exact_extensions(palette,points):
    pts=signed(points)
    D={(i,j):edge(pts[i],pts[j]) for i,j in combinations(range(len(pts)),2)}
    for size in range(12,len(pts)+1):
        active=False
        for ids in combinations(range(len(pts)),size):
            new=set()
            for i,j in combinations(ids,2):
                if D[i,j] not in palette:
                    new.add(D[i,j])
                    if len(new)>8-len(palette):break
            else:
                active=True
                yield tuple(pts[i] for i in ids)
        if not active:break


def triangular_coordinates(p):
    x,w,s=p
    k=(w-x*x)*4/3
    assert k.denominator==1
    j=isqrt(k.numerator)*s
    assert j*j==k
    i=x-Q(j,2)
    assert i.denominator==1
    return int(i),j


def normalize(poly):
    forms=[]
    for p in (poly,tuple((x+y,-y) for x,y in poly)):
        for i in range(6):
            u,v=min(p)
            forms.append(tuple(sorted((x-u,y-v) for x,y in p)))
            p=tuple((-y,x+y) for x,y in p)
    return min(forms)


def six_distance_core(poly):
    n=len(poly)
    edges={}
    for i,j in combinations(range(n),2):
        x=poly[i][0]-poly[j][0];y=poly[i][1]-poly[j][1]
        edges[i,j]=x*x+x*y+y*y
    all_lengths=set(edges.values())
    for a,b in combinations(all_lengths,2):
        blocked=[0]*n
        for (i,j),d in edges.items():
            if d in (a,b):blocked[i]|=1<<j;blocked[j]|=1<<i
        def find(vertices,need):
            if need==0:return True
            while vertices.bit_count()>=need:
                bit=vertices & -vertices;vertices-=bit
                if find(vertices & ~blocked[bit.bit_length()-1],need-1):return True
            return False
        if find((1<<n)-1,11):return True
    return False


if __name__=='__main__':
    full,generic=full_from_lines();partial=sparse_unions();wins=set()
    for s,pts in partial.items():
        if len(pts)<6:continue
        if len(s)==4:full.add(s|old)
        else:wins.update(exact_extensions(s|old,pts))
    for s in full:
        pts=all_positions(s)
        if len(pts)>=6:wins.update(exact_extensions(s,pts))
    print('Independent generic pin bound:',generic)
    types=set();pop=Counter(); spectra=set()
    for ext in wins:
        poly=tuple((j,0) for j in axis)+tuple(map(triangular_coordinates,ext))
        n=len(poly);pop[n]+=1;types.add(normalize(poly))
        def norm(a,b):
            x=a[0]-b[0];y=a[1]-b[1]
            return x*x+x*y+y*y
        freq=Counter(norm(a,b) for a,b in combinations(poly,2))
        spectra.add(tuple(sorted(freq)))
        assert tuple(sorted(k for k,m in freq.items() if m<=n))==(9,12,13,16)
    print('Independently checked anchored extensions:',pop)
    print('Exact similarity types:',Counter(map(len,types)))
    print('Complete spectra:',spectra)
    previous=Counter(len(p) for p in types if six_distance_core(p))
    print('Similarity types containing an eleven-point six-distance core:',previous)
    parents={p:set() for p in types}
    for big in types:
        if len(big)<=17:continue
        for i in range(len(big)):
            small=normalize(big[:i]+big[i+1:])
            if small in parents:parents[small].add(big)
    print('Inclusion-maximal types by order:',Counter(len(p) for p,v in parents.items() if not v))
    print('Distribution of number of distinct one-site extension types:',Counter((len(p),len(v)) for p,v in parents.items()))
    print('The nonextendible 18-site representative in axial coordinates:',[p for p,v in parents.items() if len(p)==18 and not v])
    assert pop=={17:117,18:16,19:1} and spectra=={(1,3,4,7,9,12,13,16)}
