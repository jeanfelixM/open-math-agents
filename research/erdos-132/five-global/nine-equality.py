"""Lift modular equality cases and verify all real distances exactly."""

from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations
from pathlib import Path
from sympy import QQ
from sympy.polys.rings import ring


spec=spec_from_file_location('reg',Path(__file__).with_name('nine-regular.py'))
reg=module_from_spec(spec)
spec.loader.exec_module(reg)


def verify(m):
    p,g=reg.model(m)
    nonsquare=next(d for d in range(2,p) if pow(d,(p-1)//2,p)==p-1)
    # Encode a+bT, T^2=nonsquare, as a+p*b using residues in [0,p).
    def scalar(a,s):
        return (a%p*s)%p+p*((a//p*s)%p)
    def add(a,b):
        return (a%p+b%p)%p+p*((a//p+b//p)%p)
    def sub(a,b):
        return (a%p-b%p)%p+p*((a//p-b//p)%p)
    def mul(a,b):
        return (a%p*(b%p)+nonsquare*(a//p)*(b//p))%p+p*((a%p*(b//p)+a//p*(b%p))%p)
    def dist(a,b): return mul(sub(a[0],b[0]),sub(a[1],b[1]))
    square_root={i*i%p:i for i in range((p+1)//2)}
    square_root.update({i*i*nonsquare%p:p*i for i in range(1,(p+1)//2)})
    assert len(square_root)==p
    phase=[pow(g,i,p) for i in range(2*m)]
    base=[(phase[2*i],phase[-2*i]) for i in range(m)]
    old={dist(base[0],v) for v in base[1:]}
    cap=8-len(old)
    K=QQ.cyclotomic_field(2*m)
    q=K.unit
    turns=[q**j for j in range(2*m)]
    c=[turns[i]+turns[-i] for i in range(2*m)]
    old_exact={2-c[2*j] for j in range(1,m)}
    true_radii={0:K.zero}
    R,x=ring('x',K)
    for v in set(c):
        for label in old_exact:
            for f,_ in (x**2-v*x+1-label).factor_list()[1]:
                if f.degree()!=1: continue
                r=-f[(0,)]/f.LC if (0,) in f else K.zero
                code=reg.eval_coefficient(r,p,g)
                assert code not in true_radii or true_radii[code]==r
                true_radii[code]=r
    # For a nonagon orient each axis toward its unique polygon vertex.
    axes=list(range(0,2*m,2)) if m%2 else list(range(m))
    pins={(0,0):(0,0)}
    for a in axes:
        for v in {(phase[(2*i-a)%(2*m)]+phase[(a-2*i)%(2*m)])%p for i in range(m)}:
            for h in old:
                w=square_root[(v*v-4*(1-h))%p]
                for t in (w,scalar(w,-1)):
                    r=scalar(add(v,t),pow(2,-1,p))
                    if r in (0,1,p-1): continue
                    pins[(scalar(r,phase[a]),scalar(r,phase[-a]))]=(a,r)
    losses={min(tuple(sorted((s*i+b)%m for i in lost))
                for s in (-1,1) for b in range(m)) for lost in combinations(range(m),m-9)}
    all_shapes=[]
    for lost in sorted(losses):
        core=[a for i,a in enumerate(base) if i not in lost]
        extra={w:frozenset(dist(w,v) for v in core)-old for w in pins}
        eligible=[w for w in pins if len(extra[w])<=cap]
        triples=set()
        for idx,u in enumerate(eligible):
            eligible_part=[]
            for v in eligible[idx+1:]:
                both=(extra[u]|extra[v]|{dist(u,v)})-old
                if len(both)<=cap:
                    eligible_part.append((v,both))
            for (v,A),(w,B) in combinations(eligible_part,2):
                if len((A|B|{dist(v,w)})-old)<=cap:
                    triples.add(tuple(sorted((u,v,w))))
        sym=[(s,b) for s in (-1,1) for b in range(m) if {(s*i+b)%m for i in lost}==set(lost)]
        def transformed(point,s,b):
            x,y=point if s==1 else (point[1],point[0])
            return scalar(x,phase[2*b]),scalar(y,phase[-2*b])
        def orbit(triple):
            return {tuple(sorted(transformed(w,s,b) for w in triple)) for s,b in sym}
        reps={min(orbit(t)) for t in triples}
        assert set().union(*(orbit(t) for t in reps))==triples
        if not reps: continue
        core_exact=[(turns[2*i],turns[-2*i]) for i in range(m) if i not in lost]
        def exact_distance(a,b): return (a[0]-b[0])*(a[1]-b[1])
        for t in reps:
            # Use canonical coordinates by angular index, after lifting radii.
            terms=[]
            for tri in orbit(t):
                data=tuple(sorted(pins[w] for w in tri))
                terms.append(data)
            data=min(terms)
            real=core_exact.copy()
            for a,r in data:
                assert r in true_radii,(m,lost,data,'extension scalar',r)
                rr=true_radii[r]
                real.append((rr*turns[a],rr*turns[-a]))
            lengths={exact_distance(v,w) for v,w in combinations(real,2)}
            assert K.zero not in lengths and len(lengths)==8
            all_shapes.append((lost,data))
        print('M, holes, modular triples, orbit count:',m,lost,len(triples),len(reps),flush=True)
    expected=set()
    if m==9:
        # A triple (i,j,k) means r times those vertices of the full nonagon.
        A,B,C,D=(0,1,2),(0,1,5),(0,2,4),(0,3,6)
        a,b,d=c[1],-c[2],-c[4]
        for r,triangles in ((a,[A,B,D]),(b,[A,C,D]),(d,[B,C,D]),
                            (-1-a,[A]),(-1-b,[C]),(-1-d,[B])):
            code=reg.eval_coefficient(r,p,g)
            assert true_radii[code]==r
            for triangle in triangles:
                expected.add(((),tuple((2*j,code) for j in triangle)))
    if m==12:
        A,B,C=c[1],c[3],c[5]
        for lost,data in [((0,1,2),((1,-A),(3,-A))),
                          ((0,2,7),((7,C),(9,-C))),
                          ((0,3,6),((3,-B),(9,-B)))]:
            row=[(0,0)]
            for i,r in data:
                code=reg.eval_coefficient(r,p,g)
                assert true_radii[code]==r
                row.append((i,code))
            expected.add((lost,tuple(row)))
    assert set(all_shapes)==expected and len(all_shapes)==len(expected)
    print('Order',m,'verified real similarity classes:',len(all_shapes),flush=True)


if __name__=='__main__':
    for m in (9,10,12):
        verify(m)
