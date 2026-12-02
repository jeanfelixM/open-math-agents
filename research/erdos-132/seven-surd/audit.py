"""Independent certificate using one horizontal and one nonhorizontal chord."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product


def k(a,b=0): return F(a),F(b)
def add(x,y): return x[0]+y[0],x[1]+y[1]
def sub(x,y): return x[0]-y[0],x[1]-y[1]
def scale(x,c): return x[0]*c,x[1]*c
def mul(x,y): return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def div(x,y):
    a,b=y
    return scale(mul(x,(a,-b)),1/(a*a-3*b*b))
def sq(x): return mul(x,x)
def norm(p): return add(sq(p[0]),sq(p[1]))
def dist(p,q): return add(sq(sub(p[0],q[0])),sq(sub(p[1],q[1])))


def main():
    zero=k(0); row=[k(-1),zero,k(1),k(0,1)]
    core=[(a,zero) for a in row]+[(zero,k(1)),(zero,k(-1))]
    O={dist(p,q) for p,q in combinations(core,2)}
    assert O=={k(1),k(2),k(3),k(4),k(4,2),k(4,-2)}
    # Test the one exceptional parallel-chord case, including potential
    # y outside Q(sqrt(3)), by keeping y² formal and allowing all signs.
    exceptional=set()
    for l,m in product(O,repeat=2):
        x=scale(sub(l,m),F(1,4))
        y2=sub(m,sq(sub(x,k(1))))
        if all(add(sq(sub(x,a)),y2) in O for a in row):
            exceptional.add((x,y2))
    assert exceptional=={(zero,k(1))}
    differences={sub(l,m) for l,m in product(O,repeat=2)}
    X=set()
    for a,b in combinations(row,2):
        for delta in differences:
            X.add(div(add(delta,sub(sq(b),sq(a))),scale(sub(b,a),2)))
    pool=set()
    for a,b in combinations(core,2):
        if a[1]==b[1]: continue
        dx=scale(sub(b[0],a[0]),2)
        iy=div(k(1),scale(sub(b[1],a[1]),2))
        for delta in differences:
            r=add(delta,sub(norm(b),norm(a)))
            for x in X:
                p=x,mul(iy,sub(r,mul(dx,x)))
                if p in core: continue
                if len({dist(p,c) for c in core}-O)<=2: pool.add(p)
    points=sorted(pool)
    ids={}
    def bit(d):
        if d in O: return 0
        if d not in ids: ids[d]=len(ids)
        return 1<<ids[d]
    unary=[0]*len(points)
    for i,p in enumerate(points):
        for c in core: unary[i]|=bit(dist(p,c))
    assert len(ids)==11
    pair_support=Counter()
    for a,b in combinations(ids,2):
        palette=bit(a)|bit(b)
        total=sum(v&palette==v for v in unary)
        pair_support[total]+=1
        if total>=5: assert {a,b}=={k(2,-1),k(2,1)}
    assert pair_support=={0:17,1:9,2:21,3:3,4:4,6:1}
    pairs=[[bit(dist(p,q)) for p in points] for q in points]
    accepted={0:0}
    sizes=Counter({0:1})
    for mask in range(1,1<<len(points)):
        base=mask&(mask-1)
        if base not in accepted: continue
        i=(mask^base).bit_length()-1
        labels=accepted[base]|unary[i]; left=base
        while left and labels.bit_count()<=2:
            b=left&-left
            labels|=pairs[i][b.bit_length()-1]
            left-=b
        if labels.bit_count()<=2:
            accepted[mask]=labels
            sizes[mask.bit_count()]+=1
    print("horizontal x options",len(X),"eligible sites",len(points),"all compatible subset sizes",sorted(sizes.items()))
    assert len(points)==19 and max(sizes)==6 and sizes[6]==1
    win=next(m for m in accepted if m.bit_count()==6)
    extra={p for i,p in enumerate(points) if win&(1<<i)}
    u=k(F(-1,2),F(1,2));v=k(F(1,2),F(1,2))
    expected={(x,scale(y,sgn)) for x,y in ((u,u),(v,v),(k(0,F(1,2)),k(F(1,2)))) for sgn in (-1,1)}
    assert extra==expected
    S=core+sorted(extra)
    colors=Counter(dist(a,b) for a,b in combinations(S,2))
    print("squared labels and counts",sorted(colors.items()),"rare",sum(v<=12 for v in colors.values()))
    # All circles and all lines that can contain at least three sites.
    max_circle=max_line=0
    for a,b,c in combinations(S,3):
        dx=sub(b[0],a[0]);dy=sub(b[1],a[1]);ex=sub(c[0],a[0]);ey=sub(c[1],a[1])
        det=sub(mul(dx,ey),mul(ex,dy))
        if det==zero:
            size=sum(mul(sub(p[0],a[0]),dy)==mul(sub(p[1],a[1]),dx) for p in S)
            max_line=max(max_line,size)
            continue
        l=sub(norm(b),norm(a));m=sub(norm(c),norm(a))
        centre=div(sub(mul(l,ey),mul(m,dy)),scale(det,2)),div(sub(mul(dx,m),mul(ex,l)),scale(det,2))
        r=dist(centre,a)
        max_circle=max(max_circle,sum(dist(centre,p)==r for p in S))
    print("maximum collinear / concyclic",max_line,max_circle)
    assert (max_line,max_circle)==(4,6)
    assert colors=={k(1):15,k(2,-1):6,k(2):18,k(2,1):6,
                   k(3):3,k(4,-2):6,k(4):6,k(4,2):6}


if __name__=="__main__": main()
