"""Verify the finite grid-angle candidates by exact identities and pin boxes."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import combinations, product
from pathlib import Path
import json
import runpy
import subprocess
import sys
from sympy import Poly, QQ, chebyshevt, resultant
from curves import families, masks

local=Path(__file__).parent
angles=runpy.run_path(str(local/"grid-angles.py"),run_name="grid_angles")
rect=runpy.run_path(str(local/"antipodal-boxes.py"),run_name="boxes")
S,X,Y,roots=[angles[k] for k in ("S","X","Y","isolations")]
add,sub,neg,mul,sqrt,C,disjoint,inv,scale,sq,norm,dist,hull,overlaps_old=[
    rect[k] for k in ("add","sub","neg","mul","sqrt","C","disjoint","inv",
                     "scale","sq","norm","dist","hull","overlaps_old")]
sites=[(i,j) for i in range(3) for j in range(2)]
labels=[(1,0),(2,0),(0,1),(1,1),(-1,1),(2,1),(-2,1)]
triangles=masks(families[2],7)


@cache
def image(name,n):
    if n==0: return str(X-1)
    if n==1: return name
    f=Poly(name,X,domain=QQ)
    p=Poly(resultant(f.as_expr(),Y-chebyshevt(n,X),X),Y,domain=QQ).sqf_part().monic()
    return str(p.as_expr().subs(Y,X))


def cmul(a,b): return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def minus(e,f): return e[0]-f[0],e[1]-f[1]
def plus(e,f): return e[0]+f[0],e[1]+f[1]
def negative(e): return -e[0],-e[1]
def half(a): return a[0]//2,-(-a[1]//2)


def clique(mask,adj,size):
    if size==1:return bool(mask)
    while mask.bit_count()>=size:
        bit=mask&-mask
        mask^=bit
        if clique(mask&adj[bit.bit_length()-1],adj,size-1):return True
    return False


def ten_compatible(groups,old):
    forced={}
    for i,p in enumerate(groups):
        for j,q in enumerate(groups[:i]):
            d=dist(p[:2],q[:2])
            if not overlaps_old(d,old):forced[i,j]=d
    ends={0,*(t[0] for _,_,t in groups if t is not None),
          *(t[0] for t in forced.values())}
    for value in ends:
        mask=sum(1<<j for j,(_,_,v) in enumerate(groups) if v is None or v[0]<=value<=v[1])
        if mask.bit_count()<10:continue
        adj=[mask&~(1<<j) for j in range(len(groups))]
        for (i,j),v in forced.items():
            if not v[0]<=value<=v[1]:
                adj[i]&=~(1<<j);adj[j]&=~(1<<i)
        if clique(mask,adj,10):return True
    return False


class Phase:
    def __init__(self,row):
        bound,key=row
        self.b=tuple(bound); self.name=key[0]
        self.base=self.b,sqrt(sub(C(1),sq(self.b)))
        self.powers={0:(C(1),C(0)),1:self.base}
        self.keys={}

    def power(self,n):
        if n not in self.powers:
            if n<0:
                x,y=self.power(-n);out=x,neg(y)
            else: out=cmul(self.power(n-1),self.base)
            self.powers[n]=out
        return self.powers[n]

    def key(self,n):
        if n not in self.keys:
            real,imag=self.power(n)
            pname=image(self.name,abs(n))
            ids=[j for j,v in enumerate(roots(pname)) if not disjoint(v,real)]
            assert len(ids)==1,(pname,real,ids)
            sign=1 if imag[0]>0 else -1 if imag[1]<0 else 0
            if not sign: assert pname in (str(X+1),str(X-1))
            self.keys[n]=(pname,ids[0],sign)
        return self.keys[n]


def check(A,B,selected=None):
    def unit(e):return cmul(A.power(e[0]),B.power(e[1]))
    def isone(e):
        if e==(0,0):return True
        a,b=A.power(e[0]),B.power(-e[1])
        if disjoint(a[0],b[0]) or disjoint(a[1],b[1]):return False
        return A.key(e[0])==B.key(-e[1])
    def samechord(e,f):return isone(minus(e,f)) or isone(plus(e,f))
    anchors=[unit(e) for e in sites]
    old=[sub(C(2),scale(unit(e)[0],2)) for e in labels]
    # A true degeneracy can be discarded only after an exact monomial test.
    for j,d in enumerate(old):
        if d[0]<=0 and isone(labels[j]):return "degenerate",0
        for k in range(j):
            if not disjoint(d,old[k]) and samechord(labels[j],labels[k]):
                return "degenerate",0
    lengths=sorted(sqrt(e) for e in old)
    sep=min(lengths[0][0]//2,min(y[0]-x[1] for x,y in zip(lengths,lengths[1:])))
    assert sep>10**3,("insufficient precision for separation",old)
    groups=[]
    for tri_index,tri in enumerate(triangles):
        i,j,h=tri
        u=tuple(sub(x,y) for x,y in zip(anchors[i],anchors[j]))
        v=tuple(sub(x,y) for x,y in zip(anchors[i],anchors[h]))
        det=sub(mul(u[0],v[1]),mul(v[0],u[1]))
        d=inv(det)
        hits=product(range(7),repeat=3) if selected is None else selected[tri_index]
        for ia,ib,ic in hits:
            if ia==ib==ic:continue
            a,b,c=old[ia],old[ib],old[ic]
            e,f=half(sub(b,a)),half(sub(c,a))
            x=mul(sub(mul(e,v[1]),mul(f,u[1])),d)
            y=mul(sub(mul(u[0],f),mul(v[0],e)),d)
            p=x,y
            if disjoint(dist(p,anchors[i]),a):continue
            if not disjoint(norm(p),C(1)):
                # Every circular candidate at squared label ia from site i
                # has one of these two exact Laurent phases.
                if any(samechord(minus(q,sites[j]),labels[ib]) and
                       samechord(minus(q,sites[h]),labels[ic])
                       for q in (plus(sites[i],labels[ia]),minus(sites[i],labels[ia]))):
                    continue
            seen=[dist(p,q) for q in anchors]
            new=[t for t in seen if not overlaps_old(t,old)]
            extra=(max(t[0] for t in new),min(t[1] for t in new)) if new else None
            if extra is not None and extra[0]>extra[1]:continue
            for idx,(px,py,rule) in enumerate(groups):
                xx,yy=hull(x,px),hull(y,py)
                if 2*max(xx[1]-xx[0],yy[1]-yy[0])<sep:
                    groups[idx]=xx,yy,None if rule is None or extra is None else hull(rule,extra)
                    break
            else:groups.append((x,y,extra))
    if len(groups)>=10 and not ten_compatible(groups,old):
        return "incompatible",len(groups)
    return "full",len(groups)


def partition(path,remainder,count,integers=None,stem=None):
    with open(path,encoding="utf-8") as file:data=json.load(file)
    assert data["scale"]==S
    A=[Phase(x) for x in data["A"]];B=[Phase(x) for x in data["B"]]
    freq=Counter();exceptions=[]
    shapes=data["shapes"][remainder::count]
    if integers:
        expected=[(0,1,2),(1,3,5),(2,3,4),(0,4,5),(0,1,3),(0,2,3),(2,4,5)]
        assert triangles==expected
        jobfile=f"{stem}-{remainder}.txt"
        with open(jobfile,"x",encoding="ascii") as handle:
            for i,j in shapes:print(i,j,file=handle)
        run=subprocess.run([str((local/"grid-filter.exe").resolve()),integers,jobfile],
                           capture_output=True,text=True,check=True)
        lines=run.stdout.splitlines()
        assert len(lines)==len(shapes)
    for i,(a,b) in enumerate(shapes):
        selected=None
        if integers:
            aa,bb,*seeds=map(int,lines[i].split());assert (aa,bb)==(a,b)
            selected=[[] for _ in triangles]
            for index in seeds:
                tri,r=divmod(index,343);u,r=divmod(r,49);v,h=divmod(r,7)
                selected[tri].append((u,v,h))
        case,n=check(A[a],B[b],selected)
        freq[case,n]+=1
        if n>=10 and case!="incompatible":exceptions.append((a,b,n))
        if i and i%1000==0:print("grid partition",remainder,"shapes",i,flush=True)
    return freq,exceptions


def main(path,count,integers=None,stem=None):
    freq=Counter();exceptions=[]
    if count==1: results=[partition(path,0,1,integers,stem)]
    else:
        with ProcessPoolExecutor(count) as pool:
            results=[t.result() for t in [pool.submit(partition,path,j,count,integers,stem) for j in range(count)]]
    for f,e in results:
        freq.update(f); exceptions.extend(e)
    print("grid outcome",sorted(freq.items()),"unresolved",exceptions,flush=True)
    assert not exceptions
    return exceptions


if __name__=="__main__":main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 1,
                             *(sys.argv[3:]))
