"""Intersect three projected phase lists for the three-by-two circular grid."""
from bisect import bisect_left, bisect_right
from functools import cache
from pathlib import Path
import json
import runpy
import sys
from sympy import Poly, Rational, symbols, QQ
from fibers import read_poly

ar=runpy.run_path(str(Path(__file__).with_name("angle-sieve.py")),run_name="angles")
S,add,sub,neg,mul,sqrt,C,disjoint=[ar[k] for k in
    ("S","add","sub","neg","mul","sqrt","constant","disjoint")]
X,Y=symbols("X Y")


@cache
def isolations(name):
    p=Poly(name,X,domain=QQ)
    roots=p.intervals(eps=Rational(1,16*S),inf=-1,sup=1)
    return tuple((int((lo*S).floor()),int((hi*S).ceiling())) for (lo,hi),m in roots)


def roots(names):
    vals={}
    for name in names:
        h=read_poly(name)
        if h.degree()==1:
            h=h.monic()
            r=-h.nth(0)
            assert abs(r)==1
            vals[C(int(r))]=(str(X-r),0)
            continue
        n=h.degree()//2
        assert h.degree()==2*n
        v=[2,2*X]
        for i in range(2,n+1): v.append((2*X*v[-1]-v[-2]).expand())
        f=Poly(h.nth(n)+sum(h.nth(n+j)*v[j] for j in range(1,n+1)),X,domain=QQ).monic()
        name=str(f.as_expr())
        for idx,box in enumerate(isolations(name)):
            if box[1]<-S or box[0]>S: continue
            assert box not in vals or vals[box]==(name,idx)
            vals[box]=(name,idx)
    intervals=sorted(vals)
    assert all(x[1]<y[0] for x,y in zip(intervals,intervals[1:]))
    return [(v,vals[v]) for v in intervals]


def main(paths,output=None):
    data=[]
    for path in paths:
        with open(path,encoding="utf-8") as file: data.append(json.load(file))
    assert [(d["row"],d["axis"]) for d in data]==[(2,"z"),(2,"w"),(2,"zw")]
    A,B,D=[roots(d["critical"]) for d in data]
    d0=[b[0] for b,_ in D];d1=[b[1] for b,_ in D]
    def hit(e): return bisect_left(d1,e[0])<bisect_right(d0,e[1])
    def positive_sine(t): return sqrt(sub(C(1),mul(t,t)))
    pred=[(d,positive_sine(d)) for d,_ in B]
    shapes=[]
    for i,(a,_) in enumerate(A):
        if a==C(-1) or a==C(1):continue
        s=positive_sine(a)
        for j,(b,t) in enumerate(pred):
            if b==C(-1) or b==C(1): continue
            cd=mul(a,b);st=mul(s,t)
            if hit(sub(cd,st)) and hit(add(cd,st)): shapes.append((i,j))
    print("grid critical cosine counts",len(A),len(B),len(D),"paired shapes",len(shapes),flush=True)
    result={"scale":S,"A":A,"B":B,"shapes":shapes}
    if output:
        with open(output,"x",encoding="utf-8") as file: json.dump(result,file,separators=(",",":"))
    return result


if __name__=="__main__":
    main(sys.argv[1:4],sys.argv[4] if len(sys.argv)>4 else None)
