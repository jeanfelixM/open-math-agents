"""Coarser second-axis projection using the rectangle's two required triple orbits."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations, product
from pathlib import Path
import ast
import json
import sys
from sympy import sympify
from curves import families, R, z, w
from projection import build, records, factors, primitive, project_intersection, unit_factors

representatives=((0,4,5),(2,3,4))


def cover():
    permutations=[{2*i+j:2*(2-i if s else i)+(1-j if t else j)
                   for i in range(3) for j in range(2)}
                  for s,t in product((False,True),repeat=2)]
    triples={frozenset(p[k] for k in tri) for p in permutations for tri in representatives}
    assert len(triples)==8
    assert all(any(t<=set(h) for t in triples) for h in combinations(range(6),4))


def seed_block(tri,idx):
    original=families[2]
    families[2]=[(j,i,s) for i,j,s in original]
    try:
        _,_,_,_,_,taboo=build(2,True)
        out=set()
        selected={(tri,(idx,b,c)) for b,c in product(range(7),repeat=2)}
        for seed,F,gates,bad,_,_ in records(2,True,selected):
            initial=[F] if F else gates[0]
            for q in {q for f in initial for q in factors(primitive(f))}-taboo:
                if any(not f%q for f in bad):continue
                if q.degree(z)==0:out.update(str(h) for h in unit_factors(q.drop(z)))
                else:
                    h=project_intersection(q,gates)
                    if h is not None:out.update(map(str,h))
        return out
    finally:families[2]=original


def crossings(path,partition,total):
    rows=ast.literal_eval(Path(path).read_text(encoding="utf-8-sig").split("components 2 ",1)[1])
    polys=[R.from_expr(sympify(name)) for name,count in rows]
    assert len(polys)==112
    out={str(h) for q in polys if q.degree(z)==0 for h in unit_factors(q.drop(z))}
    pairs=list(combinations([q for q in polys if q.degree(z)>0],2))
    for p,q in pairs[partition::total]:
        h=p.resultant(q)
        assert h
        out.update(map(str,unit_factors(h)))
    return out


def main(output,workers):
    cover()
    out=set()
    with ProcessPoolExecutor(workers) as pool:
        jobs={pool.submit(seed_block,t,i):("seed",t,i) for t in representatives for i in range(7)}
        for i in range(8):
            path=str(Path(__file__).with_name("catalog-2.txt"))
            jobs[pool.submit(crossings,path,i,8)]=("cross",i)
        for job in as_completed(jobs):
            v=job.result(); out.update(v)
            print("orbit projection block",jobs[job],len(v),"union",len(out),flush=True)
    with Path(output).open("x",encoding="utf-8") as file:
        json.dump({"row":2,"axis":"w","critical":{h:[] for h in sorted(out)}},
                  file,separators=(",",":"))
    print("orbit w projection complete",len(out),flush=True)


if __name__=="__main__":main(sys.argv[1],int(sys.argv[2]))
