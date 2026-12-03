"""Use the division-free integer filter on two complete coordinate lists."""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import runpy
import subprocess
import sys

local=Path(__file__).parent
angles=runpy.run_path(str(local/"grid-angles.py"),run_name="angles")
roots,S,sqrt,sub,C=[angles[n] for n in ("roots","S","sqrt","sub","C")]
fine=runpy.run_path(str(local/"antipodal-boxes.py"),run_name="fine")
sq=fine["sq"]
D=2**44


def near(v):
    a,b=v
    c=((a+b)*D+S)//(2*S)
    assert max(abs(a*D-c*S),abs(b*D-c*S))<=S
    return c


def axis(path):
    d=json.loads(Path(path).read_text(encoding="utf-8"))
    assert d["row"]==2
    if "isolated_cosines" in d:
        assert d["scale"]==S
        values=[(tuple(b),tuple(k)) for b,k in d["isolated_cosines"]]
    else:
        values=[(b,k) for b,k in roots(d["critical"]) if b not in (C(-1),C(1))]
    return d["axis"],values


def main(z_path,w_path,inp,output=None,workers=1):
    axes=[axis(path) for path in (z_path,w_path)]
    assert [a for a,_ in axes]==["z","w"]
    phase=[v for _,v in axes]
    with open(inp,"x",encoding="ascii") as file:
        print(len(phase[0]),len(phase[1]),file=file)
        for rows in phase:
            for b,_ in rows: print(near(b),near(sqrt(sub(C(1),sq(b)))),file=file)
    workers=int(workers)
    def batch(i):
        bounds=[str(i*len(phase[0])//workers),str((i+1)*len(phase[0])//workers)]
        run=subprocess.run([str((local/"grid-filter.exe").resolve()),str(inp),*bounds],
                           capture_output=True,text=True,check=True)
        return [tuple(map(int,s.split())) for s in run.stdout.splitlines()]
    with ThreadPoolExecutor(workers) as pool:
        shapes=[p for block in pool.map(batch,range(workers)) for p in block]
    print("two-axis norm sieve",len(phase[0]),len(phase[1]),"remaining",len(shapes),flush=True)
    data={"scale":S,"A":phase[0],"B":phase[1],"shapes":shapes}
    if output:
        with open(output,"x",encoding="utf-8") as file:json.dump(data,file,separators=(",",":"))
    return data


if __name__=="__main__":
    if sys.argv[1]=="--axis":
        name,values=axis(sys.argv[2])
        with open(sys.argv[3],"x",encoding="utf-8") as file:
            json.dump({"row":2,"axis":name,"scale":S,"isolated_cosines":values},file,separators=(",",":"))
        print("certified axis",name,len(values),flush=True)
    else:main(*sys.argv[1:])
