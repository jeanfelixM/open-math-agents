"""Use three same-layer anchors and independently assigned seed blocks."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
import sys
from pathlib import Path
from fibers import read_poly,solve
from projection import project


def block(n,idx):
    points,curves=project(n,True,True,True,idx)
    return {str(h):v for h,v in points.items()}, {str(q):v for q,v in curves.items()}


def main(n,workers):
    points=defaultdict(set);curves=defaultdict(set)
    with ProcessPoolExecutor(workers) as pool:
        tasks={pool.submit(block,n,i):i for i in range(8)}
        for task in as_completed(tasks):
            pp,cc=task.result()
            for h,seeds in pp.items():points[h]|=seeds
            for q,seeds in cc.items():curves[q]|=seeds
            print("finished seed block",n,tasks[task],len(pp),len(cc),flush=True)
    universal=set().union(*curves.values()) if curves else set()
    freq=Counter(len(seeds|universal) for seeds in points.values())
    critical={h:seeds|universal for h,seeds in points.items() if len(seeds|universal)>=10}
    print("full projection",n,"universal",len(universal),"frequencies",sorted(freq.items()),
          "critical",len(critical),flush=True)
    assert len(universal)<10
    with ProcessPoolExecutor(workers) as pool:
        jobs={pool.submit(solve,n,True,read_poly(h),seeds,True):h for h,seeds in critical.items()}
        for job in as_completed(jobs):
            size=job.result()
            print("aligned fiber",n,jobs[job],size,flush=True)
            assert size<10


if __name__=="__main__": main(int(sys.argv[1]),int(sys.argv[2]))
