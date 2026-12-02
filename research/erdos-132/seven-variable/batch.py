"""Replay selected families in independent workers, retaining exact summaries."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
script=sys.argv[1]
workers=int(sys.argv[2])
indices=list(map(int,sys.argv[3:]))
def run(n):
    log=root/f"{Path(script).stem}-{n}.txt"
    with log.open("w",encoding="utf-8") as fh:
        p=subprocess.run([sys.executable,"-B",str(root/script),str(n)],stdout=fh,stderr=subprocess.STDOUT)
    print(n,p.returncode,log.read_text().splitlines()[-1],flush=True)
    return p.returncode
with ThreadPoolExecutor(max_workers=workers) as pool:
    codes=list(pool.map(run,indices))
raise SystemExit(any(codes))
