"""Run in the pinned Mathlib environment, with or without the site statement."""
from pathlib import Path
import argparse, hashlib, os, shutil, subprocess, tempfile
base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--statement", type=Path, help="original statements/mo-511452.lean")
parser.add_argument("--fresh", action="store_true", help="also replay the entire Mathlib import graph")
args=parser.parse_args()
with tempfile.TemporaryDirectory(prefix="cantor-corridors-") as t:
    temp=Path(t)
    env=os.environ.copy()
    env['LEAN_PATH']=str(temp)+os.pathsep+os.pathsep.join(str(Path(p).resolve()) for p in env.get('LEAN_PATH','').split(os.pathsep) if p)
    def run(*cmd):
        print("+",*cmd,flush=True)
        subprocess.run(cmd,cwd=temp,env=env,check=True)
    run("lean","--version")
    audit=(base/"Replay.lean").read_text()
    for module in (["OMACheck"] if args.statement else [])+["Corridors"]:
        if module=="OMACheck":
            raw=args.statement.read_bytes()
            digest=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()
            if digest!="b86d0cdc102fe47537df84e5dd151bf69484e522":
                raise ValueError(f"Different upstream statement {digest}")
            print("Source statement Git blob",digest,flush=True)
            (temp/'OMAStatements').mkdir()
            (temp/'OMAStatements/S_mo_511452.lean').write_bytes(raw)
            run('lean','-j2','-o','OMAStatements/S_mo_511452.olean','OMAStatements/S_mo_511452.lean')
            source=base/'proofs/mo-511452.lean'
        else:
            source=base/'Corridors.lean'
        print(module,"sha256",hashlib.sha256(source.read_bytes()).hexdigest(),flush=True)
        shutil.copyfile(source,temp/(module+'.lean'))
        (temp/'Replay.lean').write_text(audit.replace("import Corridors","import "+module))
        run('lean','-j2','-o',module+'.olean',module+'.lean')
        run('lean','-j2','Replay.lean')
        run('leanchecker','--verbose',module)
    if args.fresh:
        run('leanchecker','--fresh','--verbose','Corridors')
    print('All requested checks passed.',flush=True)
