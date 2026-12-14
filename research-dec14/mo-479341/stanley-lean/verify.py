"""Run in the pinned Mathlib environment, with or without the site statement."""
from pathlib import Path
import argparse, hashlib, os, shutil, subprocess, tempfile
base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--statement", type=Path, help="original statements/mo-479341.lean")
parser.add_argument("--fresh", action="store_true", help="also replay the entire Mathlib import graph")
args=parser.parse_args()
with tempfile.TemporaryDirectory(prefix="schur-meander-") as t:
    temp=Path(t)
    env=os.environ.copy()
    env['LEAN_PATH']=str(temp)+os.pathsep+os.pathsep.join(str(Path(p).resolve()) for p in env.get('LEAN_PATH','').split(os.pathsep) if p)
    def run(*cmd):
        print("+",*cmd,flush=True)
        subprocess.run(cmd,cwd=temp,env=env,check=True)
    def build(module, source):
        data=source.encode()
        print(module,"sha256",hashlib.sha256(data).hexdigest(),flush=True)
        (temp/(module+".lean")).write_bytes(data)
        run('lean','-j2','-o',module+'.olean',module+'.lean')
    run("lean","--version")
    build("ClassicalTheory",(base/"ClassicalTheory.lean").read_text())
    run("leanchecker","--verbose","ClassicalTheory")
    for mode in (["original"] if args.statement else [])+["standalone"]:
        print(mode,flush=True)
        if mode=="original":
            raw=args.statement.read_bytes()
            digest=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()
            if digest!="72e9d2b9b3cc04d1dd96229e30c850d22247e73a":
                raise ValueError(f"Different upstream statement {digest}")
            print("Source statement Git blob",digest,flush=True)
            (temp/'OMAStatements').mkdir()
            build("OMAStatements/S_mo_479341",raw.decode())
            defs='OMAStatements.S_mo_479341'
        else:
            build("SiteDefs",(base/"SiteDefs.lean").read_text())
            defs='SiteDefs'
        source=(base/'MeanderSchur.lean').read_text()
        build("MeanderSchur",source.replace("import SiteDefs","import "+defs))
        build("Extensions",(base/"Extensions.lean").read_text())
        audit=(base/"Replay.lean").read_text()
        if mode=="original":
            audit+="\n-- Inspect the complete source target without using it.\n#check @OMA.S_mo_479341.main\n"
        (temp/'Replay.lean').write_text(audit)
        run('lean','-j2','Replay.lean')
        run('leanchecker','--verbose','MeanderSchur')
        run('leanchecker','--verbose','Extensions')
    if args.fresh:
        run('leanchecker','--fresh','--verbose','Extensions')
    print('All requested checks passed.',flush=True)
