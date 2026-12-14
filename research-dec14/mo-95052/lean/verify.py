"""Replay the conditional chord results, with an optional pinned Left to Solve statement."""
from pathlib import Path
import argparse, hashlib, os, subprocess, tempfile
base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--statement", type=Path, help="original statements/mo-95052.lean at d13d166")
parser.add_argument("--fresh", action="store_true", help="also replay the entire Mathlib import graph")
args=parser.parse_args()
with tempfile.TemporaryDirectory(prefix="chord-replay-") as t:
    temp=Path(t)
    env=os.environ.copy()
    env['LEAN_PATH']=str(temp)+os.pathsep+os.pathsep.join(str(Path(p).resolve()) for p in env.get('LEAN_PATH','').split(os.pathsep) if p)
    def run(*cmd):
        print("+",*cmd,flush=True)
        subprocess.run(cmd,cwd=temp,env=env,check=True)
    run("lean","--version")
    for mode in ['standalone'] + (['source'] if args.statement else []):
        print("Checking",mode,flush=True)
        q=(base/"Question.lean").read_text()
        body=(base/"Chord.lean").read_text()
        if mode=='source':
            raw=args.statement.read_bytes()
            digest=hashlib.sha256(raw).hexdigest()
            if digest!="f046df81bb6837db24183c269f58b04553aa4d79a24457615a0e4ee2dbf79fb9":
                raise ValueError(f"Different upstream statement {digest}")
            print("Source statement SHA256",digest,flush=True)
            q=raw.decode()
            body=body.replace("OMA.S_mo_95052.question","(type_of% @OMA.S_mo_95052.main)")
        for module, content in [('Question',q),('Chord',body),('Replay',(base/"Replay.lean").read_text())]:
            if mode=='standalone' or module!='Question':
                if any(x in content for x in ('sorry','admit','native_decide','unsafe def','\naxiom ')):
                    raise ValueError("unexpected proof command in "+module)
            print(module,"sha256",hashlib.sha256(content.encode()).hexdigest(),flush=True)
            (temp/(module+".lean")).write_text(content)
            run('lean','-j3','-o',module+'.olean',module+'.lean')
        run('leanchecker','--verbose','Chord')
        if args.fresh and mode=='standalone':
            run('leanchecker','--fresh','--verbose','Chord')
    print('All requested conditional checks passed.',flush=True)
