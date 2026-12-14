"""Replay all geometry theorem roots in the pinned Mathlib environment."""
from pathlib import Path
import argparse, hashlib, os, re, subprocess, tempfile
base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--statement", type=Path, help="original statements/arxiv-2605.12880.lean")
parser.add_argument("--fresh", action="store_true", help="also replay the entire Mathlib import graph")
args=parser.parse_args()
ns='OMA.S_arxiv_2605_12880'
pre=(base/'RibbonGeometry.lean').read_bytes()
clean=b'end OMA.S_arxiv_2605_12880\n'
if re.search(rb'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide)\b',pre):
    raise ValueError("unapproved token")
if args.statement:
    raw=args.statement.read_bytes()
    digest=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()
    if digest!='aec266ab9bcc2d019085eb74af61970ae50795e0':
        raise ValueError(digest)
    prefix,marker,_=raw.partition(b'/-- Schur positivity')
    if not marker or not pre.startswith(prefix+clean):
        raise ValueError('site definitions differ')
    print("Source",digest,"identical prefix",len(prefix),flush=True)
imp=(base/'Replay.lean').read_text()
public=re.findall(rb'^theorem (\S+)',pre,re.M)
for name in public:
    if imp.count(chr(96)*2+ns+'.RibbonGeometry.'+name.decode())==0:raise ValueError(name)
print("Geometry theorem count",len(public),flush=True)
with tempfile.TemporaryDirectory(prefix="ribbon-lean-") as t:
    temp=Path(t)
    env=os.environ.copy()
    env['LEAN_PATH']=str(temp)+os.pathsep+os.pathsep.join(str(Path(p).resolve()) for p in env.get('LEAN_PATH','').split(os.pathsep) if p)
    def run(*cmd):
        print("+",*cmd,flush=True)
        subprocess.run(cmd,cwd=temp,env=env,check=True)
    run('lean','--version')
    for module in (['OMACheck'] if args.statement else [])+['RibbonGeometry']:
        if module=='OMACheck':
            (temp/'Question.lean').write_bytes(raw)
            run('lean','-j2','-o','Question.olean','Question.lean')
            source=b'import Question\n'+pre[len(prefix+clean):]
        else:
            source=pre
        print(module,"sha256",hashlib.sha256(source).hexdigest(),flush=True)
        (temp/(module+'.lean')).write_bytes(source)
        (temp/'Replay.lean').write_text(imp.replace("import RibbonGeometry","import "+module))
        run('lean','-j2','-DwarningAsError=true','-o',module+'.olean',module+'.lean')
        run('lean','-j2','Replay.lean')
        run('leanchecker','--verbose',module)
    if args.fresh:run('leanchecker','--fresh','--verbose','RibbonGeometry')
    print('All requested checks passed.',flush=True)

