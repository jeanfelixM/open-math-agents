"""Run the pinned static lint and the site's kernel target guard locally."""
from pathlib import Path
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('repository', type=Path, help='open-math-agents at 2705e39 with tools, statements and data')
p.add_argument('--data', type=Path, help='optional separate data directory from that revision')
args=p.parse_args()
base=Path(__file__).resolve().parent
repo=args.repository.resolve()
data=(args.data or repo/'data').resolve()
inputs={
    'statements/mo-511452.lean': 'b86d0cdc102fe47537df84e5dd151bf69484e522',
    'tools/oma_guard.lean':'b706f59bb5a3532a0bbff16dc0ca4003d4095aa2',
    'tools/lint.py':'eb668c302dfb3e2f68fd1913f303c6e759f6bbd5',
    'data/catalog.json':'10e6e697b302cac7a54d10e514cf5295230a034a',
    'data/extra.json':'59b2553869490d189666e27e2829ef474745ade8',
    'data/extra2.json':'f1023327246b38c6ee483d1b18d4270071dc0b2d',
    'data/extra3.json.gz':'7668ef6da2e272c866a4a99fba4a81da7de9c635'
}
with tempfile.TemporaryDirectory(prefix='cantor-test-') as name:
    root=Path(name)
    env=os.environ.copy()
    env['LEAN_PATH']=str(root)+os.pathsep+os.pathsep.join(str(Path(x).resolve()) for x in
      os.environ.get('LEAN_PATH','').split(os.pathsep) if x)
    for path,sha in inputs.items():
        src=data/Path(path).name if path.startswith('data/') else repo/path
        raw=src.read_bytes()
        if hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()!=sha:
            raise ValueError(f'Unexpected revision of {path}')
        (root/path).parent.mkdir(exist_ok=True)
        (root/path).write_bytes(raw)
    (root/'proofs').mkdir()
    file='proofs/mo-511452.lean'
    shutil.copyfile(base/file,root/file)
    def run(*cmd):
        print('+',*cmd,flush=True)
        result=subprocess.run(cmd,cwd=root,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(result.stdout,flush=True)
        result.check_returncode()
        return result.stdout
    run('lean','--version')
    lint=json.loads(run(sys.executable,'-I','tools/lint.py',file,'data/catalog.json'))
    target='type_of% @OMA.S_mo_511452.main'
    if not lint['ok'] or lint['target']!=target or lint['theorem']!='OMA.solution':
        raise ValueError(lint)
    (root/'OMAStatements').mkdir()
    src='OMAStatements/S_mo_511452'
    shutil.copyfile(root/'statements/mo-511452.lean',root/(src+'.lean'))
    run('lean','-j2','-o',src+'.olean',src+'.lean')
    head,body=(root/file).read_text().split('\n',1)
    guard=(root/'tools/oma_guard.lean').read_text().removeprefix('import Lean\n')
    (root/'Guarded.lean').write_text(head+'\n'+guard+'\n'+body+
      '\n#oma_guard proof OMA.solution @OMA.S_mo_511452.main\n#print axioms _root_.OMA.solution\n')
    out=run('lean','-j2','-DautoImplicit=false','-DrelaxedAutoImplicit=false','Guarded.lean')
    if 'OMA guard: ok' not in out or 'sorryAx' in out:
        raise ValueError('guard or axiom test failed')
    print('Local static lint and statement guard passed.')

