"""Rebuild all degree-7-to-14 modular data and check stored witnesses in a temporary directory.
The order-n proof below seven is analytic. See the accompanying notes.
"""
from pathlib import Path
import tempfile, os, shutil, subprocess
source=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix="hook-meander-") as t:
    temp=Path(t)
    cxx=os.environ.get('CXX','clang++')
    if not __debug__: raise RuntimeError("Enable assertions")
    def run(*cmd,**kwargs):
        print("+",*cmd,flush=True)
        subprocess.run(cmd,cwd=temp,check=True,**kwargs)
    def generate(name):
        run(cxx,'-O3','-std=c++17',str(source/(name+'.cpp')),'-o',Path(name).name)
        with (temp/(Path(name).name+'.mod')).open('wb') as out:
            run('./'+Path(name).name,stdout=out)
    generate('stanley-review/small')
    with (temp/'small.mod').open('rb') as stream:
        run('python3','-B',str(source/'stanley-review/small.py'),stdin=stream)
    for group in ('hurwitz','thirteen','fourteen'):
        name='stanley-analytic-'+group
        generate(name)
        shutil.copyfile(source/(name+'.json'),temp/(name+'.json'))
    (temp/'stanley-review').mkdir()
    shutil.copyfile(source/'stanley-review/audit.py',temp/'stanley-review/audit.py')
    run('python3','-B','stanley-review/audit.py')
    print("Hook certificate replay passed.",flush=True)
