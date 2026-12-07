"""Direct rational checks of the connected Gram inverse sum in small orders."""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stanley-six'))
from build_blocks import matchings, image, loop_type


def check(n):
    seen = set()
    orbits = []
    for matching in matchings(n):
        if matching in seen:
            continue
        orbit = {image(matching,k,s) for k in range(2*n) for s in (-1,1)}
        assert not seen.intersection(orbit)
        seen.update(orbit)
        orbits.append((matching,orbit))
    a = sp.Matrix([[sum(loop_type(u,v)==(n,) for v in group)
                    for _,group in orbits] for u,_ in orbits])
    col = a.inv()*sp.ones(len(orbits),1)
    result = sum(col[i]*len(group) for i,(_,group) in enumerate(orbits))
    assert result==sp.Rational(2*(2**n-1),n+1)
    def sign(matching):
        perm = [j//2 for j in matching[::2]]
        return (-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
    mixed = sum(col[i]*sum(sign(v) for v in group)
                for i,(_,group) in enumerate(orbits))
    assert mixed == (sp.Rational(2,n+1) if n%2 else 0)
    if n==5:
        assert min(col)==sp.Rational(-1,6)
    print(n,result,mixed)


if __name__=='__main__':
    for n in range(1,8):
        check(n)
