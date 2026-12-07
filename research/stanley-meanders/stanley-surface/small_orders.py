"""Small defined three-shape orders and the sharp threshold for parity singularities."""
from pathlib import Path
import sys
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stanley-eight'))
import three_shape as f


def seven():
    n,p=7,1009
    words=f.matchings(n);idx={w:i for i,w in enumerate(words)}
    rot=[idx[f.image(w,1,1)] for w in words];refl=[idx[f.image(w,0,-1)] for w in words]
    basis=f.orbit_basis(rot,refl,1,-1,p,2*n)
    assert [u for u,col in basis]==[10,17,18,32,38,52,55]
    assert all(w in (1,p-1) for _,col in basis for w in col.values())
    B=sp.Matrix([[sum(1 if w==1 else -1 for v,w in col.items() if f.loop_type(words[u],words[v])==(1,6))
                  for _,col in basis] for u,_ in basis]);x=sp.Symbol('x')
    assert B.charpoly(x).as_expr()==x**7-42*x**5+405*x**3-976*x
    print('n=7 rotation +1 reflection -1: B characteristic polynomial',sp.factor(B.charpoly(x).as_expr()))

if __name__=='__main__':
    f.PRIMES.update({3:97,4:97})
    for n in (3,4):f.check(n)
    seven()
