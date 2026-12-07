"""Singular-locus test in the signed order-ten sectors.
The paired sector follows by conjugation by the sign of the matching permutation.
"""
from pathlib import Path
import sys
import sympy
sys.path.insert(0,str(Path(__file__).resolve().parent/'nine'))
import sector_nine
from review_ten import blocks

if __name__=='__main__':
    p=786433; g=10
    assert sympy.isprime(p) and p-1==3*2**18
    assert all(pow(g,(p-1)//q,p)!=1 for q in (2,3)) and 2*p*p<2**63
    for sign in ([int(a) for a in sys.argv[1:]] or [-1,1]):
        print('R=+1 reflection',sign,flush=True)
        sector_nine.certify(blocks(sign)%p,p,g)
