"""Verify the two genuine unit-circle pin curves over Q(z)."""
from itertools import combinations
from sympy import QQ
from sympy.polys.fields import field

K,z=field("z",QQ)
for sign in (1,-1):
    w=(z+2*sign)/(2*sign*z+1)
    pin=lambda v:(v*v+sign*v+1)/(2*sign*v+1)*sign
    # For sign -1 use (z²-z+1)/(2z-1).
    x=pin(z);y=pin(1/z)
    assert w*((1/z+2*sign)/(2*sign/z+1))==1
    core=[K.one,-K.one,z,w,z*w,-z*w]
    O={(a-b)*(1/a-1/b) for a,b in combinations(core,2)}
    assert len(set(core))==6 and len(O)==8 and x*y!=1 and x*y!=0
    labels={(x-a)*(y-1/a) for a in core}
    assert labels<=O
    print("verified rational pin curve",sign,len(labels),len(O))
