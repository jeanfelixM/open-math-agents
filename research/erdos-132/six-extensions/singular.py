"""Bound the degree of an explicit divisor containing the remaining isolated cases."""
import sys
from projection import records,primitive


def degree_bound(n):
    support=set()
    for seed,F,gates,bad,_,_ in records(n,False):
        if F: support.add(primitive(F))
        for gate in gates: support.update(primitive(q) for q in gate)
    degrees=[max((i+j for i,j in f),default=0) for f in support]
    d=sum(degrees)
    print("row",n,"nonconstant polynomials",sum(i>0 for i in degrees),
          "sum total degrees",d,"isolated pair bound",d*(d-1)//2,flush=True)
    return d


if __name__=="__main__":
    for n in map(int,sys.argv[1:]): degree_bound(n)
