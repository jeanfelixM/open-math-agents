"""Check the general bound against independently known two-letter valuations."""
from collections import Counter
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'stanley-structure'))
from check_two_letter import multiplicity


def partitions(n, maximum=None):
    if n == 0:
        yield ()
    else:
        for i in range(min(n,maximum or n),0,-1):
            yield from ((i,)+p for p in partitions(n-i,i))


def tableaux(part):
    hooks = [length-j+sum(v>j for v in part[i+1:]) for i,length in enumerate(part) for j in range(length)]
    return factorial(sum(part))//prod(hooks)


n=8
layers=Counter()
for part in partitions(n):
    layers[n-part[0]] += tableaux(part)**2
assert sum(layers.values()) == factorial(n) and sum(layers[j] for j in [0,1,2]) == 891
for order, sign in ((1,1),(1,-1),(2,1),(2,-1),(4,1),(8,1),(16,1)):
    rank = [multiplicity(n,i,order,sign) for i in range(n//2+1)]
    k = sum(rank)
    specialized = sum(i*r for i,r in enumerate(rank))
    cumulative=band=0
    for j in range(n):
        cumulative += layers[j]
        band += max(0,k-cumulative)
    assert band <= specialized
    print(order,sign,k,band,specialized)
