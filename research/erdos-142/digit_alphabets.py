"""Exhaustive search for the largest reusable 3-AP-free digit alphabet; no extra packages."""

import argparse
from itertools import combinations_with_replacement, product


def largest(base, forbidden):
    # A two- or three-element obstruction among chosen digits forbids coexistence.
    # Translate a nonempty optimum down by its minimum, so digit zero can be fixed.
    pair = [0] * base
    triple = [[0] * base for _ in range(base)]
    for x, z in combinations_with_replacement(range(base), 2):
        for y in range(base):
            delta = x + z - 2*y
            if delta not in forbidden and (delta != 0 or x == y == z):
                continue
            edge = sorted({x,y,z})
            if len(edge) == 2:
                a,b = edge
                pair[a] |= 1 << b
                pair[b] |= 1 << a
            if len(edge) == 3:
                a,b,c = edge
                triple[a][b] |= 1 << c
                triple[a][c] |= 1 << b
                triple[b][c] |= 1 << a
    best = [0]
    chosen = [0]

    def visit(available):
        nonlocal best
        if len(chosen) > len(best):
            best = chosen.copy()
        while len(chosen) + available.bit_count() > len(best):
            bit = available & -available
            available ^= bit
            new = bit.bit_length() - 1
            bad = pair[new]
            for old in chosen:
                bad |= triple[old][new]
            chosen.append(new)
            visit(available & ~bad)
            chosen.pop()
    visit(((1 << base)-2) & ~pair[0])
    return best


def direct_witness(base, digits, length):
    values = {sum(x*base**i for i,x in enumerate(column))
              for column in product(digits, repeat=length)}
    for x in sorted(values):
        for y in sorted(values):
            if x < y and 2*y-x in values:
                return (x,y,2*y-x)
    return None


def audit_small(limit=10):
    # Independent exhaustive enumeration of all alphabets and integer midpoints at length three.
    for b in range(2,limit+1):
        best = 0
        for mask in range(1,1<<b,2):
            if mask.bit_count() <= best:
                continue
            digits = [i for i in range(b) if mask & (1<<i)]
            if direct_witness(b,digits,3) is None:
                best = len(digits)
        assert best == max(len(largest(b, ban)) for ban in bans(b))


def bans(b):
    # We check the + carry case; reflecting digits gives the same optimum for the - case.
    return ({-b,b}, {-b,-1,-b-1}, {-1,1})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-base',type=int,default=32)
    args = parser.parse_args()
    audit_small()
    digits = [0,2,5]
    assert direct_witness(7,digits,2) is None
    assert direct_witness(7,digits,3) == (2,133,264)
    print('base   no carries   positive only   both signs   maximum   example', flush=True)
    for b in range(2,args.max_base+1):
        groups = [largest(b,ban) for ban in bans(b)]
        best = max(groups,key=len)
        print(f'{b:4} {len(groups[0]):12} {len(groups[1]):15} {len(groups[2]):12} {len(best):9}   {best}',flush=True)
