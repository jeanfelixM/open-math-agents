"""Check every coefficient of multivariate width enumerators by independent stack matching."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb


def cat(n):
    return comb(2*n, n)//(n+1)


@lru_cache(None)
def words(n):
    if n == 0:
        return ('',)
    return tuple('('+a+')'+b for i in range(n) for a in words(i) for b in words(n-1-i))


def direct(words_n, widths):
    out = Counter()
    for w in words_n:
        opened, counts = [], Counter()
        for j, char in enumerate(w):
            if char == '(':
                opened.append(j)
            else:
                counts[(j-opened.pop()+1)//2] += 1
        ranges = [range(counts[k]+1) for k in widths]
        for powers in product(*ranges):
            ways = 1
            for k, r in zip(widths, powers):
                ways *= comb(counts[k], r)
            out[powers] += ways
    return out


def convolve(a, b):
    out = Counter()
    for key, x in a.items():
        for more, y in b.items():
            out[tuple(i+j for i,j in zip(key, more))] += x*y
    return out


def gap_series(blocks, maximum, dimension):
    # Coefficient in sum_l C_l z^l / (1-B)^(2l+1), retaining all monomials.
    powers = [{(0,)*(dimension+1): 1}]
    for _ in range(maximum):
        next_power = {key:value for key,value in convolve(powers[-1],blocks).items()
                      if key[0] <= maximum}
        if not next_power:
            break
        powers.append(next_power)
    series = [Counter() for n in range(maximum+1)]
    for r, poly in enumerate(powers):
        for (used,*marks), value in poly.items():
            for left in range(maximum-used+1):
                series[left+used][tuple(marks)] += cat(left)*comb(2*left+r,r)*value
    return series


def explicit_chains(widths):
    blocks = Counter()
    for length in range(1,len(widths)+1):
        for subset in combinations(widths,length):
            ways = cat(subset[0]-1)
            for low,high in zip(subset,subset[1:]):
                d = high-low
                ways *= (2*d-1)*cat(d-1)
            blocks[(subset[-1],)+tuple(int(w in subset) for w in widths)] = ways
    return blocks


def triangular_blocks(widths):
    blocks = Counter()
    for i, width in enumerate(widths):
        inside = gap_series(blocks, width-1,len(widths))[width-1]
        for powers, count in inside.items():
            key = list(powers)
            key[i] += 1
            blocks[(width,)+tuple(key)] += count
    return blocks


def main():
    families = [(1,), (2,), (1,2), (2,4), (3,4), (2,3,4), (4,5,7), (1,2,4), (1,3,5)]
    max_n = 10
    checks = terms = 0
    for widths in families:
        blocks = triangular_blocks(widths)
        if widths[-1] <= 2*widths[0]:
            assert blocks == explicit_chains(widths), widths
        analytic = gap_series(blocks,max_n,len(widths))
        for n in range(max_n+1):
            counted = direct(words(n),widths)
            assert counted == analytic[n], (widths,n)
            checks += 1
            terms += len(counted)
    print(f'{checks} whole-polynomial checks, {terms} nonzero coefficients; {sum(cat(i) for i in range(max_n+1))} Dyck words, 0 <= n <= {max_n}.')


if __name__ == '__main__':
    main()
