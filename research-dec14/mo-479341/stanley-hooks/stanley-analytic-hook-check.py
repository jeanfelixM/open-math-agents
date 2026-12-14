"""Cross-check the hook rank identity against signed minors of partner permutations."""
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path
helpers=run_path(str(Path(__file__).with_name('stanley-analytic-check.py')))
orders=helpers['orders']; elimination=helpers['elimination']
def coefficient_rows(n,j):
    sets=list(combinations(range(n),j))
    for f in orders(n):
        row={}
        for I in sets:
            v=[f[i] for i in I]
            sign=(-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])
            row[I,tuple(sorted(v))]=sign
        yield row
def cumulative(n,j):
    perms=orders(n)
    out=[{} for _ in perms]
    for i in range(j+1):
        for row,term in zip(out,coefficient_rows(n,i)):
            row.update(term)
    return elimination(out)
def B(n):
    v=comb(n,n//2)**2
    return v+v*(n%2)//n-comb(2*n,n)//(n+1)
if __name__=='__main__':
    for n in range(1,151):
        a=[(comb(n,i)-(comb(n,i-1) if i else 0))**2 for i in range(n//2+1)]
        assert sum(a)==comb(2*n,n)//(n+1)
        assert sum((n-2*i)*t for i,t in enumerate(a))==B(n)
        if n>7:continue
        obs=[cumulative(n,j) for j in range(n//2+1)]
        assert obs==[sum(a[:j+1]) for j in range(len(a))]
        dyck=sum(sum(1 if i<v else -1 for i,v in enumerate(f[:n])) for f in helpers['mates'](n))
        assert dyck==B(n)
        print(f'n={n} ranks {obs}. Hook support length {dyck}.')
