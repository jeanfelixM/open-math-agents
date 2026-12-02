"""Exact affine-equality enumeration for two congruent diamonds."""

from fractions import Fraction
from itertools import product
from math import gcd


def canonical(v):
    div = gcd(*v)
    if not div:
        return tuple(v)
    if next(u for u in v if u) < 0:
        div = -div
    return tuple(u//div for u in v)


def cancel(row,pivot,j):
    if row[j] == 0:
        return row
    return canonical([pivot[j]*a-row[j]*b for a,b in zip(row,pivot)])


def add(rows,row):
    for j,p in rows:
        row = cancel(row,p,j)
    j = next((i for i,x in enumerate(row) if x),None)
    if j is None:
        return rows
    if j == 6:
        return None
    row = canonical(row)
    return tuple(sorted([(k,cancel(p,row,j)) for k,p in rows]+[(j,row)]))


pts = [(1,0),(-1,0),(0,1),(0,-1)]
pairs = list(product(pts,repeat=2))
# Process different geometric classes of pairs before analogous ones.
pairs = [pairs[i] for i in [0,5,10,15,2,7,8,13,1,4,11,14,3,6,9,12]]
forms = [(-2*a,-2*b,2*c,2*d,-2*(3*a*c+b*d),-2*(b*c-a*d),
          3*a*a+b*b+3*c*c+d*d) for (a,b),(c,d) in pairs]
diffs = [[tuple(x-y for x,y in zip(f,g)) for g in forms] for f in forms]


def evaluate(form,values):
    return sum(a*v for a,v in zip(form,values))+form[-1]


def valid(values):
    x,y,u,v,c,s = values
    return (3*c*c+s*s == 3 and u == x*c+y*s and 3*v == 3*y*c-x*s
            and len({evaluate(f,values) for f in forms}) <= 5)


def search():
    solved = set()
    residual = set()
    visited = set()
    def visit(i,reps,rows):
        state = (i,reps,rows)
        if state in visited:
            return
        visited.add(state)
        if len(rows) == 6:
            values = tuple(Fraction(-r[6],r[j]) for j,r in rows)
            if valid(values):
                solved.add(values)
            return
        if i == 16:
            residual.add(rows)
            return
        for rep in reps:
            new = add(rows,diffs[i][rep])
            if new is not None:
                visit(i+1,reps,new)
        if len(reps)<5:
            visit(i+1,reps+(i,),rows)
    visit(0,(),())
    return solved,residual,len(visited)


def isolate(rows):
    import sympy as sp
    assert len(rows) == 5
    t = sp.Symbol("t")
    free = (set(range(6))-{j for j,_ in rows}).pop()
    values = [t]*6
    for j,r in rows:
        values[j] = -(r[free]*t+r[-1])/r[j]
    x,y,u,v,c,s = values
    polynomials = [sp.Poly(eq,t,domain=sp.QQ) for eq in (
        3*c*c+s*s-3,u-x*c-y*s,3*v-3*y*c+x*s)]
    common = polynomials[0].gcd(polynomials[1]).gcd(polynomials[2])
    if common.is_zero:
        return None
    return [tuple(sp.expand(e.subs(t,root)) for e in values) for root in common.real_roots()]


if __name__ == "__main__":
    import sympy as sp
    solved,residual,visited = search()
    print("Affine states:",visited,"residual lines:",len(residual))
    for r in residual:
        ext = isolate(r)
        assert ext is not None, r
        solved.update(ext)
    kept = set()
    for p in solved:
        x,y,u,v,c,s = p
        if c<0 or s<0 or x<0:
            continue
        vals = {sp.expand(x*x/3+y*y+evaluate(f,p)) for f in forms}
        if 4 not in vals and min(vals)>0 and max(vals)<12:
            kept.add(tuple(map(sp.sympify,p)))
    print("Admissible disjoint diamonds after sign restrictions:",len(kept))
    for p in sorted(kept,key=str):
        print(str(p))
    q=sp.Rational(1,2)
    a=sp.Rational(1,4)
    z=sp.sqrt(33)/12
    expected={
        (0,0,0,0,z-a,3*z+a),(0,0,0,0,0,sp.sqrt(3)),
        (0,0,0,0,q,3*q),(0,0,0,0,z+a,3*z-a),
        (q,-q,-q,-q,q,3*q)}
    assert kept==expected
    p=(q,-q,-q,-q,q,3*q)
    x,y=p[:2]
    cross={sp.expand(x*x/3+y*y+evaluate(f,p)) for f in forms}
    assert cross=={sp.Rational(j,3) for j in (4,16,28)}
