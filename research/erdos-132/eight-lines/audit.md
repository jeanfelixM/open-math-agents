# Two-line cross-distance ranks and the smaller orders

The rank guarantees in [the two-line proof](cross-ranks.md) hold with ties, strict nesting and a site assigned to either row at the intersection. In the strict nesting case, choosing $x$ and $x+t$ strictly inside the shorter interval ensures that all four tails are nonempty. The sum-of-cardinalities-minus-one lower bound for each of the two opposite differences of tails therefore applies. In the non-nested case equal endpoints still give one-sided intervals of length $t$, each meeting any chain of step $r>t$ at most once.

For general angles, an interval of the opposite line inside the radius-$r$ disk has length strictly below $2r$ when its centre lies off that line. The proof always has a suitable centre: a row of $b\ge2k$ sites has $b-2(k-1)\ge2$ choices with $k-1$ sites to each side, and at most one lies at the intersection. The same count gives at least two choices at depth $\lfloor(b-2)/2\rfloor$ when $2\le b<2k$. Extending from a pair at the largest distance seen from that site gives pairwise distinct, strictly larger global distance values. Nothing in that argument counts tied values twice. For even $b$ the displayed bound $4b-2+2(k-1-\lfloor(b-2)/2\rfloor)$ equals $3b+2k-2$, and for odd $b$ it equals $3b+2k-1$. The parallel example at $n=4q$ has exactly $q$ larger cross-distance values and $4q+2$ occurrences of the chosen value.

## A direct small-order calculation

In a hypothetical $n$-point counterexample, the total number of distinct lengths is at most $\lfloor n/2\rfloor$ by pair counting. Put $k=\lfloor n/2\rfloor$. If any line contains $k+1$ points then its ordered points realize all of the allowed $k$ lengths. These points form an arithmetic progression: after translation write $0=a_0<a_1<\cdots<a_k$. The $k$ positive differences from $0$ already exhaust the list. Differences from $a_1$ to the remaining sites are $k-1$ distinct entries less than $a_k$, hence are exactly $a_1,\ldots,a_{k-1}$. This gives the common step $a_1$. Normalize it to one. Distances from an off-line site to adjacent sites of this progression differ strictly less than one, and their allowed values are integers. Three consecutive sites would all be equidistant from the off-line site, which is geometrically impossible. Collinear sets have at least two rare lengths for $n\ge3$. Consequently all odd orders $n\ge5$ on two lines are covered without a rank estimate.

For even orders $n=2k$ with $k=5,6,7$, it remains to consider balanced rows of $k$ points. If a row realizes exactly $k$ lengths, scale it to a primitive integer set of diameter at most $2^{k-2}$ as follows. Eliminate the coordinate of the leftmost site. The homogeneous linear system equating all repeated directed differences has nullity one. If its nullity were at least two, the coordinate functionals on the solution space would form $k$ distinct points spanning at least two dimensions affinely, since one functional is zero. Project them injectively to a plane preserving noncollinearity. The planar difference bound would give at least $3k-3>2k+1$ differences, whereas the original row had at most $2k+1$ and every equality survives on that solution space. Each maximal minor of $k-2$ rows has absolute value at most $2^{k-2}$ by the directed incidence expansion. The signed minors give an integral null vector, bounded coordinatewise by that value. Dividing by their gcd and orienting positively gives the asserted normalization. [Difference bound and minor argument](../eight-inverse/classification.md)

Enumerating primitive subsets $\{0=a_0<\cdots<a_{k-1}\le2^{k-2}\}$ with precisely $k$ positive differences gives respectively five, six, and seven rows for $k=5,6,7$ before reflection. Every row contains three consecutive integers. The allowed distances are all integers, so the adjacent-site argument again excludes any off-line point.

A row with just $k-1$ lengths is a $k$-term progression by the same equality argument. At most one extra length can occur. Because a noncentral circle meets a line at most twice, an off-line site must hit old lengths at least $k-2\ge3$ times. Pick two such anchors $i,j$ and their old squared lengths $u,v$. Its horizontal coordinate is $x=(u-v+j^2-i^2)/(2(j-i))$ and its squared height is $h=u-(x-i)^2$. Requiring $h>0$ and at most one new label among the $k$ anchors leaves no candidate for any of the three orders. The following Python check verifies both finite enumerations.

~~~python
from fractions import Fraction
from itertools import combinations, product
from math import gcd

for k in (5, 6, 7):
    shapes = []
    for diameter in range(k - 1, 2**(k - 2) + 1):
        for middle in combinations(range(1, diameter), k - 2):
            row = (0, *middle, diameter)
            if gcd(*row) == 1 and len({b-a for a,b in combinations(row, 2)}) == k:
                shapes.append(row)
    assert len(shapes) == k
    assert all(any(a+1 in row and a+2 in row for a in row) for row in shapes)

    old = {a*a for a in range(1, k)}
    for (i,j),(u,v) in product(combinations(range(k), 2), product(old, repeat=2)):
        x = Fraction(u-v+j*j-i*i, 2*(j-i))
        h = u-(x-i)**2
        assert h <= 0 or len({(x-a)**2+h for a in range(k)}-old) > 1
~~~

## Eight sites

It remains to consider four sites in each row. Five on one line has already been excluded. For four sites forming a unit-step progression the two-old-hit enumeration above still applies. The possible extra squared labels are $2,3,6,7,11$. For each of these labels precisely one pair $(x,h)$ is eligible, giving at most two off-line points, and no pin uses only old labels.

~~~python
from fractions import Fraction
from itertools import combinations, product

old = {1,4,9}
pools = {}
for (i,j),(u,v) in product(combinations(range(4),2),product(old,repeat=2)):
    x = Fraction(u-v+j*j-i*i,2*(j-i))
    h = u-(x-i)**2
    if h <= 0:
        continue
    extra = {(x-a)**2+h for a in range(4)}-old
    assert extra
    if len(extra) == 1:
        pools.setdefault(next(iter(extra)),set()).add((x,h))
assert set(pools) == {2,3,6,7,11} and all(len(q) == 1 for q in pools.values())
~~~

Otherwise a four-site row determines exactly four lengths. Write its positive consecutive gaps as $a,b,c$, with $a\le c$ by reflection. If $a<c$ and all three are different, then $b+c$ and $a+b+c$ already give two more labels. If $a<c$ and $b=c$, the five numbers $a,c,a+c,2c,a+2c$ are distinct. If $a<c$ and $a=b$, then four labels require $c=2a$, giving the shape $0,1,2,4$ after normalization. The three consecutive integers exclude all off-line pins. If $a=c$, the shape normalizes to $0,1,t,t+1$ for $t>1$. Its four old squared lengths are $O=(1,(t-1)^2,t^2,(t+1)^2)$, distinct by hypothesis.

Assign the squared lengths $u,v$ at anchors $0,1$. Then $2x=1+u-v$, $h=u-x^2$, and the squared distance at any anchor $s$ is $u+s^2-2sx$. At both $s=t$ and $s=t+1$ the result must be in $O$. Taking the gcd of the two products over $O$, and removing roots with $t\le1$, merged old lengths, or zero height, leaves a single possibility: $t^2-t-1=0$ and $(u,v)=(t^2,1)$. There are at most two off-line points. The following SymPy calculation works over the rationals throughout.

~~~python
import itertools
import sympy as S

t = S.symbols("t")
old = tuple(d*d for d in (S.Integer(1),t-1,t,t+1))
survivors = []
for i, j in itertools.product(range(4), repeat=2):
    u, v = old[i], old[j]
    x = (1+u-v)/2
    h = S.Poly(u-x*x,t)
    if h.is_zero:
        continue
    def hit(s):
        return S.Poly(S.prod(u+s*s-2*s*x-d for d in old),t)
    g = S.gcd(hit(t),hit(t+1))
    assert not g.is_zero
    for f, _ in S.factor_list(g)[1]:
        if min(f.shift(1).all_coeffs()) >= 0 or (h%f).is_zero:
            continue
        if any((S.Poly(a-b,t)%f).is_zero for a,b in itertools.combinations(old,2)):
            continue
        survivors.append((f.as_expr(),i,j))
assert survivors == [(t*t-t-1,2,0)]
~~~

For six sites use the theorem of Erdős and Fishburn for arbitrary planar sets. Together with the odd-order argument, the calculations for $8,10,12,14$, and the two guaranteed ranks at $n\ge15$, this proves the finite two-rare-distances assertion for all two-line configurations of $n\ge5$ sites. [Erdős and Fishburn, *Multiplicities of interpoint distances in finite planar sets*, Theorem 5 and its application](https://doi.org/10.1016/0166-218X(94)00046-G)
