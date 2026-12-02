# Counting rare distances when one squared distance is exceptional

Let $F$ be a subfield of $\mathbb R$. Suppose $n\ge17$ distinct planar sites determine exactly one squared distance outside $F$. Let $R$ be the number of positive distances realized by at most $n$ unordered pairs.

**Theorem.** $R\ge n-1$. In particular, seventeen sites have at least sixteen rare distances under this hypothesis. For $n\ge1186$ the stronger bound

$$R\ \ge\ \left\lceil\frac{3(n-3)}2\right\rceil-3$$

holds. We give bounds at every intermediate order below.

The structural result gives a main line of $m\ge n-3$ sites. Two or three sites lie off the line, in two groups at heights $v,w$ with $v^2,w^2\in F$ and $vw\notin F$. In particular $v^2\ne w^2$. The exceptional length occurs only between the two off-line groups. Every length from any off-line site to the main line has square in $F$. At most two distance labels in the entire set are realized more than $n$ times. We use each of these conclusions. [One exceptional squared distance](one-exception.md)

## Large and small difference sets on the main line

Let $A$ be the $m$ abscissae and write $g=m-1+h$ for the number of their positive gaps. The distances from the leftmost site show $h\ge0$. There are $2g+1$ signed differences in $A-A$, including zero. The exceptional distance is an additional label, so

$$R\ge g+1-2=m+h-2.$$

If $|A-A|>3m-4$, this already gives

$$R\ge \lceil3m/2\rceil-3.\tag{1}$$

In the other case $A$ lies in an arithmetic progression of length $L\le m+2h\le2m$. To see this, translate a site to zero and express each point in a rational basis of the span of $A$. Clear denominators to get a finite subset of $\mathbb Z^d$ of affine dimension $d$, preserving all its difference equalities. If $d\ge2$, the Freiman–Heppes–Uhrin dimension bound gives at least $(d+1)m-d(d+1)/2\ge3m-3$ differences, since $d\le m-1$. Thus $d=1$. Apply the integer $3k-4$ theorem to this set and its negative, which each have size $m$. The common-difference progression containing the first set has length at most $|A-A|-m+1=m+2h$. Transport it back to the original line. [Freiman–Heppes–Uhrin inequality, Theorem 12 in Stanchescu's account](https://www.fields.utoronto.ca/programs/scientific/07-08/harmonic_analysis/combinatorics/Stanchescu.pdf#page=31) · [Grynkiewicz, statement of the two-set $3k-4$ theorem](https://arxiv.org/abs/1911.12858)

Measure lengths in units of the progression step and translate its starting point to zero. Then $A$ occupies $m$ of $L$ consecutive integer abscissae, so all main-line gaps are integers in these units. Scaling preserves equality and distinctness of the distance labels.

## Counting integer distances from one off-line site

For $L\ge2$, define $H(L)$ as follows. List all reduced rational slopes $p/q$ with $q>0$ and $|p|<q$, in increasing order of denominator, with ties in any order. If the first $k$ denominators have sum at most $L-1$ and the first $k+1$ exceed it, put $H(L)=1+k$.

For an off-line site $(c,b)$ the function $f(x)=\sqrt{(x-c)^2+b^2}$ is strictly convex, with $|f'(x)|<1$. Among $L$ consecutive integer abscissae, at most $H(L)$ can give integral values of $f$. Join the integer points on its graph in their horizontal order. The segment slopes are strictly increasing, lie in $(-1,1)$, and each requires at least its reduced denominator in horizontal length. Their total horizontal length is at most $L-1$. The same count applies to a strictly concave graph by changing its sign. This is the primitive-direction counting argument for lattice points on convex curves, specialized here to their horizontal span. [Jarník, 1926](https://www.dml.cz/manakin/handle/10338.dmlcz/500690)

The first $m$ positions of the enclosing progression give at most $H(m)$ integral values. The remaining at most $2h$ positions can contribute at most $2h$ more. Thus the pin has at least $m-H(m)-2h$ occupied positions with noninteger distances. Any one distance occurs at most twice on a line, so these yield at least $\lceil(m-H(m)-2h)/2\rceil$ further distinct labels. When this lower bound is negative it is still valid. Each counted label is distinct from every main-line gap because it is nonintegral in progression units. It is also distinct from the exceptional label because its edge joins the main line to an off-line site. Consequently

$$R\ge m-2+\left\lceil\frac{m-H(m)}2\right\rceil.\tag{2}$$

The large-difference case also gives (2): there $h\ge\lceil(m-2)/2\rceil$ and $H(m)\ge2$. For $m=14$, the first five denominators are $1,2,2,3,3$, costing 11. The sixth costs another 3, exceeding the available horizontal length 13. Thus $H(14)=6$. Since each additional denominator costs at least one, $H(m+1)\le H(m)+1$. For every $m\ge14$ we obtain $m-H(m)\ge8$ and (2) gives $R\ge m+2\ge n-1$.

## Using both off-line heights

Continue in the progression case. Choose one site at each height. Write $c,d$ for their abscissae, and retain $v,w$ for their scaled heights. Distinctness of $v^2,w^2$ survives the scaling. Each site yields at least $(m-H(L))/2$ distinct noninteger distances to the main line. An equality between a distance from the first site to abscissa $j$ and one from the second to abscissa $k$ implies

$$ (j-c)^2-(k-d)^2=w^2-v^2\ne0.$$

Exchange the two sites if necessary. The equation then describes two graphs $k=d\pm\sqrt{(j-c)^2+\Delta}$ with $\Delta>0$. Each has strictly monotone slopes in $(-1,1)$. The number of integer pairs on both branches with $j$ in the progression interval is at most $2H(L)$. Every distance common to the two pins needs at least one such pair. The union of the two sets of noninteger labels therefore has size at least $m-3H(L)$. All its labels are again nonexceptional and absent from the line. Since $L\le2m$, we have proved

$$R\ge 2m-3H(2m)-2 \qquad \text{if } |A-A|\le3m-4.\tag{3}$$

At any $m$, one may take the greater of (2) and the minimum of the bounds in (1) and (3).

For an explicit threshold, let $N(1)=1$ and $N(q)=2\varphi(q)$ for $q\ge2$, the number of available slopes with reduced denominator $q$. For any positive integer $T$,

$$H(L)\le 1+\left\lfloor\frac{L-1+\sum_{q=1}^T(T+1-q)N(q)}{T+1}\right\rfloor.$$

Indeed each chosen slope costs at least $T+1$ apart from the savings supplied by smaller denominators, and the sum bounds all such savings. For $T=17$ it equals 1169. Therefore $H(2m)\le1+(2m+1168)/18$, and (3) gives $R\ge (5m-599)/3$. This is at least $(3m+1)/2-3$ when $m\ge1183$, hence at least $\lceil3m/2\rceil-3$. Bound (1) supplies the same conclusion for the other case. Since $m\ge n-3$, this proves the second claim of the theorem.

The integer constants can be checked with standard-library Python.

~~~python
from math import gcd

def slopes(q):
    return sum(gcd(p, q) == 1 for p in range(1-q, q))

def H(length):
    budget = length-1
    hits = 1
    for q in range(1, length):
        used = min(slopes(q), budget//q)
        hits += used
        budget -= used*q
        if budget < q+1:
            break
    return hits

assert H(14) == 6
assert sum((18-q)*slopes(q) for q in range(1,18)) == 1169
assert 2*(5*1183-599) == 3*(3*1183+1-6)
~~~
