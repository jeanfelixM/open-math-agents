# Rare distances from an arbitrarily spaced collinear subset

Let $A$ be an $n$-point subset of the Euclidean plane and $R(A)$ the number of positive distances realized by between one and $n$ unordered pairs. Suppose one line contains $m$ points of $A$.

**Theorem.** There are absolute constants $C,c>0$ such that, whenever $m\ge Cn^{7/8}$ and $n$ is sufficiently large,
$$
 R(A)\ \ge\ c\max\left\{\frac{m^3}{n^2},
                \frac{m^2}{n\log(2+m^2/n)}\right\}. \tag{1}
$$
In particular $m=n^{1-o(1)}$ gives $R(A)\ge n^{1-o(1)}$, including when the fraction of points on the line tends to zero. If $m\ge n^\alpha$ for fixed $\alpha>7/8$, then $R(A)\gg n^{2\alpha-1}/\log n$. The exponent $7/8$ here is a sufficient threshold for the proof.

The incidence method for pins on different height levels is due to the prior contributor of problem-desk note 928726. That note states a linear rare-distance bound for a fixed positive fraction of the points on a bounded-degree curve and outlines the translated-hyperbola argument for a line. Below we keep track of the dependence on $m$ to reach vanishing fractions. Earlier heavy-line theorems assume fewer distinct distances, including $o(n)$ or at most $n/5$, and bound the size of the collinear subset. [Problem desk, note 928726](https://lefttosolve.com/api/desk/board?problem=erdos-132) · [Sheffer, Zahl and de Zeeuw](https://arxiv.org/abs/1308.5620) · [Raz, Roche-Newton and Sharir](https://arxiv.org/abs/1410.1654)

## Spectra of observers at different heights

Take the line as the horizontal axis and let $X$ be the $m$ distinct horizontal coordinates of its selected points. Let $D$ count distinct positive distances in $A$, and put $N=D+1$ to include a zero label. There are fewer than $n/2$ frequent positive distances since they use at least $n+1$ of the $\binom n2$ pairs each. Thus $D>n$ already gives $R(A)>n/2$, sufficient for (1) after adjusting $c$. Assume $D\le n$. Then
$$
 |X-X|\le 2D+1\le 2n+1.
$$

For $p=(a,h)\in A$, let $S_p=\{(x-a)^2+h^2:x\in X\}$. Each label has at most two preimages, so $|S_p|\ge m/2$. For $q=(b,g)$ with $|g|\ne |h|$, the common labels of $S_p$ and $S_q$ yield distinct pairs $(x,y)\in X^2$ on the nondegenerate hyperbola
$$
 H:\quad (x-a)^2-(y-b)^2=g^2-h^2\ne0 .
$$
It suffices to bound $s=|X^2\cap H|$. Translate $H$ by each negative vector $-v$, $v\in X^2$. Each translated curve contains the $s$ distinct translates of its original points in $(X-X)^2$, yielding at least $sm^2$ incidences.

These are $m^2$ distinct curves. Subtracting the equations of two different translates gives a nonconstant affine linear equation and a nondegenerate hyperbola meets a line at most twice. Conversely, for two distinct points to lie on a translated curve, its translation vector must lie in the intersection of two distinct reflected translates of the original curve. There are at most two such vectors. Therefore the family has two degrees of freedom of bounded multiplicity. One may split a hyperbola into its two branches if simple curves are required. The planar incidence bound for $p$ points and $q$ such curves is $O(p^{2/3}q^{2/3}+p+q)$. Substituting $p\le(2n+1)^2$, $q=m^2$, and dividing by $m^2$, gives uniformly
$$
 |S_p\cap S_q|\le U,\qquad
 U=C_0\left(\frac{n^{4/3}}{m^{2/3}}+\frac{n^2}{m^2}+1\right)
 \quad (|g|\ne |h|).
 \tag{2}
$$
The constant $C_0$ is absolute. [Pach and Sharir, *On the number of incidences between points and curves*](https://doi.org/10.1017/S0963548397002976)

There are at most $N$ labels in all the $S_p$. If at least $T=\lceil4N/m\rceil$ absolute heights occur, take one observer at each of $T$ different heights in absolute value. Inclusion-exclusion through the second term gives
$$
 N\ge \left|\bigcup_{i=1}^{T}S_{p_i}\right|
    \ge Tm/2-\binom T2U.
$$
Since $N\ge m$ (use distances to an extreme point of $X$), $T\le5N/m$. The displayed inequalities contradict $25NU<2m^2$. This last condition follows from $m\ge C n^{7/8}$ when $C$ is a sufficiently large absolute constant. Indeed $N\le n+1$, and $nU/m^2$ is bounded by an absolute multiple of $n^{7/3}/m^{8/3}+n^3/m^4+n/m^2$. The first term explains the threshold $7/8$. Consequently all of $A$ lies on $k<2T\ll n/m$ parallel lines.

## From parallel levels to rare distances

For a fixed radius $r>0$, an unsigned displacement vector of length $r$ on these $k$ lines has vertical component in absolute value belonging to a set of size at most $1+\binom k2$. A positive vertical component allows at most two horizontal components. A zero vertical component allows just one unsigned vector. Hence the number of unsigned displacements per radius is at most $M=1+2\binom k2\le k^2$.

We recall the projection argument for completeness. For an integer $2\le t\le n/2$, let $W_t$ be the maximum, over unit directions, of the projected gap between the $t$-th point from the bottom and the $t$-th from the top. In the direction of any displacement $v$ with $|v|>W_t$, every occurrence of $v$ has at least one endpoint strictly beyond those two order statistics. Each of the two strict tails has size at most $t-1$, and an endpoint determines its partner. Thus every distance larger than $W_t$ has at most $2(t-1)M$ occurrences. Choose $t=\min(\lfloor n/2\rfloor,\lfloor n/(2M)\rfloor+1)$, so all these distances are rare and $t\gg n/k^2$.

Select the bottom $t$ and top $t$ points in a direction attaining $W_t$, breaking ties to make the groups disjoint. At least $t^2-t$ of their cross distances exceed $W_t$, since equality requires the exact displacement $W_tu$, where $u$ is the maximizing direction. The Guth–Katz bound for the sum of squared distance multiplicities among the $2t$ selected sites is $O(t^3\log(2t))$. Cauchy–Schwarz gives $\gg t/\log(2t)$ distinct cross distances above $W_t$. Since $t\gg m^2/n$, this proves the second term of (1). [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

There is a complementary elementary estimate. In each of the top and bottom groups, one horizontal line carries at least $t/k$ of its points. Let their two horizontal-coordinate sets be $X_1,X_2$. The signed differences $X_2-X_1$ have size at least $|X_2|+|X_1|-1$, by sorting and following a strictly increasing path from the minimum difference to the maximum. The vertical difference is fixed, so at most two signed differences yield the same distance. All these distances are at least $W_t$. Discarding that single possible value leaves at least $t/k-3/2$ rare distances. Here $k\ll n/m\ll n^{1/8}$, so $t/k\gg n/k^3\gg m^3/n^2$ tends to infinity. This proves the first term of (1).

## Structured collinear coordinates

If $X$ lies in a fixed-rank real generalized arithmetic progression with side lengths at most a fixed power of $n$, (2) improves to $U=\exp(O(\log n/\log\log n))$. Factor the nonzero right side of the hyperbola equation as
$$
 [(x-a)-(y-b)]\,[(x-a)+(y-b)].
$$
Both factors lie in one bounded-rank polynomial-side progression, with the two translations absorbed as extra generators having coefficients zero or one. A fixed ordered pair of factors determines $x,y$. Chang's factorization bound is uniform over the translations, progression generators and nonzero products. [Chang, Proposition 3 and Remark 1](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf#page=3)

Thus $25(n+1)U<2m^2$ suffices for the same $k\ll n/m$ parallel levels when $D\le n$. For every fixed $\alpha>1/2$, $m\ge n^\alpha$ in such a progression gives $R(A)\gg m^2/[n\log(2+m^2/n)]$ for sufficiently large $n$. This restriction concerns the $m$ collinear points alone. All additional points may have arbitrary coordinates.
