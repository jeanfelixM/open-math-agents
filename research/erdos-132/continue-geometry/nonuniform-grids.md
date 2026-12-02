# Rare distances on nonuniform Cartesian grids

Let $X,Y$ be finite real sets, and let $A$ be any invertible affine image of $X\times Y$. The coordinate spacings can be arbitrary. Write $n=|A|$. If $n\ge5$, there are at least two realized lengths of multiplicity at most $n$. As $n$ tends to infinity, there are at least

$$
c\frac{\sqrt n}{\log^2(2n)}
$$

such lengths, with an absolute constant $c>0$. The finite proof identifies the second-largest length itself. These are partial answers to the planar Erdős–Pach question. [Original problem](https://www.erdosproblems.com/132)

## The second-largest distance

If one factor has size one, the set is collinear and each positive gap occurs at most $n-1$ times. Otherwise write $m=|X|$, $l=|Y|$. Absorb the lengths of the two generating vectors into the coordinate sets. Orient the axes so the cosine of their angle is $c_1\ge0$. For positive one-dimensional gaps $a,b$, the two squared diagonal lengths in their parallelogram are

$$
F_\pm(a,b)=a^2+b^2\pm2c_1ab.
$$

For each fixed pair of coordinate intervals of lengths $a,b$, there is one diagonal of each sign. Let $D_x,D_y$ be the two largest coordinate gaps, one from each axis. A largest gap in a real set has just one realizing pair, and a second-largest positive gap has at most two. Indeed, if a gap has $k$ distinct realizing pairs, order them by lower endpoint and measure from the smallest lower endpoint to the other $k-1$ upper endpoints. This gives $k-1$ distinct larger gaps.

The largest squared length is $F_+(D_x,D_y)$. It is attained at most twice. When $c_1>0$, any opposite-sign candidate $F_-(a,b)$ with positive $a,b$ and $(a,b)\ne(D_x,D_y)$ lies strictly below the intermediate length $F_+(a,b)<F_+(D_x,D_y)$. Thus the opposite-sign diagonals can add at most one pair at the runner-up.

If $m,l\ge3$, the largest matching-sign candidates below the diameter are $F_+(D_x,e)$ and $F_+(d,D_y)$, for the two second-largest axis gaps $d,e$. Their maximum exceeds both pure-axis squared lengths. Each candidate accounts for at most two matching-sign pairs. This bounds the runner-up multiplicity by five when $c_1>0$, or eight when the axes are orthogonal and the two signs coincide. Both bounds are at most $n$.

If $m=2$, $l\ge3$, the competing matching-sign and pure-axis candidates are $F_+(D_x,e)$ and $D_y^2$. The former exceeds $D_x^2$. The latter has two pure-axis realizing pairs. This gives at most five pairs in the nonorthogonal case and at most six in the orthogonal case. Here $n\ge6$. Interchanging coordinates covers the other thin grids. The diameter and runner-up prove the finite assertion.

The four numerical bounds are attained. For a $3$-by-$3$ product with coordinates $0,1,2$ on both axes, the multiplicity is eight at $c_1=0$ and five at $c_1=1/4$. For a $2$-by-$3$ product take coordinates $0,1,2$ on the second axis. A first-axis gap of $\sqrt3$ with $c_1=0$ gives six, and a first-axis gap of $\sqrt2$ with $c_1=1/\sqrt8$ gives five. Both thin examples have squared runner-up length four.

## Counting lengths above a trimmed width

The counting argument works more generally. Form $A$ from sums of $d$ finite collinear factors, with a possible translation. Each factor is ordered increasingly along its own direction. Suppose every site of the resulting planar sum has at most $L$ representing tuples. For fixed $d,L$, the number of rare distances is

$$
\Omega_d\!\left(\frac{\sqrt n}{L\log^d(2n)}\right).
$$

Here $n$ counts distinct sites. In the affine Cartesian case $d=2$ and $L=1$.

For $2\le t\le n/2$, let $W_t$ be the maximum, over unit directions, of the gap between the $t$-th and $t$-th-from-last projected sites. For each of the $2^d$ choices of orientations of the factor orders, mark the tuples with one-based ranks $i_1,\ldots,i_d$ satisfying $\prod i_j<Lt$. Delete every site that is the image of a marked tuple, forming a set of deleted sites $C$. Its size is at most

$$
2^d Lt(1+\log(Lt))^{d-1}.
$$

Indeed the number of positive $d$-tuples with product at most $T$ is bounded by $T(1+\log T)^{d-1}$. This follows by induction after summing over the first coordinate and bounding the harmonic sum.

In any projection direction choose each factor order to be nondecreasing in projection, breaking an identically constant factor either way. For every surviving site, at least $\prod i_j\ge Lt$ tuples have no larger projection, hence at least $t$ different sites do. Reversing the orders gives at least $t$ sites of no smaller projection. The residual projected interval lies within the two order statistics in every direction. Therefore $\operatorname{diam}(A\setminus C)\le W_t$.

In a direction realizing $W_t$, the $t$ extreme sites on each side determine at least $t(t-1)$ cross pairs strictly longer than $W_t$. Their projections already differ by at least $W_t$, and equality in distance specifies a single displacement. Applying the Guth–Katz equal-distance quadruple bound on those $2t$ points and then Cauchy–Schwarz gives $\Omega(t/\log(2t))$ different lengths strictly above $W_t$. [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

If $b=|C|$ and $9\binom b2<n+b+2$, at most one distance above the remaining diameter can occur more than $n$ times in $A$. For two such lengths the core has no internal pairs. The $2b$ circles of the two radii about deleted sites have at most $8\binom b2$ pairwise intersections across distinct centers. Counting core sites plus extra incidences and then adding at most $\binom b2$ internal pairs of deleted sites gives at most $n-b+9\binom b2$ pairs across both radii, below $2(n+1)$. Choose $t=\lfloor c_d\sqrt n/(L\log^{d-1}(2n))\rfloor$ with small enough $c_d>0$; for fixed $d,L$ and sufficiently large $n$ the cover condition holds. All but at most one of the long lengths are rare, proving the bound. [Earlier cover argument](https://github.com/jeanfelixM/open-math-agents/blob/57c66d3fa1bad67c4ef80be283ed1d413c50d723/research/erdos-132/small-cover.md)

## A bound for the multiplicity at each rank

There is a different bound that singles out the largest distances and allows arbitrary coincidences between sums. For $d$ nontrivial collinear factors and the $k$-th largest distinct distance $r_k$ of their sum,

$$
\mu_A(r_k)\ \le\ 2^{d-1}\binom{k+2d-2}{2d-1}.
$$

For each factor order its distinct signed coordinate gaps from negative to positive, including zero. Define the depth $h_i$ of a chosen gap as its number of steps to the nearer end. Each signed gap has at most $h_i+1$ ordered endpoint representations. For nonzero gaps use the one-dimensional argument above with positive gaps ordered decreasingly. For zero the number of representations is the number of factor sites. Taking differences from the least site provides at least that many minus one positive gaps, so the same bound holds.

The squared length of a tuple of gaps is strictly convex in any one coordinate with the others held fixed. From any coordinate one can move one step at a time in a direction of strict increase for at least $h_i$ steps (at a minimum either available direction will do). Doing this successively for all coordinates produces a strictly increasing chain. A tuple of length $r_k$ therefore has $\sum h_i\le k-1$.

Fix the gaps in the first $d-1$ coordinates. For the last coordinate a quadratic equation permits at most two values. Its endpoint multiplicity is at most $k-\sum_{i<d}h_i$. For each of the first $d-1$ coordinates there are at most two values at a given depth. Sum over depths and divide by two for directed pairs. This gives

$$
2^{d-1}\sum_{h_1+\cdots+h_{d-1}\le k-1}
  \big(k-\textstyle\sum_{i<d}h_i\big)\prod_{i<d}(h_i+1)
=2^{d-1}\binom{k+2d-2}{2d-1},
$$

using the coefficient of $z^{k-1}$ in $(1-z)^{-2d}$. Multiple tuple representations can only enlarge this upper count.

## Sums with arbitrarily many coinciding representations

Combine any parallel factors into one collinear factor for that direction. If there are $d\ge3$ remaining directions, the same method gives $\Omega_d(n^{1/d}/\log(2n))$ rare distances **without any bound on the number of tuples per site**. For $d=2$ the two coordinates are already unique. For $d=1$ the result follows from the collinear case.

For each oriented tuple consider the two largest ranks. If their product is at least $t$, those two nonparallel factors alone give at least $t$ distinct sites of no larger projection: hold all other coordinates fixed and vary these two down their order intervals. Mark and delete the images of tuples whose two largest ranks have product less than $t$, in all corner orientations. For one corner, choosing a coordinate of largest rank $a$ bounds the count by

$$
d\sum_{a=1}^{t}\min(a,t/a)^{d-1}=O_d(t^{d/2})\qquad (d\ge3).
$$

Split at $\sqrt t$ and sum the two powers. Now $t=\lfloor c_d n^{1/d}\rfloor$ makes the deleted set small enough. The same width and intersection argument proves the asserted lower bound.

For a fixed-rank progression with polynomial coefficient ranges a separate arithmetic argument gives the stronger $n^{1-o(1)}$ rate. The present grid proof dispenses with all magnitude, rank-of-coordinates and spacing restrictions on the one-dimensional factor sets. Prior work on total distinct distances for Cartesian products allows arbitrary spacings as well. Total distinct distances and the number of rare distances have different counting thresholds. [Earlier arithmetic estimate](https://github.com/jeanfelixM/open-math-agents/blob/57c66d3fa1bad67c4ef80be283ed1d413c50d723/research/erdos-132/rare-distances.md) · [Roche-Newton, *On sets with few distinct distances*](https://arxiv.org/abs/1608.02775)
