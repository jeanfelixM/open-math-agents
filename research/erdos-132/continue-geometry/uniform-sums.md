# Both Erdős–Pach rare-distance assertions for sums of collinear sets

Let $A$ be a planar Minkowski sum of finitely many finite collinear sets, with $n=|A|$. The number of factors, their spacings and their directions may vary with $n$. Many tuples may give the same site. Merge parallel factors and omit singleton factors, and write $d$ for the number of directions remaining. Rank the distinct positive distances as $r_1>r_2>\cdots$ and count multiplicity in unordered pairs.

* For every $n\ge5$, the diameter and the second-largest distance are rare. In fact $\mu_A(r_2)\le\min(n,4d)$, and the coefficient $4$ is sharp. The finite argument and examples are in the [companion proof](../continue-covers/zonotope.md).
* For all sufficiently large $n$, **every one** of the first $c n^{2/7}/(\log(2n))^{3/7}$ distance ranks is rare, up to rounding, for an absolute $c>0$. In particular the minimum number of rare distances in this class tends to infinity, uniformly over all numbers of factors.

This proves the two assertions of Erdős #132 on the specified class, including every affine image of a Cartesian product with arbitrary real coordinate sets. For example, the original question also allows sets of points on a parabola that have no such decomposition. [Original problem](https://www.erdosproblems.com/132)

## A bound for translations of a single ranked displacement

For **any** planar finite $P$, fix a nonzero vector $v$ whose length is the $k$-th largest in $P$. The number $N$ of starts $x$ with $x,x+v\in P$ is $O(k\log(2k))$, with an absolute constant.

Indeed, for two distinct starts $x,y$, the squared lengths $|v+(x-y)|^2$ and $|v-(x-y)|^2$ average to $|v|^2+|x-y|^2$. At least one of the corresponding cross pairs is strictly longer than $v$. An unordered endpoint pair can be produced at most twice, since fixing which endpoint is the translated one recovers both starts. Thus the union of the starts and their translates, a set of at most $2N$ sites, determines at least $N(N-1)/4$ pairs at lengths strictly greater than $|v|$. There are at most $k-1$ such labels. By the Guth–Katz bound, the sum of squared multiplicities in this union is $O(N^3\log(2N))$. Cauchy–Schwarz gives $N\ll k\log(2N)$ when $N\ge2$, hence $N\ll k\log(2k)$ by monotonicity of $x/\log(2x)$ for large $x$. For $k=1$ the first observation already gives $N\le1$. [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

## Bounding the number of directions on a ranked circle

Write a displacement as $z=\sum_{i=1}^d g_i v_i$, where $v_i$ is a unit vector in the $i$-th direction and $g_i$ belongs to the sorted finite set of signed coordinate gaps of that factor. Every choice of the gaps is realizable as a displacement of $A$ by choosing their two endpoints independently in the factors. Take $|z|=r_k$.

If every $g_i$ is the extreme gap maximizing $g_i(z\cdot v_i)$ and each dot product is nonzero, $z$ is an exposed vertex of the sum of the $d$ full gap intervals. There are at most $2d$ such vectors: as the exposing direction rotates, each of the $d$ signs changes only twice.

Otherwise there is a one-coordinate move to a neighboring gap giving a strictly longer vector. If $g_i$ is interior, the squared length is a strictly convex quadratic in this coordinate. Choose a direction from $g_i$ along which the quadratic increases strictly all the way to the end of the gap list. That end is at most $k-1$ steps away, as successive steps give distinct longer distances. The first step size is consequently among the last $k-1$ consecutive increments at one end of this fixed gap list. If all coordinates are extreme, some $g_i(z\cdot v_i)\le0$ by the failure of the first case. Taking one step inward increases the squared length strictly by the expansion of $|z+\delta v_i|^2$. This uses the increment adjacent to that end. In the case $k=1$ such moves are impossible.

There are at most $4d(k-1)$ possible signed step vectors $\delta v_i$ for $k\ge2$, allowing both ends and both signs. The length after the step is one of $r_1,\ldots,r_{k-1}$. Given the step and that longer length, $z$ belongs to the intersection of two circles of prescribed radii, centered at $0$ and $-\delta v_i$. There are at most two intersections because the centers are distinct. Including the exceptional exposed vertices, there are at most

$$
2d+8d(k-1)^2
$$

oriented displacement vectors of length $r_k$. The argument needs only one representation for each vector. Combining with the translation bound, we obtain the uniform estimate

$$
\mu_A(r_k)\ \ll\ d\,k^3\log(2k).
$$

## Eliminating the number of factors

Select one nonzero segment vector $s_j$ from each factor. Their binary subset sums already give $n\gg d^3$ distinct sites up to translation. Here is a proof of this cardinality bound. For each candidate last direction $s_i$, project the other $d-1$ vectors on its unit normal and take absolute magnitudes. Two distinct vectors $s_j,s_k$ have the same magnitude only if $s_i$ is parallel to $s_j-s_k$ or $s_j+s_k$. Both vectors are nonzero and the candidate directions are pairwise nonparallel. Each unordered pair $j,k$ can therefore cause a collision for at most two indices $i$.

Let $m_{i,a}$ count vectors with positive projected magnitude $a$ for normal $i$. We have $\sum_{i,a}m_{i,a}=d(d-1)$ and $\sum_{i,a}m_{i,a}^2\le d(d-1)+4\binom d2=3d(d-1)$. By Cauchy–Schwarz there are at least $d(d-1)/3$ occupied pairs $(i,a)$. Some last direction therefore sees at least $(d-1)/3$ distinct positive magnitudes.

Orient the other segments to make those projections positive; this only translates their subset-sum set. Any $k$ distinct positive real numbers have at least $1+k(k+1)/2$ different subset sums. When adding the $j$-th number in increasing order to a preceding total $S$, the $j$ old sums $S$ and $S-a_i$ for $i<j$ give $j$ distinct new sums above $S$. Consequently the previous segment sum meets $\gg d^2$ distinct lines parallel to the selected last direction. Adding that final segment increases the count on each line by at least one. Induction on the remaining directions gives $n\gg\sum_{j=1}^d j^2\gg d^3$, with constants adjusted at the first two steps. The power three is best possible for this cardinality argument: the binary vectors $(1,j)$ for $1\le j\le d$ have at most $(d+1)(1+d(d+1)/2)=O(d^3)$ subset sums.

The multiplicity estimate is at most $n$ whenever $k\le c(n/(d\log(2n)))^{1/3}$ for a sufficiently small absolute $c$. The indicated distance ranks exist for sufficiently large $n$ by the Guth–Katz lower bound $\gg n/\log(2n)$ on all distinct distances. Substituting $d\ll n^{1/3}$ gives the preliminary power $2/9$. The weighted count below improves it to $2/7$. The earlier product-width estimate gives a stronger bound on the number of rare distances in the two-factor case. [Nonuniform grids](nonuniform-grids.md)

## Using the number of sites in each factor

The stronger exponent stated at the beginning follows by counting steps between adjacent **sites** of a factor. Put $a_i=|X_i|-1$, where $X_i$ is its scalar coordinate set. In a representation $g_i=y_i-x_i$, a strictly increasing move of the signed gap is implemented by advancing $y_i$ or retreating $x_i$, using an adjacent site, with the reverse choices for a decreasing gap. For an interior gap and its strictly increasing quadratic branch, at least one of the corresponding endpoints can move. Continue moving that endpoint along the same branch until its boundary is reached. Each step strictly increases the distance, so the first adjacent site spacing is within $k-1$ steps of a boundary. At a misaligned extreme, a step inward uses a boundary site spacing. Accounting for both boundaries and signs leaves $O(\min(k,a_i))$ possible signed steps per factor. Applying the same two-circle count and the fixed-translation lemma now gives

$$
\mu_A(r_k)\ll k^2\log(2k)\sum_i\min(k,a_i).
$$

To bound the sum, choose any $s\ge2$ factors having $a_i\ge H$, for an integer $H\ge1$. Restrict each to exactly $H+1$ sites. Their sum has cardinality $\gg H^2s^3$. The following weighted version of the binary proof accounts for arbitrary spacings.

For each choice $i$ of last direction, project the other factors onto its normal. Sort their projected coordinates increasingly. At each step $j$ from $1$ to $H$, take the positive spacing from the $j$-th to the $(j+1)$-th site of each projected factor. Let $K_{ij}$ count the distinct positive magnitudes. For fixed $j$, two other factors have equal magnitudes for at most eight choices of $i$. Each factor contributes one of two possible original segment vectors at that step, depending on whether its order is reversed. For each of the four vector pairs, the projecting normal must be perpendicular to their sum or difference. These vectors are nonzero since the factors are nonparallel. Thus over $i$ the sum of squared fiber sizes is at most $s(s-1)+16\binom{s}{2}=9s(s-1)$ while the sum of fiber sizes is $s(s-1)$. Two applications of Cauchy–Schwarz give
$$
\sum_i K_{ij}\ge s(s-1)/9,\qquad
\sum_i K_{ij}^2\ge s(s-1)^2/81 .
$$

For a fixed $i$, the projected subset sums from layer $j$ fill at least $1+K_{ij}(K_{ij}+1)/2$ sites between the sums of all $j$-th and all $(j+1)$-th coordinates. Consecutive such intervals share only an endpoint. Hence the previous sumset meets at least $\frac12\sum_j K_{ij}^2$ lines parallel to direction $i$. Averaging over $i$ yields a last factor with at least $H(s-1)^2/162$ such lines. Adding its $H+1$ sites increases the number of points by at least $H$ on each line, by the one-dimensional sumset inequality. Reapply this argument to the remaining factors. Summing from two factors to $s$ gives at least $(H^2/162)\sum_{a=1}^{s-1}a^2\gg H^2s^3$ sites. The entire sum of all the original factors contains a translate of this restricted sum.

It follows that $\#\{i:a_i\ge H\}\le1+C(n/H^2)^{1/3}$, where the 1 allows a single large factor. Summing this from $H=1$ through $k$ gives
$$
\sum_i\min(k,a_i)\ll k+n^{1/3}k^{1/3}.
$$
For $k\le\sqrt n$ the second term dominates. Consequently $\mu_A(r_k)\ll n^{1/3}k^{7/3}\log(2k)$. Taking $k\le c n^{2/7}/(\log(2n))^{3/7}$ proves rarity at every indicated rank. For the cardinality input, the example with vector factors $(1,j)$ and coefficient sets $\{0,\ldots,H\}$ has $O(H^2d^3)$ possible sites. Sharpness of the uniform rarity exponent is open.
