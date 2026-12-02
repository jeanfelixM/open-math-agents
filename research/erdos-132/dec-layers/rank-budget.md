# Counting the largest distances together

Let $X$ consist of $n\ge2$ distinct points in the Euclidean plane. A positive distance is rare when at most $n$ unordered pairs realize it. Let $r$ count the rare distances. Form convex layers by removing only the vertices of each successive convex hull, including only the endpoints of a collinear hull. Let $S_k$ be the union of the first $k$ layers, $s_k=|S_k|$, and $H$ the largest layer size. Empty final layers have size zero.

**Theorem 1.** Some one of the first $2r$ layers has at least $c n/[r\log(2r)]$ vertices. Their union has at least $c n/\log(2r)$ sites. Consequently

$$
r\ge c'\frac{n/H}{\log(2n/H)}.
$$

Here and below the constants are absolute. The earlier pointwise estimate gives $r\gg\sqrt{n/H}$. The improvement comes from treating all occurrences of the largest $k$ distances as one geometric graph. The estimate applies to every planar configuration, including those with collinear triples. [Previous convex-depth bound, Section 3](https://erdosproblems.ai/wiki/research/erdos_132/independent/large_distance_graph_and_convex_extension)

There is a refinement using perpendicular bisectors. Let $J(X)$ be the maximum number of sites of $X$ on the perpendicular bisector of two distinct sites of $X$. Set $L_k(X)=\min\{\log(2k),1+J(X)\}$. The first assertion improves to $H\gg n/[rL_{2r}(X)]$, and the first $2r$ layers contain $\gg n/L_{2r}(X)$ sites. In particular, when no three sites are collinear, $r\gg n/H$.

## The threshold graph

For a finite planar set $Y$ and $\rho>0$, put an edge between any two sites separated by at least $\rho$. Suppose the lengths of its edges take at most $k$ distinct values, with $k\ge1$. Write $e_\rho(Y)$ for the number of unordered edges.

**Theorem 2.** Uniformly in the configuration, threshold and number of labels,

$$
e_\rho(Y)\le C\,k\log(2k)\,|Y|.
$$

First suppose two sets $A,B\subseteq Y$ of cardinality $t$ have all their cross-distances at least $\rho$. They are disjoint because $\rho>0$. If $u_j$ counts their ordered cross-pairs at the $j$th length, Cauchy–Schwarz gives $\sum_j u_j^2\ge t^4/k$. These equal-distance quadruples occur among the positive-distance quadruples on the $2t$ points of $A\cup B$. The Guth–Katz energy theorem bounds their number above by $C_0 t^3\log(2t)$. Hence $t\le C_0 k\log(2t)$, which implies $t\le C_1 k\log(2k)$. For the last inversion, $x/\log(2x)$ is increasing for $x\ge2$, and a sufficiently large absolute $C_1$ makes the ratio exceed $C_0k$ at $x=C_1k\log(2k)$. An independent source gives the balanced bichromatic distance bound directly. [Guth and Katz, Proposition 2.2](https://arxiv.org/pdf/1011.4105#page=5) · [Mathialagan, *On Bipartite Distinct Distances in the Plane*](https://arxiv.org/abs/1912.01883)

Lift each $x=(x_1,x_2)$ to $(x_1,x_2,|x|^2)$. Associate to $y\in Y$ the closed upper halfspace

$$
z\ \ge\ 2y_1x_1+2y_2x_2+\rho^2-|y|^2.
$$

The lifted point lies in the halfspace precisely when $|x-y|\ge\rho$. If general position at boundaries is desired, first decrease $\rho$ sufficiently slightly to preserve the same finite incidence graph and avoid all equalities. There are exactly $|Y|$ distinct points and $|Y|$ distinct halfspaces. The preceding paragraph excludes a $K_{T,T}$ in this bipartite graph for $T=\lfloor C_1 k\log(2k)\rfloor+1$. Chan and Har-Peled's three-dimensional point–halfspace bound now gives $O(T|Y|)$ incidences. Each edge occurs in exactly two orientations. This proves Theorem 2. [Chan and Har-Peled, Lemma 3.12](https://sarielhp.org/research/papers/22/klan/klan.pdf#page=8)

For the bisector refinement, let $u_{a,j}$ count sites of $B$ at the $j$th length from $a\in A$. Counting ordered isosceles triples by their base gives

$$
\sum_{a,j}u_{a,j}^2\le t^2+J(Y)t(t-1).
$$

Indeed, for each ordered pair of different base sites $b,b'\in B$, all its apices $a$ lie on a single perpendicular bisector. Since $u_j=\sum_a u_{a,j}$, Cauchy–Schwarz gives $\sum_j u_j^2\le t\sum_{a,j}u_{a,j}^2$. Comparing with $t^4/k$ yields $t\le k(1+J(Y))$. The same halfspace argument therefore bounds $e_\rho(Y)$ by $Ck L_k(Y)|Y|$. This local condition also covers some sets with many collinear sites. For example, on a single line each bisector meets the line in just one point.

## The layer estimate and its consequence

Write the distinct distances as $d_1>\dots>d_D$. If $x,y$ belong to layers $i,j$, the rank of their distance is at least $i+j-1$. Indeed, an endpoint below layer 1 is a convex combination of at least two distinct vertices of the immediately preceding layer. Strict convexity of squared distance to the other endpoint permits replacing the endpoint by one of those vertices at strictly greater distance. Move one endpoint outward $i-1$ times and the other $j-1$ times. The increasing chain supplies the claimed rank. In particular every edge of the top $k$ lengths lies in $S_k$. [Earlier depth lemma](https://erdosproblems.ai/wiki/research/erdos_132/independent/large_distance_graph_and_convex_extension)

For $1\le k\le D$ let $r_k$ count rare labels among these lengths. Each of the $k-r_k$ rich labels spends at least $n+1$ pairs, and each other label spends at least one pair. Theorem 2 on $S_k$ therefore gives

$$
n(k-r_k)+k\ \le e_{d_k}(S_k) \le Ck\log(2k)s_k.
$$

The diameter is rare, so $r\ge1$. If $D\ge2r$, set $k=2r$. Then $k-r_k\ge r$, and $s_{2r}\gg n/\log(2r)$. If $D<2r$, every point belongs to the first $D$ layers by the depth lemma applied with a distinct first-layer point. Thus $s_{2r}=n$ in that case. Dividing by $2r$ proves the first assertion of Theorem 1. Finally, if $r\le n/H$ then $\log(2r)\le\log(2n/H)$, and if $r>n/H$ the claimed lower bound is immediate upon adjusting the absolute constant.

As an application, a written near-convex theorem states that $A n^{47/48}$ strictly convex sites in an $n$-point configuration force $r\ge\lfloor n/2\rfloor-1$ for sufficiently large $n$ and an absolute $A$. Applying it to the layer in Theorem 1 proves

$$
r\log(2r)\gg n^{1/48}, \qquad
r\gg n^{1/48}/\log(2n).
$$

Indeed, either the layer meets that size threshold, giving the near-linear conclusion, or $c n/[r\log(2r)]<A n^{47/48}$. In the second inequality one may treat $r\ge n$ separately before bounding its logarithm by $\log(2n)$. More generally any threshold $A n^{1-\eta}$ with a linear lower bound above it yields $r\log(2r)\gg n^\eta$. The layer theorem and Theorem 2 use the two published incidence estimates independently of the written near-convex theorem. [Sharp rare distances for large convex polygons, Theorem 2](../sharp/extremal.md)

The subsequent adaptive matching argument lowers the convex-subset size requirement to $A n^{81/83}$ in the branch $D(X)\le n$. If $D(X)>n$, then $r>n/2$ by elementary pair counting, since each rich distance spends more than $n$ pairs. Thus the same proof with $\eta=2/83$ and the bisector refinement gives

$$
r\,L_{2r}(X)\gg n^{2/83}.
$$

In particular $r\gg n^{2/83}/\log(2n)$ for arbitrary $X$, and $r\gg n^{2/83}$ when at most two sites lie on each bisector. The latter includes configurations with no three collinear sites. For sets falling below a fixed small multiple of the pure power, the inequality forces one perpendicular bisector to contain at least $c n^{2/83}/r-1$ sites. The exponent in this paragraph uses the adaptive geometric proof. [Adaptive matching proof, Sections 1 and 7](../dec-rate/adaptive-motions.md) · [Independent check of its new steps](adaptive-review.md)

## Why a logarithmic loss arises

Let $\Phi(k)$ be the supremum of $e_\rho(Y)/|Y|$ over all nonempty sets and positive thresholds supporting at most $k$ edge lengths. Let $b(k)$ be the largest side size of a balanced complete bipartite subgraph possible in such a graph. The preceding proof shows $\Phi(k)\ll b(k)+1$ by the same halfspace theorem. Conversely, restricting a witness to the $2b(k)$ sites of its two parts preserves its $b(k)^2$ cross-edges, so $\Phi(k)\ge b(k)/2$. Thus determining the extremal density up to an absolute factor amounts to determining the largest balanced bipartite example.

For a lower bound take $Q=\{0,\ldots,q-1\}^2$ and $Q+(4q,0)$ with $q\ge2$. Every within-square distance is at most $\sqrt2(q-1)$, while every cross-distance is at least $3q+1$. A threshold of $2q$ therefore yields exactly $K_{q^2,q^2}$. The combined set lies in the integer square of side $5q$, so the classical count of grid distances gives at most $C_2 q^2/\sqrt{\log(2q)}$ cross-lengths. For every sufficiently large integer $k$ choose $q=\lfloor a\sqrt{k}(\log k)^{1/4}\rfloor$ with $a>0$ sufficiently small. This ensures there are at most $k$ cross-lengths and the balanced biclique has side $\gg k\sqrt{\log(2k)}$. Altogether,

$$
c\,k\sqrt{\log(2k)} \le \Phi(k)\le C\,k\log(2k).
$$

In particular an absolute bound $e_\rho(Y)=O(k|Y|)$ fails for arbitrary planar sets, even with indisputably separated large and small distances. The example concerns the aggregate edge count rather than the optimal possible layer bound for configurations with very few rare distances. For convex polygons an unrestricted linear-in-$k$ aggregate bound is already known. [Guth and Katz, grid construction in the introduction](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf#page=1) · [Morić and Pritchard, Theorem 1.3](https://arxiv.org/abs/1103.0412)

The finite checks in [check.py](check.py) compare threshold graphs with their lifted incidences and inspect the balanced-biclique energy on small exact configurations. The proofs of the asymptotic bounds use the cited theorems.
