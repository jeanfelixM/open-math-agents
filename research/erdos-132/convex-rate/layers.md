# Rare distances when the outer convex layers are thin

Let $X$ be $n\ge2$ distinct points in the Euclidean plane. Let $d_1>\cdots>d_D$ be its distinct positive distances and let $R$ be the number of these realized by at most $n$ unordered pairs. Repeatedly remove the vertices of the current convex hull. Write $L_i$ for the successive layers, $h_i=|L_i|$, $s_k=\sum_{i\le k}h_i$, and $H=\max_i h_i$. On a line remove just its two endpoints at each step. Put $h_i=0$ after the last nonempty layer.

**Theorem.** For an absolute $c>0$,

$$
 R\ \ge\ \left\lfloor n/H^2\right\rfloor,\qquad
 R\ \ge\ c\,\frac{n}{H^{3/2}\sqrt{\log(2n)}} .
$$

In particular uniformly bounded layer sizes force linearly many rare distances. Layer sizes $H=n^{o(1)}$ force at least $n^{1-o(1)}$ rare distances. The order $n$ for bounded $H$ is attained up to a constant by equally spaced points on a line and by two-row rectangular grids. The size of an arbitrary convex subset, distinct from a convex layer, is unrestricted by these hypotheses.

The previously recorded estimate $R\gg\sqrt{n/H}$ proves divergence whenever $H=o(n)$. The second bound above improves the power of $n$ for $H=n^{\alpha+o(1)}$, $0\le\alpha<1/2$. This gives a rate for a family that the earlier divergence argument already covers. For arbitrary $H$, both earlier and new bounds apply. [Earlier layer bound and depth localization](https://erdosproblems.ai/wiki/research/erdos_132/independent/large_distance_graph_and_convex_extension)

## Profile inequalities

Define the finite integer

$$
 B_k=\sum_{\substack{i<j\\i+j\le k+1}} h_i h_j+
     \sum_{2i\le k+1}\binom{h_i}{2}.
$$

For $1\le k\le D$, let $r_k$ count rare distances among the top $k$. The following forms allow the layer sizes actually observed to be used.

$$
 r_k\ \ge\ k-\left\lfloor\frac{B_k-k}{n}\right\rfloor,\qquad
 r_k\ \ge\ k-C\,\frac{s_k^3\log(2s_k)}{(n+1)^2}.
$$

To see the support restriction, take distinct points $x\in L_i$, $y\in L_j$. When $i>1$, $x$ is a nontrivial convex combination of vertices of $L_{i-1}$. Strict convexity of $z\mapsto |z-y|^2$ gives a vertex $x'\in L_{i-1}$ with $|x'-y|>|x-y|$. Move the first endpoint outward through $i-1$ layers, and then the second through $j-1$ layers. This gives $i+j-2$ strictly larger distances. Thus the descending rank of $|x-y|$ is at least $i+j-1$. This argument includes a point on a hull edge and a collinear residual set. [Earlier layer lemma, Section 3](https://erdosproblems.ai/wiki/research/erdos_132/independent/large_distance_graph_and_convex_extension)

The top $k$ lengths therefore occupy at most $B_k$ available unordered pairs, with distinct distance classes using disjoint pairs. Each of the $k-r_k$ rich labels spends at least $n+1$ pairs and every remaining label spends at least one. This proves the first profile inequality.

All pairs at each of these $k$ lengths are inside $S_k=\bigcup_{i\le k}L_i$. If $u_d$ counts unordered pairs at distance $d$ in $S_k$, the Guth–Katz bound on equal-distance quadruples gives $\sum_{d>0}u_d^2\le C s_k^3\log(2s_k)$. In the ordered convention, each ordered pair of unordered pairs contributes four orientations, which only changes the constant. Every rich top label contributes at least $(n+1)^2$ to this sum, giving the second profile inequality. [Guth and Katz, Proposition 2.2](https://arxiv.org/pdf/1011.4105#page=5)

## Selecting the number of ranks

Since the number of ordered positive integer index pairs with $i+j\le k+1$ is $k(k+1)/2$, we have $B_k\le H^2k(k+1)/4$. Write $a=n/H^2$. For $a<1$ the first theorem bound is immediate. Otherwise take $k=\lfloor2a\rfloor$. For $H\ge3$, $kH\le2n/H<n$, so there is a point in a layer deeper than $k$. Pair it with a first-layer point to see from the rank lemma that $D>k$. For $H=2$, the set is collinear and distances from its left endpoint give $D\ge n-1\ge k$. The first profile inequality now yields

$$
 R\ge k-\frac{k(k+1)}{4a}
   =a-\frac{(2a-k)^2+k}{4a}
   \ge a-\frac34.
$$

Here $0\le 2a-k<1$ and $k\le2a$. Integrality gives $R\ge\lfloor a\rfloor$.

For the second bound put $y=n/(H^{3/2}\sqrt{\log(2n)})$. Take a fixed $\delta\in(0,1/2)$ with $C\delta^2\le1/2$. If $\delta y\ge2$, put $k=\lfloor\delta y\rfloor$. Then $kH<n$ and the same deep-point argument gives $k\le D$. Moreover $s_k\le kH$, and

$$
 C\,s_k^3\log(2s_k)/(n+1)^2
 \le Ck^3H^3\log(2n)/n^2
 \le k/2 .
$$

Thus $R\ge k/2\ge\delta y/4$. For $\delta y<2$, the diameter has multiplicity at most $n$, hence $R\ge1>\delta y/4$. [Hopf–Pannwitz diameter bound, as recorded by Clemen, Dumitrescu and Liu](https://arxiv.org/pdf/2505.04283#page=2)

## What this says about extracting a convex subset

If $R\le r$ and $D\ge 2r$, applying the second profile inequality with $k=2r$ gives $s_{2r}^3\log(2s_{2r})\ge c_0rn^2$. Thus some one of these outer layers has at least $c_1n^{2/3}/(r^{2/3}\log(2n)^{1/3})$ vertices. The elementary budget gives a second necessary bound: $s_{2r}\ge\sqrt{2rn}$, since at least $r$ top labels are rich and use more than $rn$ unordered pairs. The earlier pointwise rank estimate $(2i-1)s_i$ is stronger for fixed $r$ and sufficiently large $n$: taking the first rich rank $i\le r+1$ gives $s_i>(n/(2r+1))$, so one early convex layer has $\Omega(n/(r+1)^2)$ sites. These constraints do not on their own estimate $R$ when one layer already holds a fixed positive fraction of the full configuration.

For a noncollinear sharpness example take $X=\{0,\ldots,b-1\}\times\{0,1\}$ with $b\ge3$. Then $H=4$ and $n=2b$. Its distinct labels are the $b-1$ horizontal integers and the $b-1$ nonintegral lengths $\sqrt{j^2+1}$, $1\le j<b$. The vertical edges share the horizontal unit label, which occurs $3b-2>n$ times. Each other label occurs at most $2(b-1)\le n$, giving $R=n-3$.

The [exact check](check.py) verifies the depth restriction for every pair, both finite profile budgets using the actual local energy, and the bound $\lfloor n/H^2\rfloor$. It passed all 8,166 subsets of cardinality at least two of a $4\times3$ index grid in the rectangular and triangular metrics combined, plus 150 random profiles and ten nested-triangle or two-row configurations.
