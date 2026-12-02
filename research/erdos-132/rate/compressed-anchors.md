# A quantitative bound on rare planar distances

Let $R(X)$ count the positive distances occurring on at most $n$ unordered pairs of distinct sites in a set $X$ of $n$ points of the real plane. There is an absolute constant $c>0$ such that, for all sufficiently large $n$,

$$
                         R(X)\ge c n^{1/396}.
$$

The estimate concerns the growth question in Erdős problem 132. Earlier proofs already imply a polynomial bound with a smaller exponent. The finite question asking for two rare distances at every $n\ge5$ remains separate. This note gives a quantitative modification of the Gupta and shijc25 argument. The convex-layer reduction comes from sanchan. Its new quantitative steps are mathematical proofs in writing. The prior proof-assistant certificates do not certify these modifications. [Erdős 132](https://www.erdosproblems.com/132) · [Gupta's manuscript](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md) · [shijc25's source](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean) · [Factory's source](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/proofs/erdos-132.R1.H2.lean)

## 1. The input from the convex chain

Suppose $R(X)\le t$, where $t\ge2$ is an integer. It suffices to bound $n\ll t^{396}$. Write $j=t+1$ and $C=4(4j-3)j$. We may assume $n>2j^2+3$. The target of the peeling lemma is $j$, so failure means $R(X)<j$. Convex peeling and the acute-chain selection furnish, after an isometry, an ordered subset of length $\ell\ge n/C$. Both coordinates strictly increase, and all triples in increasing order have positive signed area. The total distance alphabet has size at most $n$, even allowing zero. For the latter bound, every positive length outside the rare set consumes at least $n+1$ pairs, so there are fewer than $n/2$ such lengths. The former assertions are the prior peeling reduction and `few_rare_thick_structure`, with integer rounding absorbed by the displayed cutoff. [shijc25, convex reduction and density](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean#L6102-L6159)

Take an integer $k\asymp C$ with sufficiently large absolute constant, and a block length $s$ to be chosen. Keep the first $s$ sites in each consecutive stretch of $2s$ sites. There are $b=\lfloor\ell/(2s)\rfloor$ blocks $V_i$. When $n\gg Cs$, one has $n/(4Cs)\le b\le n/(2s)$. Call a pair admissible if its blocks are distinct and use at most $ks$ cross-distances. Fewer than $10^{-4}b^2$ ordered block pairs are inadmissible by the following refinement of the prior padded rank-table estimate. For the sharper scale used here, keep the two factors in its proof separate. Off a fringe of at most $5b$ pairs, each bad pair consumes $ks^2$ of padded variation. The full charge is at most $16\ell d$, with $d$ the rank count. Since $\ell\le4bs$ and $d\le n\le4Cbs$, the bad fraction is at most $5/b+256C/k$. Taking $b\ge 10^6$ and $k\ge 10^7C$ suffices. The source also proves that each fixed nonzero vector occurs as a difference internal to at most one block (`chord_once`). Geometrically all oriented secant slopes from one block precede all such slopes from a later block. Every line contains at most two sites of the chain. For any one block $A$, the lists of distances to $A$, indexed in chain order, are strictly monotone in the same sense for every observer in another fixed block. These statements follow from the strict coordinate and turn conditions. [Rank budget](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean#L4629-L4677) · [Chord uniqueness](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean#L4509-L4525)

Fix a block $A=(a_1,\ldots,a_s)$ having at most $10^{-4}b$ inadmissible partners, by averaging. Below, discarding one percent of all blocks in each of any six steps still leaves at least $0.9b$ blocks. All multiplicative constants used to make such discards are absolute and chosen before $s,n$.

## 2. Short matched triples and a common library

For an admissible observer block $B$, put $D_p=\{|p-a_j|:1\le j\le s\}$ for $p\in B$. Each $D_p$ has size $s$, and their union has size at most $ks$. Thus

$$
             \sum_{p,q\in B}|D_p\cap D_q|\ge s^3/k .
$$

At least $s^2/(2k)$ ordered pairs have intersection size at least $s/(2k)$. The other terms contribute at most $s^3/(2k)$, and a term is at most $s$. Diagonal pairs may be retained. For any qualifying pair $(p,q)$, monotonicity aligns the common labels into an increasing sequence of index pairs $(i,j)$ with $|p-a_i|=|q-a_j|$. Partition it into disjoint consecutive triples, discarding at most two end matches. If $s\ge100k$, we have at least $s/(7k)$ triples (enlarging $100$ if necessary). The sums of all source spans and all target spans are each at most $s$. At most $2s/(100k)$ triples can have either span exceeding $100k$. Hence at least $s/(10k)$ triples have both spans at most $100k$. Their first target indices are distinct.

Draw $u=\lceil Ak\rceil$ target starting indices uniformly from $[s]$, independently with replacement. A qualifying pair is missed with probability at most $e^{-A/10}$. In each block average the *fraction of its qualifying pairs* that are missed, then sum these fractions over admissible blocks. One choice of sample makes that sum at most $b e^{-A/10}$. Choose the absolute $A$ so $2 e^{-A/10}<1/100$. Fewer than $b/100$ blocks then lose over half of their qualifying pairs. Each surviving block has at least $s^2/(4k)$ pairs with a witnessed triple. There is no logarithm, since simultaneous success on every pair is unnecessary.

Consider every ordered increasing source and target triple satisfying the span and sampled-start conditions. The source list has $O(sk^2)$ entries and the target list has $O(k^3)$. Their product has $O(sk^5)$ entries. Congruent pairs of these triangles produce a direct isometry $g$ mapping each source anchor to its target. All such motions form a fixed library $\mathcal M$ of size

$$
                             f\ll s k^2 .                     \tag{1}
$$

Indeed, specifying the first two target anchors costs $O(k^2)$ possibilities, and the first source anchor costs $s$. In the increasing acute chain, the distance from that source anchor to later anchors strictly increases, giving at most one second source anchor of the prescribed length. Two ordered segments uniquely determine a direct rigid motion. Both triangles have positive signed area.

## 3. Elimination of noncongruent triangles

For fixed such triples $S=(a_i)$, $T=(b_i)$ and equalities $|p-a_i|=|q-b_i|$, $i=1,2,3$, subtracting two squared equalities from the first gives $q=D p+e$ for an invertible real linear map $D$ with positive determinant. The target differences span the plane, and the determinant sign is the common orientation of the triangles. Substitution in the first equality gives a polynomial in $p$ of degree at most two. If it vanishes identically, the indicated motion is an isometry and maps $a_i$ to $b_i$ (use the identities at $p=a_i$).

For a nonzero polynomial, if a line is a component, its zero set is on at most two lines, with at most four chain sites in total. If there is no line or positive-radius circle component, a single noncircular conic carries $O(n^{3/4})$ sites, by the degree-two distinct-distance theorem of Pach and de Zeeuw. It applies to a real algebraic curve containing neither a line nor a circle. The within-curve alphabet has size at most $n$. Empty, constant and singleton loci are harmless. Their two-curve theorem also implies that every circle containing more than $B_0 n^{3/4}$ sites has the same centre as every other such circle, for a sufficiently large absolute $B_0$. For two nonconcentric positive-radius circles, trim the two samples to equally many sites after removing their at most two shared points. Their cross-alphabet must then have size at least a constant times that common cardinality to the power $4/3$. Parallel and orthogonal line exceptions do not apply. Both specific inequalities are also in Factory's self-contained `conicBound` and `twoCirclesBound`. [Pach and de Zeeuw, Theorems 1.1–1.2](https://arxiv.org/abs/1308.0177) · [Factory's conic and circle bounds](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/proofs/erdos-132.R1.H2.lean#L4360-L4381)

If the polynomial contains a positive-radius circle it is a scalar multiple of its circle equation. Its homogeneous quadratic part is $I-D^TD$, hence $D=\tau Q$, $\tau>0$, $Q\in SO(2)$, $\tau\ne1$. Write $c_S,c_T$ and $r_S,r_T$ for the circumcentres and radii of the triangles. The linear equal-distance differences send $c_S$ to $c_T$, and give $b_i-c_T=\tau^{-1}Q(a_i-c_S)$: subtract two sites first and use uniqueness of circumcentres to identify the translation. Thus $r_T=r_S/\tau$. Substituting $q-c_T=\tau Q(p-c_S)$ in one original equality cancels the cross terms, giving $(1-\tau^2)|p-c_S|^2=r_T^2-r_S^2$. The exceptional circle for $p$ has radius exactly $r_T$. With one common centre and only $O(k^3)$ target triples, there are $O(k^3)$ possible exceptional large circles.

For all small loci, the ordered pair $(p,q)$ is determined by $p$ for each triple pair. Across all blocks, at most $O(sk^5n^{3/4})$ ordered pairs can be charged this way. For $n\gg(Ck^6)^4$ this is at most $b s^2/(10^5 k)$. Discard fewer than $b/100$ blocks losing more than $s^2/(100k)$ pairs this way.

For any $x\ge1$, Factory's circle-occupancy bound implies that every positive-radius circle has at most $n/x$ sites if $n\ge3840^3 x^{10}+4xt$, taking $x$ integral. Use $x=\lceil A_1 Ck^4\rceil$, with an absolute multiplier large enough that the union of the $O(k^3)$ exceptional circles contains at most $bs/(10^5 k)$ sites. In fewer than $b/100$ further blocks there are more than $s/(100k)$ such potential starting sites. In all remaining blocks their removal costs at most $s^2/(100k)$ pairs. A stronger previously recorded circle bound would give the same final exponent. [Factory's proved circle estimate](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/proofs/erdos-132.R1.H2.lean#L8758-L8768) · [Weighted circle-energy estimate](https://erdosproblems.ai/wiki/research/erdos_132/weighted_circle_energy)

There are now at least $s^2/(8k)$ ordered pairs $(p,q)$ in each surviving block with $q=g(p)$ for some $g\in\mathcal M$. This follows by choosing any sampled triple witness of a surviving pair: a noncongruent witness would have placed the pair in one of the removed classes.

## 4. Random bases and relative motions

In each surviving block, at least $m=\lfloor s/(32k)\rfloor$ starts $p$ have at least $m$ distinct such images in that block, since the total degree at smaller starts is less than $sm$ and the maximum degree is $s$. For distinct motions $g(z)=az+d$ and $h(z)=az+e$ of the same rotation, the displacement of their images is the fixed nonzero vector $d-e$. By chord uniqueness there is at most one block permitting it. Discard these blocks for the at most $f^2$ pairs of motions. Require $b\ge100 f^2$.

Choose independently, uniformly in each remaining block $i$, a base $p_i$ among its good starts (at least $m$). Fix for each possible choice a set $S_i\subset\mathcal M$ of $m$ motions with distinct images in $V_i$. Their rotation parts are pairwise distinct. Let $\mathcal F=\mathcal M^{-1}\mathcal M$, with size at most $f^2$. For every $g\ne h\in\mathcal F$ count the ordered block pairs $i\ne j$ with

$$
                           |p_i-g(p_j)|=|p_i-h(p_j)|.
$$

Condition on $p_j$. If its images differ, the perpendicular bisector contains at most two sites across all blocks, and conditional independence implies that the expected number of $i$ hitting it is at most $2/m$. The exceptional equation $g(p_j)=h(p_j)$ has at most one solution in the entire plane for distinct direct motions. Since blocks are disjoint, at most one $j$ can contain this solution, chosen with probability at most $1/m$. That event costs at most $b$ records. Summing over $j$ gives at most $3b/m$ expected records per motion pair. Some choice of bases therefore has $O(b k f^4/s)$ collision records in total.

Discard ordered block pairs with more than $ks$ records. The number discarded is $O(b f^4/s^2)$, at most $10^{-3}b^2$ once $b\gg f^4/s^2$. For an original admissible pair surviving this step, the distances $|p_i-h(p_j)|$ for $h\in S_i^{-1}S_j$ belong to the pair's alphabet, since $h=g_i^{-1}g_j$ and the images lie in $V_i,V_j$. In each distance fibre its size minus one is at most its number of unordered collisions. Thus

$$
                         |S_i^{-1}S_j|\le 2ks.               \tag{2}
$$

The surviving ordered pairs occupy all but $0.002b^2$ of the ordered pairs *between retained blocks*, absorbing the previous $10^{-4}b^2$ edge exceptions. There are at least $0.9b$ retained blocks. These estimates allow for the diagonal, already absent from admissible edges. A symmetric graph, if desired, uses both orders, losing at most twice the indicated error. The two conditions on $b$, using (1) and $b\ge n/(4Cs)$, follow from $n\gg C s^3 k^8$.

## 5. From a small product to sites on a circle

Identify a direct rigid motion with the element $(a,d)$ of $\operatorname{Aff}(\mathbb C)$ acting by $z\mapsto az+d$, where $|a|=1$. For a finite set of motions $S$, write $E(S)$ for the number of ordered solutions to $a^{-1}b=c^{-1}d$ in $S^4$ (the letters here denote whole motions). The same number counts $ac^{-1}=bd^{-1}$: either equation rearranges to an equality of the other form after a permutation of the four variables.

On an edge satisfying (2), Cauchy–Schwarz gives at least $m^4/(2ks)$ solutions to $a^{-1}b=c^{-1}d$ with $a,c\in S_i$ and $b,d\in S_j$. Rewriting this as $ca^{-1}=db^{-1}$ and applying Cauchy–Schwarz to the multiplicities of these two quotient multisets bounds this count above by $\sqrt{E(S_i)E(S_j)}$. Call a vertex high if $E(S_i)\ge m^4/(2ks)$. Every surviving edge has at least one high endpoint. If there are $z$ retained vertices that are not high, $z(z-1)\le0.002b^2$, so there are at least $0.8b$ high vertices for sufficiently large $b$.

The affine-energy theorem of Petridis, Roche-Newton, Rudnev and Warren over $\mathbb C$ gives

$$
 E(S)\ll v^{1/2}|S|^{5/2}+H|S|^2,
$$

where $v$ is the greatest number of points of $S\subset\mathbb C^2$ on any vertical complex line, and $H$ is the greatest number on any complex affine line. Here $v=1$ by the rotation filter, and characteristic zero imposes no size restriction. If $s\gg k^5$ then $m\gg k^4$ and the first term is at most half the high-energy threshold, since $m^4/(2ks)\gg m^3/k^2$. Consequently $H\gg m/k^2\gg s/k^3$. Such a line is nonvertical and has equation $d=\gamma a+\beta$. Its images of the base site are $a(p_i+\gamma)+\beta$. They are distinct, and hence form a subset of a *positive*-radius circle centred at $\beta$. Fix one such circle per high block. [Petridis–Roche-Newton–Rudnev–Warren, Theorem 2.1 of the arXiv version](https://arxiv.org/pdf/1911.03401)

Let $h=\lfloor c_0 s/k^3\rfloor$ with sufficiently small absolute $c_0>0$. On any admissible pair of high blocks with different chosen centres, their disjoint samples of size $h$ on the two nonconcentric circles give $h^4\ll(ks)^3$, by the two-circle estimate of Section 3. This is impossible for $s\gg k^{15}$. Among the high vertices a vertex has at most $10^{-4}b^2/(0.8b)$ originally inadmissible neighbours on average. Selecting a vertex of at most this degree, its chosen centre therefore serves at least $0.75b$ high vertices including itself. Choose exactly $h$ sites on its assigned circle from each of those blocks, in chain order. The resulting subchain has length $L\ge0.75bh\gg n/(Ck^3)$, uses only positive radii around one common centre $o$, and is a concatenation of constant-radius strings, each of length $h$. Its number of adjacent changes is at most $L/h$. No uniformity of the chosen radii across blocks is required.

## 6. The four-block interface

Write $\delta=\lceil A_2 C k^3\rceil$, with $A_2$ a sufficiently large absolute constant so that $2n\le\delta L$. Set $K=\lceil 10^6\delta\rceil$, $E=100K$. Require for every positive-radius circle that its number of sites is at most $2n/[4\cdot10^6(2E)\delta]$. Factory's bound with $x=\lceil4\cdot10^6(2E)\delta\rceil$ suffices under $n\gg(K\delta)^{10}+tK\delta$. This applies simultaneously to all radii in the selected subchain. Its distinct polar pairs are automatic from distinctness of the sites.

Here are the dyadic and corner steps, including the scale change needed for the exponent. On the first $N=2^{\lfloor\log_2 L\rfloor}>L/2$ selected sites, partition into consecutive equal dyadic blocks. At a given level call a block rich at threshold $a$ if some radius appears there at least $w/a$ times, where $w$ is its length. At the single root fewer than half the blocks are rich at threshold $E$ by the circle cap; at singletons all are rich. Take the last level before a crossing from fewer than half rich to at least half rich in the next finer level. If a child is rich at threshold $E$, its parent is rich at threshold $2E$. Since each parent has two children, at least half the parents are rich at $2E$. At least half the parents are dark at $E$ (each radius occupies fewer than $w/E$ sites). These two parent classes can overlap. Write $a$ for the number of parent blocks, so $aw=N$ and $L<2aw$. There are at least $10^6$ parent blocks. Indeed a rich parent's single radius contains at least $w/(2E)$ points, the global occupancy cap is at most $2n/[4\cdot10^6(2E)\delta]\le L/[4\cdot10^6(2E)]$, and $L<2aw$. Every dark parent has more than one radius, so contributes an internal change. Internal changes in disjoint blocks are disjoint, giving

$$
                   a/2\le L/h,\qquad w>h/4.                 \tag{3}
$$

Rank the distance labels on this retained acute subchain. The prior angular-corner estimate uses the polar identity for squared distances, so its label count on any two blocks is exactly the squared-distance cross-palette count. The nonnegative table weights have total at most $4L d$ with $d\le n$. Every separated nonfringe ordered pair whose cross-palette exceeds $Kw$ consumes at least $Kw^2$ padded weight; each weight is charged at most nine times. At most $9a$ pairs are in the fringe. Thus at most

$$
                 9a+36L n/(K w^2) <0.001a^2
$$

ordered pairs are inadmissible at this scale, using $L<2aw$, $n\le\delta L/2$, and the specified $a,K$. Choose $u,v$ uniformly and independently from the threshold-$2E$ rich parents and $i,j$ similarly from the dark parents. Each ordered pair among these variables has probability at most $4(0.001)$ of lying in the bad set, since a chosen class has at least $a/2$ elements. The union bound for $(u,v),(u,i),(u,j),(i,j)$ leaves a choice for which all four pairs are good. If distinctness of all four indices is desired, the six equality events cost an additional $12/a$. This recovers the earlier selection interface without requiring the earlier phase-table width condition. [Polar corner weights](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean#L4822-L4854) · [Dyadic crossing](https://github.com/lefttosolve2/open-math-agents/blob/732642cde2bef6a981abffefa46167d88aaa418f/proofs/erdos-132.R1.H2.lean#L7174-L7248)

These are exactly the four blocks of the companion incidence lemma. The lemma shows that $w\le A_3 K^{15}$ for an absolute $A_3$, using two single-radius anchors and an equal-distance quadruple count between the two dark blocks. Take $h>4A_3K^{15}$ to contradict (3). [Four-block proof](four-blocks.md)

## 7. Putting the scales together

All constants implicit above are absolute. Choose $C$ from the peeling bound, $k=\lceil10^7C\rceil$, $\delta=\lceil A_2 Ck^3\rceil$ and $K=\lceil10^6\delta\rceil$. The constants determining $c_0$ and $A_2$ in Section 5 are independent of all four parameters. Choose $s$ as the ceiling of a sufficiently large absolute multiple of $k^{15}+ k^3 K^{15}$, so (3) contradicts the four-block lemma. The scales in the target $t$ have degrees

| Variable | $C$ | $k$ | $\delta$ | $K$ | $s$ |
|---|---:|---:|---:|---:|---:|
| Degree | 2 | 2 | 8 | 8 | 126 |

The sample uses $O(k)$ target starts. Padded-weight multiplicities, dyadic boundary losses, and fractional sampling discard only absolute factors. The dyadic search tests a crossing and charges no factor of $\log L$. No logarithmic factor appears in the required ambient sizes.

| Requirement on $n$, up to an absolute constant | Degree in $t$ |
|---|---:|
| Palette and peeling bounds, $1+t^2$ | 2 |
| Enough blocks and integer rounding, $Cs$ | 128 |
| Small-conic charges, $(Ck^6)^4$ | 56 |
| Common-centre large exceptional circles, $(Ck^4)^{10}+t Ck^4$ | 100 |
| Final radial occupancy, $(K\delta)^{10}+tK\delta$ | 160 |
| Identical-rotation exclusions, $Cs^3 k^4$ | 388 |
| Relative-motion exclusions, $Cs^3 k^8$ | **396** |

Therefore $R(X)\le t$ forces $n\le A_4 t^{396}$ for an absolute $A_4$. Substituting $t=\max(2,R(X))$ proves the assertion. If one uses the earlier scale-room condition $s\gg\delta K^{15}$ in place of (3), its degree is $128$ and the same proof yields $1/402$. The earlier source-only bounds and a reproducible arithmetic check are recorded in [the prior-source audit](prior-rate.md) and [the executable arithmetic check](parameters.py).
