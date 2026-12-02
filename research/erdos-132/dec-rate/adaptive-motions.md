# Adaptive matching scales in the rare-distance estimate

For a finite planar set $X$ of $n$ sites let $R(X)$ count the positive distances occurring on at most $n$ unordered pairs. For all sufficiently large $n$,

$$
                             R(X)\ge c n^{1/83}
$$

with an absolute $c>0$. We prove a strengthened form of the convex inverse estimate underlying the earlier exponent $1/96$. The inputs from the earlier work are its convex-chain rank table, triangle-locus geometry, affine-energy bound, residual circle packing and four-block argument. We specify the modifications, including the absolute-error budgets in the iteration. The new estimate is a written proof. [Previous inverse theorem](../sharp/extremal.md) · [Short-triple and conic lemmas](../rate/compressed-anchors.md) · [Greedy circle packing](../new-motion/circle-packing.md) · [Four-block lemma](../rate/four-blocks.md)

## 1. Statement on a convex set

Let $Y$ have $m$ sites in strictly convex position, $d=1+D(Y)$, and $k$ a sufficiently large absolute multiple of $1+d/m$, rounded up. If $m\ge A k^{81/2}$ with $A$ sufficiently large and absolute, a circle contains $\gg m/k$ sites of $Y$. In fact we first find a circle with at least $B_0 d^{7/8}$ sites, for the fixed sufficiently large absolute $B_0$ in the circle amplification theorem. The latter theorem supplies $\gg m/k$ sites on a circle, just as in the previous proof. [Circle amplification](../sharp/extremal.md)

Choose $s=\lceil A_1 k^{13}\rceil$, where $A_1$ is fixed sufficiently large before $A$. Take the increasing, strictly turning quarter-chain of length $\ell\gg m$. Its $b=\lfloor\ell/(2s)\rfloor\asymp m/s$ blocks of $s$ sites consist of the first $s$ positions of each of the consecutive $2s$-point stretches. At most $10^{-4}b^2$ ordered block pairs are inadmissible, meaning they coincide or have more than $ks$ cross-distances. No three chain sites are collinear. Any fixed nonzero oriented difference is realized internally in at most one block. These are the previously proved geometric rank and chord bounds. [Rank budget and chord uniqueness](../rate/compressed-anchors.md)

Suppose all circles carry fewer than $B_0d^{7/8}$ sites of $Y$. For one extraction round, the observer sets are arbitrary residuals of size at least $s/2$ in at least $b/2$ blocks. Keep a full anchor block $P=(a_1,\ldots,a_s)$ with at most $10^{-4}b$ inadmissible partners and exclude its inadmissible partners. In any one admissible observer block the distances to the anchor form lists of length $s$, strictly monotone in the same orientation for all observers. Their union has size at most $ks$.

## 2. Selecting an overlap scale in each observer block

Summing the overlap of the two pinned lists over ordered pairs $p,q$ in one residual of size $y\ge s/2$ gives at least $y^2s/k$, by Cauchy–Schwarz. Discard overlaps no greater than $s/(16k)$. For the remaining pairs group the overlap $L$ into dyadic bins

$$
                 s/(2B)<L\le s/B,\qquad B=1,2,4,\dots,\quad B<16k .
$$

Let $P_B$ be the number of ordered pairs in the bin divided by $s^2$. Then $\sum_B P_B/B\gg 1/k$. Put

$$
          t_B=\max\{\min(k^{-3/4},B^2 k^{-5/4}),\ (B/k)^2\}.
$$

The sum $\sum_B t_B/B$ is $O(1/k)$. Split the first term at $B=k^{1/4}$, and use that the dyadic sums of $B$ up to a cutoff and of $1/B$ above a cutoff are geometric. The second term contributes $k^{-2}\sum_{B<16k}B=O(1/k)$. There is consequently a bin with $P_B\ge c_1t_B$ for an absolute $c_1>0$. Fix one such bin for each observer block. These choices precede all sampling. The fact that $t_B$ may exceed one near the last bin only affects the absolute choice of $c_1$.

For each bin occurring, draw two independent samples, each consisting of $\lceil A_2B\rceil$ uniformly chosen target starting indices in $[s]$, with replacement. These samples are shared by all blocks assigned to this bin. For a selected pair $p,q$, align the common list entries and form disjoint consecutive triples. The sum of source spans and the sum of target spans are each at most $s$. Thus there are at least $c_2s/B$ triples, each of source and target span at most $100B$, with distinct target starts. The constants can be chosen uniformly since $s/B$ is large. Fix such a family for every selected pair.

A triple either comes from a pair of noncongruent triangles, or records a unique direct motion carrying its three source anchors to its target anchors and $p$ to $q$. The following three uniform alternatives explain the extra benefit of the samples.

* If some single motion accounts for at least one eighth of the fixed triples, choose that motion for the pair. With probability at least $1-\eta$ it is seen in the first sample. Moreover it sends $\gg s/B$ distinct anchor sites to anchor sites, because the source and target triples are disjoint.
* Otherwise, if at least one quarter of the triples are noncongruent, the first sample sees such a triple with probability at least $1-\eta$.
* In the remaining case the congruent triples form motion classes each smaller than one eighth of the total, while their union has more than three quarters of it. Two disjoint subfamilies of motion classes can each be chosen to contain at least one quarter of all triples (greedily stop the first collection when it first reaches a quarter). With probability at least $1-\eta$ the two samples meet the respective subfamilies, hence see two different motions both taking $p$ to $q$.

Here $\eta>0$ is any fixed small absolute constant, obtained by increasing $A_2$. A failure means the relevant event for the pair's assigned alternative was missed. For each block, its expected fraction of failures among its selected pairs is at most $\eta$. Therefore one joint choice of all samples has at most $b/100$ blocks losing more than half of their selected pairs, by averaging the fractions and taking $\eta<1/200$. Fix those samples.

For a given $B$, the short source triples number $O(sB^2)$ and the sampled short target triples number $O(B^3)$. The library $\mathcal M_B$ of direct motions from congruent triangles among these choices has cardinality $f_B\ll sB^2$. Indeed the first two target anchors cost $O(B^2)$ choices, and for each first source anchor the later second source anchor of the requisite length, if present, is unique by strict monotonicity on the increasing chain. Both triangles have the same orientation. Hence a prescribed ordered pair of segments gives at most one direct motion.

## 3. Charging the unwanted certificates

We discard a small absolute fraction of blocks so that all remaining blocks have $\gg s^2t_B$ ordered pairs with a sampled motion in $\mathcal M_B$ that sends $p$ to $q$ and maps $\gg s/B$ anchors into the anchor. All implied constants are independent of $B$. Here are the details.

For each of the $O(sB^5)$ pairs of short triangles, two squared-distance differences determine $q$ uniquely as an affine function of $p$. In the noncongruent case the third equality cuts out a nonzero quadratic locus for $p$. A line component gives at most four chain sites. A conic without line or circle component gives $O(d^{3/4})$ sites, by the degree-two distinct-distance bound. Any circle with more than a sufficiently large absolute multiple of $d^{3/4}$ sites has the same centre as all others of that size, by the nonconcentric two-circle distance bound. If a noncongruent triangle pair has such a circle locus, its radius is the circumradius of the target triangle. Thus there are at most $O(B^3)$ possible large exceptional circles for this bin, each containing fewer than $B_0d^{7/8}$ sites under our supposition. These are exactly the earlier conic-locus lemmas applied to the bin's lists. [Triangle-locus proof](../rate/compressed-anchors.md) · [Pach–de Zeeuw](https://arxiv.org/abs/1308.0177)

For a single bin, all small loci cost $O(sB^5 d^{3/4})$ possible pairs across the disjoint observer blocks, since $p$ determines $q$ for each locus. All large circular loci cost $O(B^3d^{7/8})$ possible starting sites, each costing at most $s$ pairs. Finally, two distinct direct motions taking the same $p$ to the same $q$ agree at at most one point of the plane. Hence the double-motion alternative costs at most $f_B^2$ ordered pairs globally for this bin.

The number of blocks where any of these charges consumes over a sufficiently small fixed multiple of $s^2t_B$ pairs is bounded by an absolute multiple of

$$
 {d^{3/4}\over s}\sum_B{B^5\over t_B}
 +{d^{7/8}\over s}\sum_B{B^3\over t_B}
 +\sum_B{B^4\over t_B}.
$$

For $j=3,4,5$, the dyadic sum $\sum_B B^j/t_B$ is $O(k^j)$ because $t_B\ge (B/k)^2$. Thus these deletions cost fewer than $b/100$ blocks, provided

$$
                  m\gg k^5d^{3/4}+k^3d^{7/8},
                  \qquad b\gg k^4.                            \tag{1}
$$

All constants can be increased to achieve any specified small absolute deletion fraction. After excluding the discarded certificates and sampling failures, only the first alternative with its sampled, anchor-rich motion is needed. A degree count gives at least $c_3s t_B$ possible bases $p$ per retained block, each having at least $c_3s t_B$ distinct such images $q$ in its residual. Choose one sampled, anchor-rich motion for each image.

If two library motions have the same rotation but different translations, their images of a common base differ by a fixed nonzero vector. They can act together into at most one block by chord uniqueness. In each bin discard blocks having more than $c_3s t_B/4$ such potential motion pairs. The total discarded is $O(\sum_B f_B^2/(s t_B))=O(sk^4)$, negligible for $b\gg sk^4$. On each surviving star, delete one motion per conflicting pair; a fixed fraction of its distinct images survives with pairwise distinct rotations. At this point at least $0.45b$ blocks may be retained by taking the loss constants as above.
## 4. Energy from the anchor at the smaller overlap scales

For $B\le k^{1/4}$, take any one surviving base in the block and $v\asymp s t_B$ motions $S$ in its star; all rotations are distinct. All $g\in S$ satisfy $|P\cap gP|\gg s/B$. For $z$ in the group of direct Euclidean motions write $w(z)=|P\cap zP|$. We need the elementary estimate

$$
                        \sum_{z:\,w(z)\ge2} w(z)^2\ll s^3 .     \tag{2}
$$

To see this, each ordered pair of distinct source sites and each ordered pair of distinct target sites of the same length determine exactly one direct motion taking the source pair to the target pair. Thus $\sum_z w(z)(w(z)-1)$ is the number of oriented equal-distance quadruples with positive distance. Let $n_{p,r}$ count the sites of $P$ at distance $r>0$ from $p\in P$. Cauchy–Schwarz bounds that number by $s\sum_{p,r}n_{p,r}^2$. The terms $\sum n_{p,r}(n_{p,r}-1)$ count ordered isosceles triples. Each ordered base pair has at most two possible apices on its perpendicular bisector, by the no-three-collinear property. Also $\sum n_{p,r}\le s^2$, proving (2). This standard general-position equal-distance energy bound also follows from Lefmann and Thiele. [*Point sets with distinct distances*](https://doi.org/10.1007/BF01299744)

For $x\in P$ count $g\in S$ with $x\in gP$. The sum of these counts is $\gg vs/B$. Cauchy–Schwarz gives

$$
 \sum_{g,h\in S} w(g^{-1}h)
   =\sum_{g,h\in S}|gP\cap hP|\gg v^2s/B^2 .
$$

Terms with $w<2$ cost at most $v^2$, which can be absorbed as $s\gg B^2$. Apply Cauchy–Schwarz again, to the multiplicities of $g^{-1}h$ against $w$, using (2). The group energy of $S$ satisfies

$$
                    E(S)\gg {v^4\over s B^4}.                  \tag{3}
$$

Consider the set of coefficient pairs $(a,e)\in\mathbb C^2$ for the motions $z\mapsto az+e$. Vertical multiplicity is one. The affine-energy theorem gives $E(S)\ll v^{5/2}+H v^2$, where $H$ is its maximum complex affine-line cardinality. The first term is negligible relative to (3). In fact $v\gg s B^2/k^{5/4}$ gives $v^{3/2}/(sB^4)\gg \sqrt{s}/(B k^{15/8})\gg1$. Thus

$$
                       H\gg v^2/(s B^4)\gg s/k^{5/2}.
$$

A line containing these motions has equation $e=\gamma a+\beta$. Their distinct images of the base $p$ lie on a circle centred at $\beta$ of positive radius $|p+\gamma|$, since $|a|=1$. Every retained block in this range therefore yields such a circle with $\gg s/k^{5/2}$ sites in its residual. [Petridis–Roche-Newton–Rudnev–Warren, Theorem 2.1](https://arxiv.org/abs/1911.03401)

## 5. Counting productive collisions at the larger overlap scales

If at least $0.20b$ retained blocks are in the preceding range, use those as the circle-bearing family. Otherwise at least $0.25b$ retained blocks have $B>k^{1/4}$, for which $t_B\ge k^{-3/4}$. Work only on this latter collection. In each block $i$ there are $\gg s t_{B_i}$ candidate bases. Fix, for each candidate, exactly $u=\lfloor c_4 s k^{-3/4}\rfloor$ motions with distinct rotations and distinct images, with $c_4>0$ chosen small. Choose each base $p_i$ independently and uniformly from its candidates, with resulting motion set $S_i$.

For fixed $j$, condition on $p_j,S_j$. When the left block is of bin $B$, all its productive relative motions belong to $F_{j,B}=\mathcal M_B^{-1}S_j$, with $|F_{j,B}|\le f_B u$. For $g,h\in F_{j,B}$ whose images of $p_j$ differ, the perpendicular bisector of those images hits at most two sites of the entire chain. The expected number of left blocks $i\ne j$ of bin $B$ whose independent base lies on it is therefore $O(1/(s t_B))$. Summing over the bins and unordered motion pairs gives, per $j$,

$$
   O\left(\sum_B { f_B^2 u^2\over s t_B}\right)
                    = O(s k^4u^2).                             \tag{4}
$$

A productive collision comes from two distinct elements $g,h\in S_i^{-1}S_j$ giving $|p_i-g(p_j)|=|p_i-h(p_j)|$. If $g(p_j)=h(p_j)$, their inverses must have different images of $p_i$: otherwise uniqueness of the common image would force $p_i=g(p_j)$, which identifies outputs in two disjoint blocks. Thus inverse-pair reversal charges this collision injectively to a regular one in the reverse orientation. This is the deterministic collision lemma of the preceding inverse theorem and applies even when the reverse left block uses a different bin. [Proof and Lean check](../sharp/extremal.md)

There are bases for which at most $O(b s k^4 u^2)$ productive collisions occur by (4). Discard ordered block pairs with more than $ks$ records. The loss is at most $O(b k^3u^2)\le0.001b^2$ if

$$
                              b\gg s^2 k^{3/2}.                 \tag{5}
$$

On every surviving originally admissible pair, its palette has at most $ks$ labels, and its productive relative motions have at most $ks$ collisions. Thus $|S_i^{-1}S_j|\le2ks$. In particular the mixed energy is at least $u^4/(2ks)$. Cauchy–Schwarz, after rewriting $g^{-1}h=g'^{-1}h'$ as $g'g^{-1}=h'h^{-1}$, bounds this by $\sqrt{E(S_i)E(S_j)}$. Every good edge consequently has an endpoint of energy at least $u^4/(2ks)$. Non-high vertices span at most $0.002b^2$ ordered pairs including the admissibility losses, hence number fewer than $0.05b$ for large $b$. At least $0.19b$ high vertices remain. The same affine-energy estimate now gives

$$
                      H\gg {u^2\over ks}\gg s/k^{5/2}.
$$

Indeed $u^{3/2}/(ks)\gg\sqrt{s}/k^{17/8}\gg1$. Each high block hence has that many sites on a positive-radius circle in its residual, exactly as in Section 4.

## 6. Packing the common centre and bounding the crossing width

Either branch supplies at least $0.19b$ blocks with $\gg s/k^{5/2}$ selected residual sites on one circle per block. Two of their circles at different centres must satisfy $(c_5s/k^{5/2})^4\ll(ks)^3$ if their blocks are admissible, by Pach and de Zeeuw. This is impossible for $s\ge A_1 k^{13}$ with $A_1$ sufficiently large. A vertex of low inadmissible degree therefore gives at least $0.15b$ blocks with a common centre. This reasoning is uniform over all residuals used in a round.

The original greedy packing now works, selecting a fixed $\lfloor c_5s/k^{5/2}\rfloor$ fresh sites in each of the returned blocks. Each new common-centre family shares its centre with the first family since their ordered product has size at least $(0.15b)^2>10^{-4}b^2$. At termination over half the blocks are at least half covered. The total number of rounds is $O(k^{5/2})$, so there are at most $q=O(k^{5/2})$ covered radii in each block. For an admissible pair of filled blocks, the unequal-radius energy for covered subsets is

$$
 O(q^{4/3}s^{8/3}+q^2 s^2)
       =O(k^{10/3}s^{8/3}+k^5s^2).
$$

For sufficiently large $A_1$ this is less than an arbitrarily small fixed multiple of $s^3/k$. The same-type energy over the sites of one block whose groups have size below $\varepsilon s/k$ is at most $4\varepsilon s^3/k$. Cauchy–Schwarz on the at most $ks$ labels then implies that those small groups cover fewer than $s/4$ sites (choose $\varepsilon$ sufficiently small). Thus a constant fraction of the $b$ blocks each supply exactly $\lfloor s/4\rfloor$ sites on $O(k)$ common-centre radii, in their original order. This step uses the full weighted equal-distance count for distinct unordered radial types, including swapped ones. [Details of the packing and weighted count](../new-motion/circle-packing.md)

Concatenate those chunks. Their total length is $\gg m$. The dyadic crossing, rank table, palette bounds, and rich/dark selection from the previous proof apply with $K\asymp k$ (take a sufficiently large multiple) and the circle cap $B_0d^{7/8}\ll m/k$. They give windows of length $w$, two dark windows with at most $Kw$ cross-distances, and two rich anchors in the four-block pattern. Darkness means every individual group has size less than $w/(100K)$. The previous four-block theorem gives $w\le C_6 K^{15}$. Each dark window crosses a boundary between chunks, as a single chunk uses $O(k)\le100K$ radii. By the disjoint half-dark window count at the crossing, $w\ge c_6s$.

Every window of length $w$ meets at most $2+w/\lfloor s/4\rfloor$ chunks. Hence the number of radii occurring per window is at most $q'\le C_7 k w/s$. The total energy on the selected dark–dark edge is at least $w^3/K$. Its same-type energy is at most $4w^3/(100K)$. Sum the unequal-type bound across its $q'$ groups per side; relative to the energy lower bound it costs at most

$$
 C_8\big[K(q')^{4/3} w^{-1/3}+K(q')^2/w\big]
 \le C_9\big[k^{7/3}w/s^{4/3}+k^3w/s^2\big].
$$

Since $w\le C_6K^{15}\ll k^{15}$, both terms are smaller than $1/4$ by $s\ge A_1k^{13}$ and sufficiently large $A_1$. This contradicts the energy lower bound, so the assumed circle cap must fail. All constants fixing the variation, sampling, packing and four-block bounds are chosen before $A_1$.

## 7. Exponents

Assume $m\ge A k^{81/2}$ and use $d\ll km$. The thresholds spent in the proof are as follows. Multiplicative constants are absorbed by increasing $A$.

| Requirement | Sufficient power for $m$ in $k$ |
|---|---:|
| Small conic charges, $m\gg k^5d^{3/4}$ | $23$ |
| Exceptional circles, $m\gg k^3 d^{7/8}$ | $31$ |
| Double-motion and rotation conflicts, $b\gg sk^4+k^4$ | $30$ |
| Regular productive collisions, $b\gg s^2k^{3/2}$ | $81/2$ |
| Dyadic global cap, $m\gg k d^{7/8}$ | $15$ |

This proves the convex inverse claim in Section 1. In particular, if an ambient $n$-point set has $D(X)\le n$ and a strictly convex subset of size $m\ge A' n^{81/83}$, then the same macroscopic-circle conclusion as in the previous extremal theorem holds. To check its amplification quantitatively, apply the convex inverse to the subset to get $\gg m/k\gg m^2/n$ concyclic sites (with $k$ replaced by a sufficiently large multiple of $1+(n+1)/m$ if necessary). For such $m$, $m^2/n\gg n^{79/83}\gg n^{7/8}$, so the circle amplification applies again to $X$, yielding a circle of $\gg n$ ambient sites and at most $O(1)$ rich distances. Here the last amplification uses the weighted unequal-type energy as in the earlier theorem. [Ambient amplification](../sharp/extremal.md)

For the unrestricted rate let $t=\max(2,R(X)+1)$. If $n$ is smaller than a fixed multiple of $t^2$ there is nothing to show. Otherwise convex peeling gives a strictly convex subset of size $m\gg n/t^2$ and $D(X)+1\le n$, as in the earlier rate proof. If $n\ge A''t^{83}$ then $m\ge A'n^{81/83}$, so all but $O(1)$ ambient labels are rare and a circle contains $\gg n$ ambient sites. Pinning at one of its sites gives $\gg n$ labels; thus $R(X)\gg n$ in this case. In the complementary range $n<A''t^{83}$ the asserted $R(X)\gg n^{1/83}$ follows directly for sufficiently large $n$. The finite question at every $n\ge5$ remains separate. [Peeling and final implication](../sharp/extremal.md)
