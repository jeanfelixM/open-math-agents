# Packing concentric circles across the observer blocks

The motion argument of the preceding manuscript produces many circular subsets. Iterating it on the as-yet uncovered sites gives a stronger conclusion: a positive fraction of the original blocks each have a positive fraction of their sites on $O(k)$ circles about a single common centre. The selected sites can retain their original order. This removes the loss of $k^3$ in the density passed to the final scale argument. With the earlier four-block lemma it gives $R(X)\gg n^{1/108}$. [Preceding manuscript](../rate/compressed-anchors.md) · [Four-block incidence lemma](../rate/four-blocks.md)

## 1. Statement

Use the notation of Sections 1–5 of the preceding manuscript. Thus $X$ has $n$ sites, at most $t$ rare distances, and an acute chain of length at least $n/C$ with $C=4(4(t+1)-3)(t+1)$. Fix $k=\lceil 10^7C\rceil$. Each of the $b=\lfloor\ell/(2s)\rfloor$ central blocks $V_i$ has $s$ sites, and the number of ordered block pairs that are inadmissible (coincident or with more than $ks$ cross-distances) is at most $10^{-4}b^2$.

There are absolute constants $A,a>0$ with the following property. Suppose

$$
s\ge A k^{15},\qquad
n\ge A\big[Cs^3 k^8+(Ck^6)^4+(Ck^4)^{10}+tCk^4\big].
\tag{1}
$$

There is a point $o$ and at least $b/3$ blocks such that in each of these blocks one can choose exactly $\lfloor s/4\rfloor$ sites on at most $ak$ positive-radius circles about $o$. The lists of radii may depend on the block. The constants $1/3,1/4$ are convenient fixed choices.

## 2. Uniformity under removal of sites

We first verify the needed one-round consequence with full block palettes fixed. Let $\mathcal B$ be any collection of at least $b/2$ of the blocks. For each member fix an arbitrary residual set $Y_i\subseteq V_i$ with $|Y_i|\ge s/2$. Under (1), there are at least $b/4$ distinct members and, in each of their residual sets, $h=\lfloor c_0s/k^3\rfloor$ sites of a positive-radius circle. These circles all have one centre. The absolute $c_0>0$ is independent of every preceding choice of residuals.

Here are the changes in the argument of Sections 1–5. Keep the original anchor block $A$ of full size $s$ and ignore it as an observer. The original anchor has at most $10^{-4}b$ inadmissible partners globally. For a residual set of $y\ge s/2$ observers, the sum of the pinned-list intersection sizes over its ordered observer pairs is at least $y^2s/k$. Consequently at least $y^2/(2k)\ge s^2/(8k)$ pairs have at least $s/(2k)$ matches. The disjoint short triples of a qualifying pair are unchanged. Sampling $O(k)$ target starts and averaging *each residual block's fraction of witnessed qualifying pairs* retains half the qualifying pairs except in fewer than $b/100$ blocks.

The number of possible short noncongruent triangle pairs remains $O(sk^5)$ and the motion library has size $f=O(sk^2)$. The charge for all small conics and circles is $O(sk^5 n^{3/4})$ ordered pairs across the entire original family. The union of the exceptional large circles has $O(k^3)n/x$ sites, with $x=\lceil c_1Ck^4\rceil$ for a large absolute multiplier. The conditions in (1) allow these two bounds to be at most $b s^2/(10^7k)$ and $bs/(10^7 k)$, respectively. Removing blocks exceeding $s^2/(10^4 k)$ such pair charges or $s/(10^4 k)$ such site charges costs fewer than $b/100$ blocks per condition. The remaining residual sets have at least $s^2/(32k)$ certified motion pairs. Each has at least $m=\lfloor s/(128 k)\rfloor$ good choices of base having at least $m$ distinct images in that same residual set.

Equal rotation exclusions remove at most $f^2<b/100$ blocks. On the surviving residuals, draw independent uniform good bases. Each pair of distinct relative motions contributes at most $3b/m$ expected evaluation collisions, by the original bisector and fixed-point argument. Thus after fixing the bases at most $0.001b^2$ ordered pairs exceed $ks$ collisions, by (1). Each other admissible pair has product cardinality at most $2ks$. At least $0.44b$ vertices remain. The vertices with energy below $m^4/(2ks)$ span no surviving edges, so at most $0.04b$ such vertices can remain (including the diagonal fringe, for sufficiently large $b$). The affine-energy theorem and vertical multiplicity one give at least $c_0s/k^3$ sites on a circle in each high-energy residual. All these sites really are images in its residual, because that is where the stars were chosen. [Affine-energy theorem](https://arxiv.org/pdf/1911.03401)

Two chosen circles from an originally admissible pair of high vertices must have the same centre: otherwise the equal-size disjoint samples on nonconcentric circles give $h^4\ll(ks)^3$, contrary to $s\ge A k^{15}$ for $A$ sufficiently large. Among at least $0.40b$ high vertices choose one having at most $10^{-4}b^2/(0.40b)$ bad partners there. At least $b/4$ high vertices have its centre. This proves the claimed one-round extraction. All estimates are deterministic existence statements for *every* family of sufficiently large residuals, so repeated application requires no simultaneous high-probability event or union bound over rounds. [Two-circle distinct-distance estimate](https://arxiv.org/abs/1308.0177)

## 3. A covering on one centre

Initially all sites are uncovered. While at least $b/2$ blocks still have at least $s/2$ uncovered sites, apply the one-round extraction to those uncovered subsets. Mark exactly $h$ new sites in each of $b/4$ or more returned blocks. Each round covers at least $bh/4$ new sites, and the blocks contain $bs$ sites in total, so there are at most $4s/h=O(k^3)$ rounds.

All rounds share one centre. Compare the first round's family of at least $b/4$ witnesses to any later round's family of at least $b/4$ witnesses. Their ordered Cartesian product has at least $b^2/16$ entries, whereas fewer than $10^{-4}b^2$ ordered pairs are originally inadmissible, including repeated blocks. For at least one cross-pair the two samples have at most $ks$ cross-distances. The same nonconcentric circle theorem forces their centres to agree. At termination more than $b/2$ blocks have over $s/2$ covered sites, with at most $q\le A_0k^3$ circles in any such block. All circles involved have positive radii.

## 4. Concentrating the covered sites on $O(k)$ radii

Call the preceding blocks filled. All but $0.01b$ filled blocks have a distinct originally admissible filled partner: for one with no such partner there are more than $b/2$ bad ordered pairs, including the diagonal, whereas the global bad budget is $10^{-4}b^2$. Fix such an admissible pair of filled blocks. In the first block let $P$ consist of its covered sites whose covered radius group has fewer than $\varepsilon s/k$ members; take $Q$ to consist of all covered sites of the second block. We claim $|P|<s/4$ when $\varepsilon$ is an appropriately small absolute constant.

If $|P|\ge s/4$ and $|Q|>s/2$, the $|P||Q|$ ordered cross-edges use at most $ks$ lengths. The sum of squares of the label multiplicities is at least $s^3/(64k)$. To upper-bound it, compare two ordered edges with equal length. For fixed first edge and fixed label, requiring the second edge to have the same unordered radius pair permits at most two ordered radius types. Every contributing second edge starts in $P$. For a fixed $P$ endpoint there are at most two opposite endpoints of a given positive radius and given distance, by intersecting two circles with distinct centres. (The first endpoint has positive radius.) There are consequently at most $4\varepsilon s/k$ choices altogether for the second edge with the same unordered radius pair, even when the labels of its ordered radii are reversed. This part of the energy is at most $4\varepsilon s^3/k$.

For differing unordered pairs of radii, the equal-distance equation is a nondegenerate translated cosine equation. If the four concerned group sizes are $a_i,b_j,a_{i'},b_{j'}$, the uniform incidence bound gives

$$
O\big[(a_i b_j a_{i'} b_{j'})^{2/3}+a_i a_{i'}+b_j b_{j'}\big].
$$

Summing and applying Hölder, with at most $q=O(k^3)$ groups in each block, bounds this part by

$$
O(q^{4/3}s^{8/3}+q^2s^2)
=O(k^4s^{8/3}+k^6s^2).
$$

Choose $\varepsilon<1/1024$ and then $A$ in (1) sufficiently large. The upper bound is smaller than the energy lower bound, which proves the claim. This energy estimate applies the incidence bound from the end of the earlier four-block argument; the groups may differ between the blocks and equal radii within one type are permitted. [Equal-distance quadruple count](../rate/four-blocks.md) · [Weighted chord energy](https://erdosproblems.ai/wiki/research/erdos_132/weighted_circle_energy)

The covered groups of size at least $\varepsilon s/k$ therefore account for at least $s/4$ sites. There are at most $k/\varepsilon$ such groups per block. Choosing $\lfloor s/4\rfloor$ of their sites in each of at least $b/3$ blocks proves the stated interface.

## 5. The dyadic consequence

In the original chain order concatenate these chosen sites. This is an acute subchain of length $L\gg bs\gg n/C$, in consecutive chunks of length $d=\lfloor s/4\rfloor$ each supported on at most $k/\varepsilon$ radii about $o$. Choose the parameters in Section 6 of the earlier proof with $\delta\asymp C$ large enough that $2n\le\delta L$, and $K\asymp k$ large enough that $K\ge10^6\delta$ and $100K\ge k/\varepsilon$. The final occupancy cutoff is $O((K\delta)^{10}+tK\delta)$.

At the dyadic crossing, half the disjoint windows of length $w$ are dark: every radius group there has fewer than $w/(100K)$ sites. Every such window must meet the interior of a boundary between two retained chunks, since a window in a single chunk has a group of size at least $w/(100K)$. If there are $a'$ windows, the number of dark windows is at most $L/d$, so $a'/2\le L/d$. Since $L<2a'w$ at the crossing, $w>d/4$. The preceding four-block incidence estimate gives $w\ll K^{15}$. Choose $s$ as a sufficiently large absolute multiple of $k^{15}$ to contradict this inequality.

Here $C,k,K,\delta$ have degree $2$ in $t$, and $s$ has degree $30$. In (1), the four respective degrees are $108$, $56$, $100$ and $11$. The final occupancy cutoff has degree $40$. Hence $R(X)\le t$ forces $n\ll t^{108}$. The plane and multiplicity convention are unchanged from the previous theorem. This is a written quantitative proof, with its earlier geometric inputs linked above.
