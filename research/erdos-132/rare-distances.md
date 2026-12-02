# Nearly linearly many rare distances in planar sets with small doubling

Let $\mu_A(r)$ count the unordered pairs of distinct points of $A$ at Euclidean distance $r$. Erdős and Pach asked how many distances of an $n$-point planar set have $1\le\mu_A(r)\le n$. Here is a quantitative result under a structural hypothesis. For every fixed $K$, if $|A+A|\le K|A|$, the number of such distances is at least

$$
n\exp\!\left(-C_K\frac{\log n}{\log\log n}\right)
$$

for all sufficiently large $n$. An $m$-by-$m$ square grid has bounded doubling and at most $O(n/\sqrt{\log n})$ distinct distances in total, so a uniform positive multiple of $n$ is impossible for this class. The same lower bound, with a different constant, holds for arbitrary subsets of polynomial-side integer grids and for small-doubling sets augmented by up to $n^{1-\varepsilon}$ arbitrary sites, for every fixed $\varepsilon>0$. [Erdős problem 132 and prize wording](https://www.erdosproblems.com/132) · [Clemen, Dumitrescu and Liu, *On multiplicities of interpoint distances*](https://arxiv.org/abs/2505.04283)

## A bound that holds for every point set

For each positive radius $r$, let $m_A(r)$ be the number of different displacement vectors in $A-A$ of length $r$, identifying $v$ with $-v$. Write $M=\max_r m_A(r)$. This counts directions at a given length. The multiplicity $\mu_A(r)$ can be much larger, since many endpoint pairs can give the same vector.

Fix an integer $2\le t\le\lfloor n/2\rfloor$. For a unit vector $u$, put the scalar projections of the points onto $u$ in increasing order $p_1(u)\le\cdots\le p_n(u)$. Define

$$
W_t=\max_{|u|=1}\big(p_{n-t+1}(u)-p_t(u)\big).
$$

The maximum exists because order statistics of finitely many continuous functions are continuous. We claim that

$$
\sum_{r>W_t}\mu_A(r)\ \ge\ t(t-1),
\qquad
\mu_A(r)\ \le\ 2(t-1)m_A(r)\quad (r>W_t).
\tag{1}
$$

For the second inequality, orient one displacement $v$ of length $r$ and take $u=v/r$. If $y-x=v$, the two projections differ by $r>W_t$. Thus the projection of $x$ is strictly less than $p_t(u)$ or that of $y$ is strictly greater than $p_{n-t+1}(u)$. Each strict tail contains at most $t-1$ sites, even when projections tie. Given $v$, either endpoint determines the other. Sum over the unsigned vectors, with one orientation fixed for each.

For the first inequality choose $u$ attaining $W_t$. The bottom $t$ and top $t$ sites, with ties ordered arbitrarily, are disjoint. Each of the $t^2$ cross pairs has projected separation at least $W_t$. Equality of its Euclidean distance with $W_t$ requires the displacement from bottom to top to be exactly $W_tu$. Each bottom point has at most one such partner. At least $t(t-1)$ pairs have distance strictly greater than $W_t$. This proves (1).

Consequently at least $t/(2M)$ distinct radii have multiplicity between $1$ and $2(t-1)M$. In particular, if $M\le n/4$, taking $t=\min(\lfloor n/2\rfloor,\lfloor n/(2M)\rfloor+1)$ gives at least $n/(8M^2)$ distances of multiplicity at most $n$. The two inequalities in (1) hold in every Euclidean dimension.

## An obstruction for unrestricted point sets

There are at least $c\,t/\log(2t)$ distinct radii above $W_t$ in the plane, regardless of $M$, for an absolute $c>0$. Indeed, apply the Guth–Katz bound on equal-distance quadruples just to the $2t$ selected sites. Write $h_r$ for the number of cross pairs strictly beyond $W_t$ at radius $r$. Then $\sum h_r\ge t(t-1)$ and $\sum h_r^2\le C t^3\log(2t)$. Cauchy–Schwarz gives the stated count. The per-radius bound in (1) still holds in the *whole* configuration. [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

In particular, when $M\le n/4$, there are at least

$$
c'\frac{n/M}{\log(2+n/M)}
$$

rare distances, using the same $t$ as just after (1). A more informative conclusion uses the individual $m_A(r)$. If $A$ has only $h$ rare distances, then for **every** $2\le t\le n/2$, at least

$$
\max\left(0,\left\lceil c\,t/\log(2t)\right\rceil-h\right)
$$

different circles centered at zero in $A-A$ have more than $n/(2(t-1))$ unsigned displacement types each. In particular any family with bounded $h$ would need a circle carrying a positive fraction of $n$ different unsigned displacements. The fraction may depend on the bound for $h$. This is a geometric necessity and does not on its own rule out that family.

## Bounding a circle of displacements

Identify the plane with $\mathbb C$. Suppose $A$ is contained in a translate of a generalized arithmetic progression with $d$ generators $g_i$ and integer coefficient ranges of length at most $L$. All differences $z$ and all their conjugates $\bar z$ belong to a single progression with generators $g_i,\bar g_i$ and coefficient intervals $[-L,L]$. Its rank is at most $2d$.

Chang's factorization bound says that, in a complex progression of fixed rank $D$ with coefficient intervals of length $O(L)$, the number of factorizations of a fixed nonzero complex number into two elements of the progression is at most $\exp(C_D\log L/\log\log L)$ for sufficiently large $L$. The bound counts distinct values, is uniform in the generators, and applies to nonproper progressions. A factorization convention that ignores order only introduces a factor of two. For $r>0$, use $r^2=z\bar z$. Distinct $z$ give distinct ordered factorizations. This bounds $m_A(r)$ uniformly in $r$. [Chang, Proposition 3 and Remark 1](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf#page=3)

If $d$ is fixed and $L\le n^c$ for fixed $c$, increase constants to write this bound as

$$
U=\exp\!\left(C_{d,c}\frac{\log n}{\log\log n}\right).
$$

The projection result gives at least $n/(8U^2)$ rare distances once $n$ is sufficiently large. The proof also gives a multiplicity profile. For every fixed $0<\alpha\le1$, at least $n^\alpha\exp(-O_{d,c}(\log n/\log\log n))$ distances have multiplicity at most $n^\alpha$, by taking $t=\min(\lfloor n/2\rfloor,\lfloor n^\alpha/(2U)\rfloor+1)$.

If $|A+A|\le Kn$, the Green–Ruzsa structure theorem supplies a proper coset progression containing $A$ of rank bounded in terms of $K$ and size $O_K(n)$. The additive group $\mathbb C$ has no nontrivial finite subgroup, so this is a progression. Properness bounds each side length by its size. This proves the claimed result. It also applies directly to sets in polynomial-side boxes of fixed rank, regardless of the doubling of the subset. In particular a polynomial-side square integer grid uses just the two generators $1,i$. [Green and Ruzsa, *Freiman's theorem in an arbitrary abelian group*](https://arxiv.org/abs/math/0505198)

## Three pinned spectra suffice

There is a second criterion stated entirely with distances. Suppose three noncollinear sites $a_0,a_1,a_2$ have pinned squared-distance sets

$$
D_i=\{|x-a_i|^2:x\in A\}
$$

satisfying $|D_i+D_i|\le K|D_i|$ for each $i$. Then $A$ has the same $n\exp(-C_K\log n/\log\log n)$ lower bound. The pins may even be external to $A$.

Indeed, each $D_i$ lies in a fixed-rank real progression of side length $O_K(n)$. For $i=1,2$,

$$
2\langle x-a_0,a_i-a_0\rangle
=|x-a_0|^2-|x-a_i|^2+|a_i-a_0|^2.
$$

Thus the two scalar coordinates on the left lie in translates of sums of two fixed-rank progressions. The two linear functionals are independent. Apply their inverse coordinate map to the product of those two progressions. Its image is a planar progression of bounded rank and polynomial side length containing $A$. The preceding theorem applies.

In particular it suffices that the **entire squared-distance spectrum**, with zero included, have bounded additive doubling. Its size is at most $1+\binom n2$, so a single fixed-rank progression of side length $O_K(n^2)$ contains all three pinned spectra, even if a pinned subset itself has large doubling. If $A$ is collinear, there are at least $n-1$ distinct distances from an extreme point and each positive gap has at most $n-1$ realizations. This covers the case when internal noncollinear pins cannot be chosen.

## Arbitrary additional points

Let $B$ be an $m$-point core in a fixed-rank progression with polynomial side lengths as above. Choose $U=\exp(C\log m/\log\log m)$ large enough to bound both $M_B$ and the number of points of $B$ on any positive-radius circle centered anywhere in the plane. For the latter bound, write $B\subset a+P$, where $P$ has the fixed generators. For a center $w$, the numbers $b-w$ and $\overline{b-w}$ lie in a common progression obtained by adding $a-w$ and $\overline{a-w}$ as generators with coefficients $0,1$. Chang's constant is uniform in these additional generators, so it is independent of the center.

Add any $s\le m/(16U)$ distinct sites outside $B$, obtaining $A$. Take $t=\lfloor m/(8U)\rfloor+1$, which is in the allowed range for large $m$. In $B$ alone, at least $m/(16U^2)$ candidate distances have multiplicity at most $m/4$. For each candidate radius at most $sU\le m/16$ cross pairs touch the core. Among all lengths fewer than or equal to $s^2/m$ can occur on more than $m/2$ outlier-outlier pairs, by summing the $\binom{s}{2}$ available pairs. Removing those lengths leaves at least

$$
\frac{m}{16U^2}-\frac{s^2}{m}\ \ge\ \frac{15m}{256U^2}
$$

realized distances of multiplicity at most $m/4+m/16+m/2<|A|$. This includes $s\le m^{1-\varepsilon}$ for every fixed $\varepsilon>0$ and sufficiently large $m$. No restriction is placed on the coordinates of the additional sites.

## Scope and reproducibility

The argument assumes additive structure only for the quantitative applications of (1). For arbitrary planar sets the number of displacement directions at one length can grow too quickly for this bound to imply the proposed $n^{1-o(1)}$ rate. The Left to Solve board separately reports proofs of qualitative divergence by other contributors. The quantitative estimate here does not settle the finite question for every $n\ge5$. Priority and eligibility for the historical prize have not been adjudicated. [Problem desk](https://lefttosolve.com/p/erdos-132)

The [exact-arithmetic verifier](verify.py) checks (1) and the resulting radius count on all 3,797 subsets of the $4$-by-$3$ integer grid of size at least four, and on four additional configurations. Across 7,231 thresholds it checks the per-vector bound and both aggregate inequalities. To compute $W_t$ it is enough to evaluate directions parallel and perpendicular to the displacements. The latter delimit arcs of constant projection order. Within each arc the projected gap is a linear functional of $u$, whose positive interior maximum occurs parallel to its defining displacement.

[TrimmedPairs.lean](TrimmedPairs.lean) checks the finite geometric counting step in Lean 4.33.1. From the bottom–top projected gap and the two strict-tail cardinality bounds for each direction, it proves both the lower count of long cross pairs and the upper count in terms of oriented displacements. It derives the Euclidean equality case and normalizes the direction of each displacement. The axiom report for TrimmedPairs.trimmed_counts contains exactly propext, Classical.choice, and Quot.sound. The choice of order statistics and maximizing direction, the arithmetic structure theorems, and their application to rare distances are given in the written argument.
