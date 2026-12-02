# How many chord lengths survive arbitrary added points?

Let $X$ be a set of $n$ distinct points in the Euclidean plane. Write $R(X)$ for the number of positive distances realized by between 1 and $n$ unordered pairs in $X$.

**Theorem 1.** If $m\ge2$ members of $X$ belong to the vertices of a single regular polygon, then

$$
 R(X)\ \ge\ \frac{m-1}{2}-3000\frac{n}{m-1}.
$$

The order of the polygon is arbitrary. In particular, if $m/\sqrt n\to\infty$, then $R(X)\ge (1/2-o(1))m$. A full regular $n$-gon has exactly $\lfloor n/2\rfloor$ such distances, so the leading coefficient is sharp. A regular $m$-gon with $6\mid m$ and its center has just $m/2-1$ rare distances. Its radius already occurs as a polygon chord, and the added $m$ radial pairs make precisely that label rich. Thus a bounded additive loss really can occur.

**Theorem 2.** For every fixed $0<c\le1$, if a circle contains $m\ge cn$ points of $X$, then

$$
 R(X)\ \ge\ (m-1)/2-O_c(1).
$$

More precisely, if $q$ is the total number of distinct positive distances and $q\le Ln$ for a fixed $L>0$, then **at most $O_{c,L}(1)$ distance lengths have more than $n$ realizations**. In particular $R(X)\ge q-O_{c,L}(1)$.

These are structural cases of [Erdős Problem 132](https://www.erdosproblems.com/132). The unrestricted finite and asymptotic questions are beyond the conclusions here.

## What comes from earlier work

The method of comparing pinned distance sets and then counting off-circle pairs is due here to Gupta's Section 4. Under the assumption of a unique rare distance, Gupta proves that a circular subset with relative angles in a rank-$v$ group has size at most $100 B(v)\sqrt n$. He gives the finite-rank overlap lemma, the same grouping by rotations and reflection, and a rank-from-small-differences lemma. Sections 5–8 of his argument treat other configurations under additional consequences of that unique-rare-distance assumption. The modification below keeps the number of rare chord labels in both estimates and uses a separate explicit torsion intersection bound. [Gupta, Section 4, pinned revision](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md#4-bounded-rank-angles-and-circle-occupancy)

Earlier work on the problem already obtained linear rarity for a positive fraction on one circle. The project wiki's arbitrary-circle bound has error $O_c(n^{2/3})$. Its earlier regular-polygon theorem requires more than half of the polygon and a positive fraction of the full configuration. The theorem above controls sparse regular subsets with $m\gg\sqrt n$, and gives a bounded error for a linear-sized arbitrary circle. [Regular cores](https://erdosproblems.ai/wiki/research/erdos_132/regular_cores) · [Arbitrary-circle incidence argument](https://erdosproblems.ai/wiki/research/erdos_132/circle_incidence) · [Weighted chord energy](https://erdosproblems.ai/wiki/research/erdos_132/weighted_circle_energy) · [Left to Solve circle and algebraic-curve note 928726](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=928725)

Left to Solve plan 809012 also discusses removing all rare labels in the popularity count. The proof here uses that adaptation, retains the dependence on the number of labels, and counts all rich lengths across pairs of occupied radii. Its use of Gupta's manuscript is confined to the stated Section 4 lemmas. [Left to Solve board](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=809011)

## A uniform overlap bound

For a subgroup $G\subseteq S^1$, a unit complex number $a$, a real number $A$, and a positive number $B$, put

$$
 T_G(A,B,a)=\{A-B\operatorname{Re}(a z):z\in G\}.
$$

Suppose $(A,B)\ne(A',B')$. If $G$ is the group of all roots of unity, the two tables with these parameters and arbitrary phases $a,b$ have at most $J=44$ common values. Indeed each common value gives a solution of

$$
 F(x,y)=2(A-A')-B(ax+\bar a/x)+B'(by+\bar b/y)=0.
$$

The four extreme exponents form a diamond of area 2, even if the constant vanishes. No one-dimensional torus translate lies on $F=0$. On a translate $(x,y)=(s t^u,d t^v)$, where $s,d\ne0$ and $(u,v)\ne(0,0)$, an unmatched nonzero frequency occurs unless $|u|=|v|>0$. In the latter case the constant coefficient requires $A=A'$. Matching the two coefficients of opposite frequencies and multiplying requires $B^2=B'^2$, since $a\bar a=b\bar b=1$ and the factors $s,d$ cancel. This contradicts the differing parameter pairs. Beukers and Smyth's theorem, which permits arbitrary complex coefficients, now gives at most $22\cdot2$ torsion points. Each solution determines just one common value. The same bound works for every subgroup of the roots of unity. [Beukers and Smyth, *Cyclotomic points on curves*, Theorem 4.1](https://www.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

If $G$ has finite torsion-free rank $v$, use Gupta's table-overlap lemma with $J=B(v)\ge1$. This allows arbitrary phases as coefficients. It follows from Evertse–Schlickewei–Schmidt by partitioning the four or five terms of $F$ into minimal zero sums. The ratios in any block belong to a monomial image of $G^2$, of rank at most $2v$. The nondegenerate unit-equation bound permits only boundedly many ratio tuples. A tuple with a solution must supply two independent character exponents, since otherwise the curve would contain the translate through that solution. Two independent characters have at most the absolute value of their determinant many simultaneous preimages, here at most 4. [Gupta, table overlap](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md#4-bounded-rank-angles-and-circle-occupancy) · [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/abs/math/0409604)

## The count with an arbitrary number of rare distances

Apply a similarity to put the marked circle at unit radius about the origin. Assume for the moment that the $m$ marked points have phases in $G$ and its tables satisfy the overlap bound with constant $J\ge1$. Denote by $S$ the set of positive squared distances between marked points, and let $s=(m-1)/2$. A positive-distance circle about a marked point meets the unit circle at most twice, so $|S|\ge s$. Squaring preserves distance multiplicities.

If $R(X)\ge s$, both estimates below are immediate in their respective applications. Otherwise there are fewer than $n/2$ rich lengths, since each uses at least $n+1$ of the $\binom n2$ pairs. The total number $q$ of positive squared distances satisfies $q<n/2+s\le n$.

Group the nonzero points of $X$ by their radius and the unordered pair of angular cosets $\{aG,\bar aG\}$. Let $H$ be the number of groups. Choose one representative $p=\rho a$ per group. Its set of positive squared distances to the marked points has size at least $s$ and at most $m$. These values belong to $T_G(1+\rho^2,2\rho,\bar a)$. Representatives on different radii have different parameter pairs, so their sets intersect in at most $J$ values. For representatives of the same radius, equality would require $\operatorname{Re}(\bar a z)=\operatorname{Re}(\bar b w)$ for $z,w\in G$. Unit complex numbers with equal real parts are equal or conjugate. These two possibilities put $aG=bG$ or $aG=\bar bG$, respectively. Thus distinct groups on the same radius have disjoint sets.

For each value $d$, let $w_d$ count the representatives that see $d$. Cauchy–Schwarz and the preceding intersections give

$$
 H^2s^2\le q\sum_d w_d^2
 \le n\bigl(Hm+JH(H-1)\bigr).
$$

If $s^2\ge2Jn$, it follows that

$$
 H\le 2nm/s^2\le 16n/(m-1).
$$

Let $h$ now count **all** points on the unit circle, and $b=n-h$. For any chord label $d\in S$, at most $h$ unordered pairs on the entire unit circle have that label, by the degree-two bound. A rich label therefore requires at least $b+1$ pairs touching an off-circle point.

Discard the one exceptional squared label $d=1$. Every remaining counted pair has a nonzero off-circle endpoint $p=\rho a$, since a segment from the origin to the unit circle has squared length 1. Fix such a $p$. Each of the $H$ groups of nonzero endpoints lies in at most two angular cosets at a radius $\sigma$. For one such coset $\sigma b_0G$, the squared distances from $p$ belong to

$$
 T_G(\rho^2+\sigma^2,2\rho\sigma,\bar a b_0).
$$

This uses one common group $G$ throughout. The product of phases need not itself be in the group and is retained as a coefficient. The entire marked chord spectrum is in $T_G(2,2,1)$. Since $\rho\ne1$, equality of the two parameter pairs would require $\rho\sigma=1$ and $\rho^2+\sigma^2=2$, which force $\rho=\sigma=1$. At most $J$ core labels occur to that coset and at most two of its points realize each label for this fixed nonzero $p$. A possible pair from $p$ to the origin contributes at most one more incidence. Consequently

$$
 (b+1)\bigl(\#\{d\in S:d\text{ is rich}\}-1\bigr)
 \le b(4JH+1).
$$

The inequality also holds for $b=0$. Each discarded or retained rich label has been accounted for, so $R(X)\ge |S|-4JH-2\ge s-4JH-2$. If $s^2\ge2Jn$, the bound on $H$ gives

$$
 R(X)\ge s-(64J+2)n/(m-1).
$$

If $s^2<2Jn$, this last right-hand side is negative, so the bound holds in every case. Taking $G$ to be all roots of unity after rotating the core establishes Theorem 1 since $64\cdot44+2=2818<3000$.

For Theorem 2 again suppose $R(X)<s$, so $q<n$. The angle set $C$ of the marked points satisfies $|C/C|\le 2q+1\le 3m/c$, because a squared chord length determines at most two phase ratios. Rotate one marked point to 1. The group generated by $C$ now has torsion-free rank at most $2(3/c)^2$ by Gupta's rank-from-small-differences lemma. Alternatively, the Plünnecke–Ruzsa inequality bounds $|CC|/m$ by a function of $c$, and the Green–Ruzsa theorem places $C$ in a coset progression of rank bounded in terms of $c$. Apply the count with $J=B(\lceil18/c^2\rceil)$. Since $m\ge cn$ and $m\ge2$, $n/(m-1)\le2/c$, proving the stated constant error. A core of one point is immediate. [Gupta, rank from small differences](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md#4-bounded-rank-angles-and-circle-occupancy) · [Green and Ruzsa, *Freiman's theorem in an arbitrary abelian group*](https://arxiv.org/abs/math/0505198)

## Counting every rich distance when $q\le Ln$

Assume $m\ge cn$ and $q\le Ln$, with $c,L$ fixed. The same angle argument now uses $|C/C|/m\le(2L+1)/c$. Its group rank and table-overlap constant $J$ depend only on $c,L$. The representative count, with $q$ retained instead of $n$, gives

$$
 H(s^2-Jq)\le qm.
$$

For sufficiently large $n$ depending only on $c,L$, $s^2\ge 2Jq$. Hence $H\le 2qm/s^2=O_{c,L}(1)$. For the finitely many smaller sizes the asserted bound follows by increasing the constant.

There are at most $k=2H$ ordinary angular cosets across all occupied positive radii. Two such cosets on radii $u,v$ generate distances in one table with parameters $(u^2+v^2,2uv)$ and with their relative phase as its coefficient. These two parameters determine the unordered multiset $\{u,v\}$, since they determine $uv$ and $u+v>0$. Put $P=k(k+1)/2$, the maximum number of unordered coset pairs with repetitions allowed. The number of squared labels realized by at least two different unordered positive radius pairs is at most $J\binom P2$ by the overlap lemma.

Fix a positive squared label outside these overlaps. If it has an edge to the center, it is one of at most $H$ such labels. Otherwise all of its edges use one unordered radius pair. For equal radii the graph of these edges has maximum degree two and has at most $n$ edges. For distinct radii each vertex has at most two neighbors on the other circle, so there are at most $2\min(n_u,n_v)\le n_u+n_v\le n$ edges, where $n_u,n_v$ count their points. This proves $q-R(X)\le H+J\binom P2=O_{c,L}(1)$.

## Exact checks

The accompanying [verification script](check.py) uses integer coefficient vectors in cyclotomic fields to compare distances. It checks the degree and overlap bounds, the representative count, the exceptional center label, and the required off-circle pair count on 20 configurations of orders 12, 24, 36, 60 and 84, including up to 209 sites. It also checks the $m/2-1$ example exactly. The general estimates follow from the preceding proof.
