# A nearly full exponent for rare distances from a structured subset

Let $A$ be any $n$-point set in the Euclidean plane. A distance is rare if it occurs in at least one and at most $n$ unordered pairs of points of $A$. Write $R(A)$ for the number of rare distances.

**Theorem.** Suppose $m$ sites of $A$ lie in a translate of a generalized arithmetic progression with at most $d$ vector generators and integer coefficient intervals of length at most $n^c$. With $d,c$ fixed, there is a constant $C_{d,c}$ such that, for all sufficiently large $n$,

$$
R(A)\ \ge\ \frac{m^6}{n^5}\exp\!\left(-C_{d,c}\frac{\log n}{\log\log n}\right).
$$

In particular, $m=n^{1-o(1)}$ implies $R(A)\ge n^{1-o(1)}$. This includes $m=\lfloor n/\log n\rfloor$ with all other sites arbitrary. For $m\ge n^{5/6+\varepsilon}$ the bound is $n^{6\varepsilon-o(1)}$. The same conclusions apply if the $m$ sites have bounded additive doubling, by the Green–Ruzsa theorem in the torsion-free additive group of the plane. [Erdős problem 132](https://www.erdosproblems.com/132) · [Green and Ruzsa](https://arxiv.org/abs/math/0505198)

The mechanism is an inverse statement. If the entire configuration determines at most $n$ different positive distances, a sufficiently large structured subset constrains the positions of the other points. One can recover their positions in a controlled number of progressions from three squared distances apiece. The three reference sites may differ between points.

## Two estimates used in the proof

Write $\ell(n)=\log n/\log\log n$. Below, $U$ denotes an upper bound of the form $\exp(C_{d,c}\ell(n))$. Constants can be increased at successive occurrences; all ranks and polynomial side exponents introduced below depend only on $d,c$.

1. **Progressions and circles.** A progression of bounded rank and polynomial side lengths in $\mathbb C$ has at most $U$ points on each positive-radius circle, with arbitrary center $w$. Indeed $z-w$ and $\overline{z-w}$ lie in a common progression after adjoining conjugate generators and the two translated origins. Distinct $z$ yield distinct ordered factorizations of a fixed nonzero squared radius. Chang's Proposition 3 and Remark 1 give the stated bound for complex and possibly nonproper progressions. A circle of radius zero contains at most one point. The same bound applies to each circle in the difference of two possibly unrelated progressions of bounded rank and polynomial side lengths, because their difference is another such progression. [Chang](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf#page=3)

2. **Displacements and rare distances.** Let $M$ be the maximum, over positive radii, of the number of different vectors of that length in $A-A$, with opposite vectors identified. Then $R(A)\ge c_0(n/M)/\log(2+n/M)$ for an absolute $c_0>0$. To see this when $M\le n/4$, let $t=\min(\lfloor n/2\rfloor,\lfloor n/(2M)\rfloor+1)$. Maximize the gap $W$ between the $t$-th and $t$-th-from-last projection over all unit directions. Any given displacement longer than $W$ occurs at most $2(t-1)$ times: in its own direction the start or end must be in a strict tail with at most $t-1$ sites. Thus all lengths above $W$ are rare. In a maximizing direction, at least $t(t-1)$ bottom-to-top pairs in the selected $2t$ points exceed $W$, since equality fixes the entire displacement. The Guth–Katz bound on equal-distance quadruples for those $2t$ points and Cauchy–Schwarz give at least a constant times $t/\log(2t)$ such radii. For $M>n/4$ the displayed bound follows, upon decreasing $c_0$, from the planar fact that the diameter is rare. [Previous proof with geometric Lean lemma](https://github.com/jeanfelixM/open-math-agents/blob/57c66d3fa1bad67c4ef80be283ed1d413c50d723/research/erdos-132/rare-distances.md) · [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

We may assume $m\ge n^{5/6}$, since below that range the theorem follows from the diameter alone. If $A$ determines more than $n$ positive distances, at most $\binom{n}{2}/(n+1)<n/2$ can be frequent. In that case $R(A)>n/2$, which proves the theorem for large $n$. Henceforth there are at most $n$ positive distances. Let $B$ be the specified $m$ sites.

## Selecting squared-distance sets

For $w\in A$ write $S_w=\{|w-b|^2:b\in B\}$, including zero when it occurs. All these sets together use at most $n+1$ labels. Moreover *each* $S_w$ is contained in a real progression of bounded rank and polynomial side lengths, uniformly in $w$. Expand $|a+\sum k_i g_i-w|^2$. Its terms are a constant, linear coefficients times $k_i$, and quadratic coefficients times $k_i k_j$. Treat the coefficient products as independent integers in polynomial-size intervals to get a containing progression.

Begin with an empty set of labels. Whenever some $x\in A$ has fewer than $m/2$ sites $b\in B$ whose squared distance from $x$ is already covered, adjoin all of $S_x$. Each new label can account for at most $U$ sites, by the uniform circle estimate. Thus every addition contributes at least $m/(2U)$ new labels. The process terminates with $J\le 2(n+1)U/m$ observers $w_j$. For each $x\in A$, at least $m/2$ sites of $B$ have squared distance from $x$ in $\bigcup_{j=1}^J S_{w_j}$.

## Three reference sites

First suppose no line contains more than $m/4$ sites of $B$. For a fixed $x$, call the sites from the last sentence good. Sample three independent uniform sites of $B$ with replacement. The probability of choosing a good first site, a different good second site, and a good third site off their line is at least

$$
\frac12\left(\frac12-\frac1m\right)\frac14.
$$

For large $m$ this exceeds $1/32$. Sample $\lceil64\log(2n)\rceil$ independent triples. The union bound gives positive probability that every $x$ is served by at least one noncollinear triple of good sites. Fix such a list.

For a fixed triple $a_0,a_1,a_2$ and three indices $j_0,j_1,j_2$, consider the observers $x$ satisfying $|x-a_i|^2\in S_{w_{j_i}}$ for all $i$. They lie in one bounded-rank planar progression of polynomial side lengths. In fact,

$$
2\langle x-a_0,a_i-a_0\rangle=
|x-a_0|^2-|x-a_i|^2+|a_i-a_0|^2\qquad(i=1,2).
$$

Each right side lies in a difference of two real progressions plus a constant. The inverse of the two independent linear functionals maps the product of those two progressions to a planar progression with the asserted parameters. Near-collinearity affects the generators, which Chang's estimate allows to be arbitrary.

Taking all choices covers $A$ by $L=O(J^3\log(2n))$ progressions. Each ordered pair of progressions contributes at most $U$ displacement vectors per circle, using estimate 1 on their difference. Thus

$$
M\le L^2 U\le (n/m)^6\exp(O_{d,c}(\ell(n))).
$$

Estimate 2 proves the theorem, with its logarithmic factor absorbed in the exponential.

## When the structured subset concentrates on a line

Suppose a line contains $q\ge m/4$ sites of $B$. Make that line the real axis. The first coordinates $X$ of these sites still belong to a real bounded-rank progression of polynomial side lengths, by projection. A pin $(u,h)$ sees at least $q/2$ different squared distances to $X$, since each circle meets a line at most twice.

The pinned sets for any two **different absolute heights** overlap in at most $U$ labels. A shared label requires $x,y\in X$ with

$$
(x-y-u+v)(x+y-u-v)=k^2-h^2\ne0,
$$

where $(v,k)$ is the second pin. The two factors lie in a common bounded-rank real progression of polynomial side lengths, allowing the two shifts as additional generators. Their ordered values recover $x,y$ uniquely. Chang's bound therefore applies.

If at least $T=\lceil4(n+1)/q\rceil$ different absolute heights occur, choose one pin at each of $T$ heights. Their sets contain in union at least $Tq/2-\binom T2U$ labels. For $q\ge n^{5/6}/4$, the subtracted term is $o(n)$, contradicting the global bound $n+1$. Thus all of $A$ lies on at most $2T=O(n/q)$ parallel lines. A specified vertical displacement and a specified positive length allow at most two horizontal displacements. Hence $M=O((n/q)^2)$, stronger than needed.

This argument on its own works for $q\ge n^{1/2+\varepsilon}$ for any fixed $\varepsilon>0$, since then $T^2U=o(n)$. It gives $R(A)\gg q^2/(n\log(2n))$ in that range whenever the structured sites are collinear. Desk note 928726 uses pinned overlaps on lines to treat a positive fraction on an algebraic curve. The progression factorization above gives a subpower overlap bound for structured collinear sites. The sampling and three-reference-site argument treats structured planar subsets with no concentration on any line. [Earlier public desk work](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=928725)

The proof gives a necessary condition on a configuration with very few rare distances. It still leaves open configurations without a large structured subset. The proof is written mathematics; the [exact finite checks](verify_geometry.py) exercise the sampling and coordinate-recovery arguments separately.
