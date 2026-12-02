# Rare distances from parallel lines and from a structured row

For \(n\) distinct sites \(X\) in the Euclidean plane let \(R_\eta(X)\) be the number of positive distances realized on at least one and at most \(\eta n\) unordered pairs. Write \(R=R_1\) and \(D\) for the total number of positive distances. Throughout \(0<\eta\le1\) is fixed. Constants in asymptotic statements do not depend on the sites, their coordinates or their separation.

**Parallel lines.** If \(X\) lies on \(q\le c_\eta n^{1/4}\) parallel lines, then \(R_\eta(X)\ge c'_\eta n\) for sufficiently large \(n\). The same conclusion holds when just one line contains at least \(B_\eta n^{7/8}\) arbitrarily spaced sites, regardless of the other points.

**A structured row.** Suppose a line contains \(m\ge n^{1/2+\varepsilon}\) sites whose coordinates along that line belong to one real generalized arithmetic progression of fixed rank, with each coefficient range of length at most a fixed power of \(n\). Then \(R_\eta(X)\ge c'_\eta n\) for each fixed \(\varepsilon>0\) and all sufficiently large \(n\). The other sites may be anywhere. In particular this holds for a row of equally spaced sites. One can replace the power hypothesis by \(m\ge \sqrt n\exp(C\log n/\log\log n)\) for a sufficiently large constant depending on the progression parameters and \(\eta\). The exponent \(1/2\) cannot be lowered, and even \(m/\sqrt n\to\infty\) alone does not suffice.

**Two parallel lines.** Write \(a\ge b>0\) for the row sizes, \(n=a+b\). Uniformly over their spacing and coordinates,
\[
 R(X)\ \ge\ a+\lfloor n/2\rfloor-\exp\!\bigl(O(\log n/\log\log n)\bigr).
\]
In particular \(R(X)\ge n-\exp(O(\log n/\log\log n))\). There are examples with \(n-R(X)\ge\exp(c\log n/\log\log n)\) for infinitely many \(n\).

The earlier heavy-line argument bounded the number of parallel levels through a pinned incidence estimate and then counted projected displacements. The earlier structured-set proof used Chang's factorization theorem to control progressions with arbitrary translates. Here the additional estimate counts pairs of equal-length edges with different vertical separations. It controls the multiplicity in the entire configuration, even when the prescribed row becomes a vanishing fraction of it. [Earlier heavy-line proof](../continue-covers/line-core.md) · [Earlier structured-set proof](../continue-geometry/structured-core.md) · [Erdős Problem 132](https://www.erdosproblems.com/132)

## Converting mixed equalities into rare lengths

Take the lines horizontal and put \(n_i\) sites in row \(i\). For an unordered edge \(e\), let \(v(e)\) denote its absolute vertical separation. Let \(E_*\) count ordered pairs of unordered positive-length edges \((e,e')\) with equal length and \(v(e)\ne v(e')\). A row partition may be refined into groups on the same row without changing this definition.

Choose \(t=\lfloor\eta n/8\rfloor\) sites with lowest horizontal coordinate and \(t\) with highest, breaking ties arbitrarily. Let \(w\) be the difference between the smallest horizontal coordinate in the right tail and the largest in the left tail. Each vertical column has at most \(q\) points. At least \(t^2-q^2\) cross-edges between the tails have horizontal separation strictly larger than \(w\), since equality requires both coordinates to coincide with their tail boundaries. For a fixed label \(r\) and a fixed \(h=v(e)\) the horizontal separation is uniquely \(\sqrt{r^2-h^2}\). If it exceeds \(w\), each such edge has its left endpoint strictly below the left boundary or its right endpoint strictly above the right boundary. At each of the fewer than \(2t\) possible strict-tail endpoints there are at most two partners, since the horizontal coordinate is fixed on the opposite side and there are at most two vertical offsets. Thus at most \(4t\le\eta n/2\) edges in the entire configuration have this label and this vertical separation.

If a candidate edge has a label occurring more than \(\eta n\) times, it gives at least \(\eta n/2\) pairs in \(E_*\) as the first edge. Therefore
\[
 R_\eta(X) \ \ge\ \frac{t^2-q^2-2E_*/(\eta n)}{\eta n}. \tag{1}
\]
Indeed each surviving label accounts for at most \(\eta n\) candidate edges. It suffices that \(q\le t/2\) and \(E_*\le c\eta^3n^3\) for a sufficiently small absolute \(c>0\).

The finite counting implication used in (1) is also checked in Lean 4.33.1. The certificate counts candidate edges at the full-set multiplicity threshold, with each different-type partner counted against its first edge. The geometric energy estimates below are written proofs. [Lean counting certificate](../dec-layers/MixedEnergy.lean)

## The incidence bound for arbitrary rows

Consider directed edges between a fixed ordered pair \(i,j\) of rows and another fixed ordered pair \(k,l\). Write \(x,y,z,u\) for their horizontal coordinates in order. With unequal absolute vertical separations \(h,g\), equality of lengths gives
\[
 (x-y)^2-(z-u)^2=g^2-h^2\ne0.
\]
Use the point set of \(n_i n_k\) coordinate pairs \((x,z)\) and the \(n_j n_l\) translates indexed by \((y,u)\). Distinct translates of this nondegenerate hyperbola have at most two common points, by subtracting their equations. At most two translates go through any two distinct points, by the same subtraction in the parameter plane. The two branches cost a fixed factor in the two-degrees-of-freedom incidence theorem. Hence the number of these coincidences is
\[
 O\bigl((n_i n_j n_k n_l)^{2/3}+n_i n_k+n_j n_l\bigr).
\]
Different rows may have overlapping horizontal coordinate sets. For each fixed four indices all coordinates in a single row are distinct, which is all this application requires. Summing over the four indices overcounts \(E_*\), which suffices for an upper bound. Hölder gives
\[
 E_*\ll \bigl(\textstyle\sum_i n_i^{2/3}\bigr)^4+q^2 n^2
       \le q^{4/3}n^{8/3}+O(q^2 n^2)
\]
up to an absolute factor on the whole expression. Equation (1) now proves the parallel-line claim. [Pach–Sharir incidence theorem](https://doi.org/10.1017/S0963548397003192)

If \(D>(1+1/(2\eta))n\), the pair budget already leaves at least \(n\) labels of multiplicity at most \(\eta n\). Otherwise \(D=O_\eta(n)\). For \(m\) arbitrary collinear sites the earlier pinned-overlap lemma with alphabet \(d=D+1\) bounds the overlap at two distinct absolute heights by \(O(d^{4/3}m^{-2/3}+d^2m^{-2}+1)\). Each pin realizes at least \(m/2\) labels. When \(m\ge B_\eta n^{7/8}\), Cauchy–Schwarz gives \(O(d/m)\) absolute heights, hence \(O_\eta(n^{1/8})\) rows. Apply the result just proved. [Pinned-overlap proof](../continue-covers/line-core.md)

## A structured row of just over square-root size

Choose horizontal coordinates so that the \(m\) marked sites on the horizontal axis have coordinate set \(T\) in a progression \(P\) of the stated kind. Uniformly for any such bounded-rank polynomial-side progression of complex numbers, the number of factorizations of a fixed nonzero number into two elements of the progression is
\[
 U=\exp(C\log n/\log\log n).
\]
Adjoining a bounded number of arbitrary translates or taking a bounded sum or difference of such progressions preserves the form of the bound, allowing a different constant \(C\). Chang's estimate is uniform over the generators, and nonproper progressions are permitted. [Chang, Proposition 3 and Remark 1](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf)

Again we can suppose \(d=D+1=O_\eta(n)\). The squared-distance spectrum of any site \(p=(x,y)\) to the row \(T\) has at least \(m/2\) labels. If \(p,p'\) have different absolute heights, their common labels correspond to solutions of
\[
 ((t-x)-(t'-x'))((t-x)+(t'-x'))=y'^2-y^2\ne0.
\]
Both factors lie in one bounded-rank polynomial-side progression obtained from \(P\) and the two shifts. The factors recover \(t,t'\) uniquely, so there are at most \(U\) common labels.

Select a maximal set of representatives whose spectra are pairwise disjoint **within each absolute height**. The overlap of any two selected spectra is at most \(U\). If there are \(Q_0\) representatives, Cauchy–Schwarz applied to their multiplicities on \(d\) labels gives
\[
 Q_0^2(m/2)^2\le d(Q_0m+Q_0(Q_0-1)U).
\]
When \(m^2\ge 8dU\), \(Q_0\le 8d/m\). Any nonrepresentative shares a label with a representative of its absolute height. Equality of those two squared horizontal offsets puts its horizontal coordinate in \(x'+(T-T)\) or in \(-x'+(T+T)\). This holds for representatives themselves as well. Split these covers by sign of the physical height and assign each site to exactly one covering piece. There are \(Q=O_\eta(n/m)\) disjoint groups, each lying on one row with horizontal coordinates in one translated progression of bounded rank and polynomial side lengths. Hence the number of actual rows is at most \(Q\).

For edges in one fixed ordered group pair the possible signed horizontal differences lie in one bounded-rank polynomial-side progression. For two group pairs with unequal absolute vertical separations, use the same difference-of-squares factorization on their signed differences. Their palettes overlap in at most \(U'\) labels, with \(U'\) of the same subpower form as \(U\). For any label, the number of directed edges between groups \(i,j\) is at most \(2\min(n_i,n_j)\), even if the groups are on the same row. Consequently
\[
 E_*\le 4U'\Bigl(\sum_{i,j}\min(n_i,n_j)\Bigr)^2
 \le 4U'Q^2 n^2
 \ll_\eta U'n^4/m^2.
\]
If \(m\ge n^{1/2+\varepsilon}\), this is \(o(n^3)\) and \(Q=o(n)\). More generally choose the constant in \(\sqrt n\exp(C\log n/\log\log n)\) large enough for both the representative estimate and (1). This proves the claimed bound for \(R_\eta\).

For optimality in the power exponent, the \(L\)-by-\(L\) integer grid has \(n=L^2\), contains a row of \(\sqrt n\) consecutive integers, and its squared distances are integers at most \(2L^2\) represented as sums of two squares. The Landau–Ramanujan estimate gives only \(O(n/\sqrt{\log n})\) distinct distances in total. More generally, take integer rectangles with \(n\) sites, width comparable to \(\sqrt n\,f(n)\), and \(1\ll f(n)=o((\log n)^{1/4})\). Their total number of distances is \(O(n f(n)^2/\sqrt{\log n})=o(n)\). For example take height \(L\), width \(\lfloor L(\log L)^{1/4}\rfloor\), so \(f(n)\asymp(\log n)^{1/8}\). The transition within the subpower gap is unresolved. Cilleruelo, Sharir and Sheffer proved a linear **distinct-distance** estimate for polynomially elongated integer grids. The row argument above bounds global multiplicities and permits arbitrary sites outside the row. [Cilleruelo–Sharir–Sheffer, including the sum-of-two-squares estimate](https://arxiv.org/abs/1306.0242)

## A line with arbitrary outliers

There is also a finite bound on the number \(F=D-R\) of frequent labels when \(a=n-b\) points are on one line and the other \(b\) sites are arbitrary. If \(s\le\min(F,a)\) labels are chosen among the frequent ones, then
\[
                 \binom{s+1}{2}\ \le\ (b-1)s+\binom b2.                 \tag{2}
\]
Order the \(a\) collinear sites. For any one of the \(s\) labels, each site sees at most one partner farther to the right. Counting all labels and using the number of sites remaining to the right bounds the within-line total by \(as-s(s+1)/2\). Each off-line pin can see at most two collinear sites at each distance, so all cross-edges at the selected labels contribute at most \(2bs\). The outliers contribute at most \(\binom b2\) further edges between themselves, in total. The lower bound is \(s(n+1)\), giving (2).

In particular \(F\le(1+\sqrt2)b\). If \(F\le a\), substitute \(s=F\) and drop lower-order negative terms. If \(F>a\), substitute \(s=a\) to get \(a\le(1+\sqrt2)b\), and use \(F<n/2=(a+b)/2\le(1+\sqrt2)b\). For \(b=0\) the assertion is immediate. With exactly one outlier, (2) gives \(F=0\).

When \(b=o(n)\) and \(b\ge1\), one gets the sharp leading lower bound \(R\ge(3/2-o(1))n\). Indeed if \(D>2n\), then \(R>3n/2\) by pair counting. Otherwise the line coordinates have bounded doubling and lie in a bounded-rank polynomial-side progression as above. Their within-line palette has at least \(a-1\) labels. One off-line site pins at least \(a/2\) more before counting overlaps. The overlap is at most \(\exp(O(\log n/\log\log n))\) by the same nonzero difference-of-squares factorization. This pinning estimate is also in earlier work. Combining with (2) gives
\[
 R\ \ge\ \tfrac32 n-(\tfrac52+\sqrt2)b-\exp(O(\log n/\log\log n))
\]
whenever \(a\ge n/2\). A row of \(n-1\) equally spaced points and one point directly above its midpoint determines at most \(n-2+\lceil(n-1)/2\rceil\) lengths. This shows the leading coefficient is sharp. [Prior collinear-row and off-line-pin bound, note 905899](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=905898)

In particular, for a noncollinear configuration on two intersecting lines, \(R\ge3n/2-\exp(O(\log n/\log\log n))\). For \(D\le2n\), apply the pinned-height estimate to the more populous line, which contains at least \(n/2\) sites. The whole configuration lies on \(O(1)\) lines parallel to it. Its other supporting line meets each of these in at most one point. Thus \(b=O(1)\), and the preceding bound applies.

## The deficit for two parallel lines

If \(D>2n\), elementary pair counting suffices. Otherwise take the larger row with coordinate set \(T\), so \(a=|T|\ge n/2\) and \(|T-T|\le 2D+1=O(a)\). The Plünnecke–Ruzsa inequality gives \(|T+T|=O(a)\), and the torsion-free Freiman theorem puts \(T\) in a bounded-rank progression of volume \(O(a)\). The second row \(B\) has \(|B-T|\le2D\). A maximal family of disjoint translates \(b-T\) therefore has bounded size. Each member of \(B\) is covered by one of boundedly many translates of \(T-T\). Thus the horizontal coordinates in both rows lie in a bounded union of the progressions required by the preceding factorization estimate. [Green–Ruzsa](https://arxiv.org/abs/math/0505198)

The positive within-row palette has at least \(a-1\) labels, and every such label occurs on at most \(n\) within-row edges. The cross palette has at least \(\lceil(n-1)/2\rceil=\lfloor n/2\rfloor\) labels since \(|B-T|\ge a+b-1\), and each absolute difference accounts for at most two signed differences. Every cross label occurs on at most \(2\min(a,b)\le n\) cross-edges. The intersection of the palettes has at most \(\exp(O(\log n/\log\log n))\) elements by the nonzero factorization estimate. All labels outside the intersection are rare. Subtracting twice the size of the intersection from the sum of the two lower bounds proves the theorem.

For odd \(h\ge3\), take \(X=\{0,\ldots,m-1\}\times\{0,h\}\) with \(m>h^2\). The two palettes have sizes \(m-1\) and \(m\). A common label \(d\) corresponds to a nonnegative horizontal offset \(u\) satisfying \((d-u)(d+u)=h^2\). As \(h\) is odd, every positive factor pair, including \((h,h)\), gives one solution, and \(d+u\le h^2<m\). At \(u>0\) the label occurs \(2(m-d)+2(m-u)>2m\) times. At \(u=0\) it occurs \(2(m-h)+m>2m\). The number of common labels is \((\tau(h^2)+1)/2\), so with \(n=2m\)
\[
 R(X)=n-2-\tau(h^2).
\]
Taking \(h\) to be the product of the first \(j\) odd primes and \(m=h^2+1\) gives \(\tau(h^2)=3^j=\exp((\tfrac12\log3+o(1))\log n/\log\log n)\) by the prime number theorem. Thus a bounded additive deficit cannot hold even for these two equally spaced rows. [Exact finite checks](check.py)
