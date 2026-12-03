# The two-row, three-column circle family cannot extend to seventeen sites

**Theorem.** A planar set with at most eight distances and exactly six sites on a circle has at most sixteen sites if those six form the grid below and determine seven old lengths. Together with [rows 1 and 3](six-extensions.md), [rows 4 and 5](supplement.md) and [the antipodal row](antipodal.md), this excludes every angular-deformation-rank-two case in the [six-site circle classification](../seven-next/six-angles.md).

The six phases are \(1,w,z,zw,z^2,z^2w\). Assume they are distinct and their own distances have the seven different squared labels \(2-v-v^{-1}\), where

\[
 v\in\{z,z^2,w,zw,w/z,z^2w,w/z^2\}.
\]

Apart from its centre, a pin off this circle sees at least four old labels counting anchor sites. The [previous component count](supplement.md) proves that a single irreducible pin component supports at most three geometrically distinct positions generically. If ten pins occur away from an intersection of two nonvertical components, at least seven must have isolated seeds in the projection, counting any vertical component on its one possible projected value. At a crossing add the nonzero univariate resultant of the two different components. Each coordinate of a possible ten-pin pair must therefore be among the zeros of its retained [isolated-seed and component-crossing projection factors](low-project.py). The two projected systems result from interchanging the exponent coordinates. Reversing the three-site rows and exchanging the two rows allow either one of \(z,w\) to be inverted independently after a rotation. Hence both phases may be chosen with positive imaginary part. Values \(z=\pm1\) repeat a site, \(w=1\) repeats a row, and \(w=-1\) gives at most five old distances.

An alternative, coarser [second-axis projection](grid-orbits.py) exploits the same two independent reversals. Number the anchors \(1,w,z,zw,z^2,z^2w\) from zero. The orbits of triples \((0,4,5)\) and \((2,3,4)\) contain eight triples altogether, and the checker verifies directly that every four-anchor subset contains one. For each representative retain the *union* of its isolated-seed projection factors, without any seed-count threshold. The reversals preserve the rational factor of the unit phase \(w\), since they send it to itself or its inverse.

If a ten-pin parameter falls outside those projected factors, all ten pins must be specializations of pin functions on genuine components. The same applies after any reversal. Every genuine component for this alternative triple cover is among the rational components previously catalogued with the original triple cover. Indeed, off the forbidden loci, a nonzero pin can give each new label at no more than two of the six formal anchor phases because each such phase satisfies a nonzero quadratic equation. Thus its four or more old hits supply an original cover triple generically. Different pins specializing from functions on the same rational component yield at most the three positions already bounded in the original cover. At any special point where two formulas agree on a component, they still agree if both denominators are nonzero. Add the projected factors of all vertical components and all pairwise crossings of different nonvertical components from the [112-component catalog](catalog-2.txt). These alternatives include every ten-pin parameter.

## Division-free integer screen

Isolate the real roots of the rational trace polynomials corresponding to each reciprocal phase factor. These are the possible cosines of its phase, and the positive square roots give the sines. Use outward-rounded dyadic intervals at scale \(2^{80}\) first. The [two-list driver](grid-two-list.py) asserts that each cosine and sine interval is contained within one unit of its chosen fixed-point integer at the coarser scale \(2^{44}\).

For anchor sites \(i,j,k\), let \(U=2(i-j)\), \(V=2(i-k)\), \(D=U_xV_y-U_yV_x\). Assign squared old labels \(a,b,c\) to the three anchors and write \(m=b-a,n=c-a\). The vector

\[
(X,Y)=(mV_y-nU_y,\,U_xn-V_xm)
\]

is \(D\) times the uniquely determined pin. An admissible seed satisfies

\[
(X-Di_x)^2+(Y-Di_y)^2-aD^2=0.
\]

Testing the squared distance to another anchor \(s\) against a label \(l\) only needs the residual

\[
(a-l)D+2X(i_x-s_x)+2Y(i_y-s_y).
\]

If every old label fails this test, that anchor sees the unique new label. The possible new labels at any two such anchors must agree. Ten distinct pins require at least ten distinct surviving seeds among the seven anchor triples chosen by the six-site set cover. Three equal labels give the centre, and any assignment achieved by a formal circular monomial is also discarded. In either case three distances determine the position uniquely.

The [integer filter](grid-filter.cpp) uses signed 128-bit intermediate products and rounds each product down to its fixed-point cell. Here are bounds on its absolute forward error, in units of \(2^{-44}\). Each input coordinate has error at most one unit. Complex multiplication of two unit phases gives error at most eight units per coordinate, and the products of three input phases give at most 22. Use 24 for each anchor coordinate, 48 for each old label, and 96 for each coordinate of \(U,V\) and for \(m,n\). The true coordinate magnitudes at these stages are bounded by 1, 4 and 4 respectively. Each of \(D,X,Y\) has error at most 1,540 units and magnitude at most 32. Each coordinate in \((X,Y)-Di\) has error at most 3,850 units and magnitude at most 64. Consequently the first displayed quadratic residual has error less than 1,500,000 units. The second displayed residual has error less than 30,000 units, and the difference of two of its last two terms at different anchors has error less than 40,000 units. The code uses 4,000,000 and 100,000 as the respective rejection thresholds. The signed 64-bit stored values and signed 128-bit product intermediates remain in range under these magnitude bounds.

The same integer pass forms coarse boxes for surviving pins before forwarding the remaining phase pairs. Since a pin has an old distance of at most two to a unit anchor, each coordinate is in \([-3,3]\) and \(|X|,|Y|\le3|D|\) before rounding. Reject the latter inequality only with a margin of 7,000 units, greater than the 6,160 units from the error table. Outward-rounded interval division of the computed \(X,Y\) by \(D\) then supplies the boxes. If the denominator is too small use the whole coordinate range. For squared old lengths \(l_j\in(0,4]\), a lower bound for \(\min(\delta/2,\Delta)\) in the earlier separation lemma is one quarter of \(\min(\min l_j,\min_{i\ne j}|l_i-l_j|)\). Indeed \(\sqrt{l_j}/2\ge l_j/4\) and \(|\sqrt{l_i}-\sqrt{l_j}|\ge |l_i-l_j|/4\). The coarse screen reduces the two minima by 48 and 96 units respectively before use. Merge boxes only when twice their maximum hull width is strictly less than this lower bound. If it is nonpositive the screen makes no merges.

## Exact labels and separation of the remaining boxes

For a retained pair of cosines, restore the original \(2^{80}\) intervals and redo trilateration with outward rounding. When a possible degeneracy or circular pin needs deciding, every relevant angular identity is \(z^a w^b=1\). The [geometry checker](grid-boxes.py) tests this by comparing \(z^a\) and \(w^{-b}\). For a real phase cosine with minimal polynomial \(f\), the minimal polynomial of \(\cos(k\theta)\) is the monic squarefree part of \(\operatorname{Res}_X(f(X),Y-T_{|k|}(X))\), where \(T_j\) is the Chebyshev polynomial. Exact real root isolation identifies the cosine conjugate, and interval evaluation of its sine gives the sign. If the interval fails to separate the sine from zero, the code demands an exact cosine of \(1\) or \(-1\). An equality of squared chords is equality of their phase characters or of one character with the inverse of the other.

For a pin on the circle, its first assigned old distance leaves only the first anchor times its assigned character or its inverse. Check its other two assigned lengths by the exact angular test. The centre, inadmissible old-label collisions and circular pins may then be discarded. For the remaining sites all distances to their six anchors must fit the old palette and at most one extra length. Merge candidate boxes only when the hull has diameter smaller than the rigorous separation bound from the [antipodal manuscript](antipodal.md). The same proof applies to these six sites since the only geometrical inputs were noncollinearity of three distinct circle sites and the single unassigned label. If ten or more boxes remain, test a common extra squared label against pin-to-core and pin-to-pin intervals. For any feasible choice the intervals of its compulsory extra distances have a common point, so one of their left endpoints suffices. For each endpoint an admissible ten-pin set must be a ten-clique in the resulting compatibility graph.

## Reproduction

The first-axis projection has 2,848 rational factors of degrees up to 48, covering 11,955 cosine values. The orbit-based second-axis projection has 3,171 rational factors and covers 12,837 cosine values. Their Cartesian product has 153,466,335 elements. The [trace-root code](grid-angles.py) uses rational root isolation and checks that distinct minimal-polynomial/root-index pairs have disjoint dyadic intervals.

The integer screen retained 126,281 phase pairs. Exact angular identities rejected 26,879 because of repeated old lengths or sites. The fine interval calculation counted the other 99,402 as follows.

| Candidate boxes for noncentral off-circle pins | Number of retained phase pairs |
|---:|---:|
| 0 | 99,265 |
| 1 | 14 |
| 2 | 119 |
| 3 | 4 |

None of the residual pairs needs the ten-clique test. At pairs eliminated by the projection or integer screen, fewer than ten noncentral off-circle pins are possible by the corresponding necessary test. A seventeen-site set would require eleven off-circle sites, at least ten of which are noncentral. This proves the theorem.

Use the [base manifest](reproduction.md), the dependencies of the [antipodal calculation](antipodal.md), [grid-orbits.py](grid-orbits.py), [grid-angles.py](grid-angles.py), [grid-two-list.py](grid-two-list.py), [grid-filter.cpp](grid-filter.cpp), and [grid-boxes.py](grid-boxes.py). The orbit calculation reads the [component list](catalog-2.txt), reproducible with `python -B catalog.py 2`. From this directory use new checkpoint names on each run.

```text
python -B low-project.py 2 3 first-replay.json z
python -B grid-orbits.py second-replay.json 8
c++ -O2 -std=c++17 grid-filter.cpp -o grid-filter.exe
python -B grid-two-list.py first-replay.json second-replay.json integer-replay.txt pairs-replay.json 12
python -B grid-boxes.py pairs-replay.json 6 integer-replay.txt replay-hit-block
```

In an x64 Visual Studio developer shell, the equivalent compilation command is `cl /nologo /O2 /EHsc /std:c++17 grid-filter.cpp /Fe:grid-filter.exe`. The interpreter and symbolic package used in the verification were Python 3.12.1 and SymPy 1.12. The integer screen accepts a worker count because the first coordinate is partitioned into disjoint exhaustive index ranges. The last command requests every potentially admissible seed from the same coarse inequalities and checks all those seeds at finer precision. It checks the correspondence of phase-pair indices on every input line. The final stem names the per-worker lists of input phase pairs and must be fresh. For a slower independent replay that tries every old-label assignment again, use `python -B grid-boxes.py pairs-replay.json 8`.
