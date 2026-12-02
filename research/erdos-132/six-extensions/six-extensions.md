# Real extensions of the six two-parameter circular families

Number the six rows of the [two-parameter classification](../seven-next/six-angles.md) from 0 to 5. Let \(z,w\) be the unit complex numbers for its two angles. Each site of the unit-circle core has phase \(\epsilon z^i w^j\), with \(\epsilon=\pm1\). Retain six distinct sites and the listed number \(k\) of distinct chord lengths. In particular these hypotheses hold at angular deformation rank two in the given classification.

**Finiteness theorem.** In each of the six families, only finitely many ordered phase pairs \((z,w)\) can give a core that admits ten distinct noncentral off-circle sites while the combined set determines at most eight distances. Both phases in every such exceptional pair are algebraic. In rows 3, 4 and 5, even *one* noncentral off-circle site is possible for only finitely many phase pairs. This finiteness includes specializations on nonmonomial algebraic curves; multiplicative independence of the phases is not required.

Consequently, a seventeen-site counterexample to the finite part of Erdős #132 with one of these six full-rank cores must occur among finitely many algebraic shapes. Indeed the [seven-circle theorem](../seven-variable/variable-families.md) excludes a seventh circular site in a counterexample. Among the eleven sites off its circumference, at most one is the centre. This is a finite reduction for this angular rank, not a resolution of the unrestricted seventeen-site question.

## Three assigned lengths determine a pin

Every new pin-to-core length can occur at at most two of the six anchors, by the intersection of two circles whose centres differ. A noncentral pin must therefore hit at least \(6-2(8-k)\) old lengths counting sites, which is four or six. The program chooses a list of anchor triples meeting every possible set of that many old hits in a complete triple. This is a finite set-cover computation on six indices. For the eight-chord rows one fixed triple suffices. For each triple it tries every ordered triple of old labels. Distinct genuine points at one parameter cannot use the same triple with the same three labels.

Here are the equations, over \(\mathbb Q[z,w]\). Choose a monomial \(H\) such that \(P_i=H v_i,\ Q_i=H/v_i\) and every actual core squared chord times \(H\) are polynomials, with \(v_i\) the formal phase. For three anchors \(i,j,h\), let \(a,b,c\) denote their assigned old squared labels times \(H\). Define

\[
\begin{gathered}
A=Q_i-Q_j,\quad B=P_i-P_j,\quad C=Q_i-Q_h,\quad E=P_i-P_h,\quad D=AE-BC,\\
x=(b-a)E-(c-a)B,\qquad y=A(c-a)-C(b-a).
\end{gathered}
\]

The pin coordinates \((p,\bar p)\) must be \((x/D,y/D)\). Three distinct real circle sites are noncollinear, so \(D\ne0\). Its original squared-distance equation and the list of distances to every other anchor take the form

\[
 F=H(xy+D^2)-D(xQ_i+yP_i+aD)=0,\qquad
 V_s=aD+x(Q_i-Q_s)+y(P_i-P_s).
\]

Here \(V_s/(HD)\) is a true squared distance when \(F=0\). The correspondingly scaled old labels form \(O\). For any subset of \(8-k+1\) different formal values \(V_s\) outside \(O\), some value must become old or two values must coincide. This is precisely the vanishing of the product of their pairwise differences together with all their individual differences from the old labels. Require each such product to vanish. These conditions cover repeated hits and pin directions of every kind.

## Why two exact slices control every algebraic curve

Consider an irreducible curve \(q(z,w)=0\), over the rationals, with positive \(w\)-degree. Suppose that a given anchor-and-label assignment has a pin at a generic point of this curve. Then \(q\) divides \(F\) and every mandatory palette product. If \(F\) vanishes identically, take as a starting polynomial one nonzero factor of the first required palette product. The verifier tries all these factors. There is no assignment for which both the norm constraint and every palette constraint are identities.

For each starting polynomial \(f\) the checker specializes \(z=11\). It checks that its degree in \(w\) is preserved. Thus every factor of positive \(w\)-degree, in particular \(q\), specializes without degree loss. Take the gcd of \(f(11,w)\) with every required specialized palette product. Every irreducible factor of \(q(11,w)\) divides the result. A starting polynomial depending on \(z\) alone cannot contain \(q\).

The specialization may be nonphysical, so inadmissible parameter factors must be discarded carefully. The globally forbidden divisors are the two phases, vanishing or coincident old labels, the determinant \(D\), and \(xy(xy-D^2)\) for a central or circular pin. For each such divisor the code takes a genuine **bivariate** gcd with the starting polynomial and divides it out before retaining its specialized multiplicity. These operations remove only globally inadmissible factors. More explicitly, on each division replace the specialized gcd by its gcd with the specialization of the divided starting polynomial. Even if an admissible and inadmissible factor acquire the same root on the slice, every factor of the admissible \(q(11,w)\) remains. Repeating the divisions handles all multiplicities.

For every remaining irreducible specialized factor, collect the set of distinct triple-and-label assignments it permits. All genuinely distinct pins on the same admissible curve must give different assignments; every such assignment appears at every factor of \(q(11,w)\). The maximum record count therefore bounds the number of generic pins on the curve. Interchanging \(z,w\) gives the second slice, covering also vertical curves.

| Row | Old chord count | Tested anchor triples | Maximum seed records at one factor, fixing \(z\) | Maximum, fixing \(w\) |
|---:|---:|---:|---:|---:|
| 0 | 7 | 7 | 8 | 8 |
| 1 | 8 | 1 | 1 | 1 |
| 2 | 7 | 7 | 3 | 9 |
| 3 | 8 | 1 | 0 | 0 |
| 4 | 8 | 1 | 0 | 0 |
| 5 | 8 | 1 | 0 | 0 |

These are upper bounds. To deduce finiteness, choose ten seed records for distinct pins; there are finitely many such choices. The equalities and nonvanishing conditions above describe a constructible subset of the complex affine parameter plane defined over \(\mathbb Q\). A positive-dimensional component must be either dense in the plane or dense in an irreducible curve. No seed is admissible on a dense plane set, and no curve can carry ten different seeds generically by the table. Equivalently, if infinitely many admissible pairs survived, their common polynomial equations would have a positive-dimensional component and the excluded divisors could not contain it. Hence only a zero-dimensional constructible set remains. A zero-dimensional algebraic set over the rationals has finitely many points with algebraic coordinates. The same argument for one seed applies to the last three rows.

## Genuine isolated examples

For row 2 let \(\zeta=e^{2\pi i/18}\) and put \(z=\zeta^3,w=\zeta\). The core has phase exponents \(0,1,3,4,6,7\). The off-circle site \(\zeta^3+\zeta^4\) gives seven total squared lengths. For row 5 let \(\xi=e^{2\pi i/30}\) and put \(z=\xi^2,w=\xi^3\). The core exponents are \(0,3,5,7,9,12\); adding \(1+\xi^{12}\) gives eight total squared lengths. Thus the finite allowance for even a single pin in row 5 cannot be dropped. Both core examples realize the full directed-difference count of their template.

The [curve verifier](curves.py) takes any list of zero-based row indices. The [example finder](torsion.py) uses a finite field to locate candidate pins and verifies every reported example in the exact cyclotomic field. A bound on the number of distinct pins persisting on a curve does not by itself decide the isolated algebraic completions.

Single-pin exceptional curves can be genuine even when their angles have infinite order. In row 1 one can take

\[
 w=(z+2)/(2z+1),\qquad p=(z^2+z+1)/(2z+1),
\]

or

\[
 w=(2-z)/(2z-1),\qquad p=(z^2-z+1)/(2z-1).
\]

For generic \(|z|=1\) these give \(|w|=1\), and [direct substitution](continuous.py) places all six pin distances among the eight old labels. The conjugate coordinates of the pins in the two cases are respectively \((z^2+z+1)/(z(z+2))\) and \(-(z^2-z+1)/(z(z-2))\). Both results can also be checked by replacing \(z\) with \(1/z\) in the expressions for \(p\). The functions \(w\) have a zero and a pole away from \(0,\infty\), so no identity \(z^a w^b=\pm1\) holds with \((a,b)\ne(0,0)\). The eight old labels remain distinct except at finitely many phases, and the two phases are multiplicatively independent outside a countable set.

## Complete isolated-fiber tests for rows 1 and 3

**Theorem.** Neither row 1 nor row 3, at any real angular parameter giving the full eight old chord labels and six distinct sites, extends to seventeen points with exactly six on the specified circle and at most eight distances in the plane.

These are eight-chord families, so one fixed triple of old hits suffices and distinct added points give distinct assignments. For each assignment factor the norm constraint; when the constraint is an identity, start with the factors of the first required palette product. Work throughout on the algebraic torus, so monomial factors in the phases can be dropped. Drop any irreducible factor \(q\) that divides a globally forbidden polynomial. Denominator cancellations in the coordinate formulas cannot remove an admissible point since three distinct circle sites have nonzero determinant.

Project to the first phase of the original family (after our internal variable swap this remaining variable is named \(w\)). If \(q\) is already a univariate polynomial in that phase, retain it as a necessary projection factor. Otherwise consider each required palette product in turn. If \(q\) divides an equality in that product, the condition holds automatically on \(q=0\). For any other product, each common zero projects to a zero of at least one resultant \(\operatorname{Res}_{z}(q,E)\), where \(E\) ranges over its equality terms. Each such resultant is nonzero. Taking the union of possible irreducible factors for one product and intersecting the resulting sets across all products preserves every possible projection. A common finite root forces a zero of the resultant even if a leading coefficient vanishes at the projected value. An irreducible rational polynomial with a unit-circle root must be proportional to its reciprocal. If every product is automatic, record the assignment as a possible curve assignment at all projected values. This is the [projection verifier](projection.py).

Count possible assignments at each retained projected irreducible factor together with all curve assignments. Noncritical projections have at most nine records. The critical list has [19 factors of degrees up to six for row 1](critical-1.txt), including two possibly persistent curve assignments, and [14 factors of degrees up to ten for row 3](critical-3.txt), with no curve assignments. Factors whose roots cannot be on the unit circle are rejected by writing the reciprocal polynomial in terms of \(w+w^{-1}\in[-2,2]\). Choices where the core is identically degenerate are impossible.

For a remaining projected irreducible \(h\) work in the number field \(K=\mathbb Q[\alpha]/h(\alpha)\), substitute \(w=\alpha\), and re-evaluate **every** triple assignment, without using the projected seed counts to restrict the list. For each pin the one-variable norm equation, forbidden divisors, and all mandatory palette products impose univariate gcds as before. Let \(f\) be a resulting squarefree support polynomial in the remaining phase \(T\). The inverse map \(\alpha\mapsto1/\alpha\) induces complex conjugation at each physical embedding of \(K\), so a unit-circle solution must also vanish on the coefficient-conjugate reciprocal of \(f\). The [fiber verifier](fibers.py) intersects these conditions and splits the resulting supports into pairwise coprime blocks by gcd, tracking which assignments occur on each block. This counts compatible parameter roots for all embeddings at once. For every critical fiber tested in either row there is at most **one** admissible pin record at any remaining phase. Therefore the global upper bound of nine noncentral sites holds at every projection; with six anchors and the possible centre this gives at most sixteen total sites.

From this directory, the arguments 1 and 3 to projection.py recompute both candidate lists and verify agreement with the saved polynomials. Run fibers.py separately with each row number to test its entire list. Coordinate and polynomial equality are exact throughout.

## Effective bounds in the two seven-chord families

Take the union of the zero sets of every nonzero norm equation and every nonzero equality in a mandatory palette product, over all seeds. Remove powers of the two phase variables. If an admissible phase pair lies on just one absolute irreducible component of this union, that component must support each of its valid seeds generically. Indeed, each required equation or product vanishes at the point, so one of its factors must contain that same component. No forbidden divisor for a valid seed contains the point. The slice counts show that at most nine seeds could then hold. Thus every pair admitting ten pins is an intersection of two distinct components. This gives an explicit finite candidate list without a zero-dimensional decomposition.

The [degree checker](singular.py) finds 12,964 distinct nonconstant polynomials of total degree sum 70,277 in row 0 and 30,358 of total degree sum 271,425 in row 2. If the total degree sum is \(D\), Bézout's theorem bounds all pairwise intersections of distinct absolute components by \(D(D-1)/2\). This gives at most 2,469,393,226 and 36,835,629,600 ordered parameter pairs in the two rows respectively before any individual feasibility tests.

A smaller count uses the equations of each seed separately. For each initial equation and irreducible rational factor \(q\), either every product has an equality divisible by \(q\), or there is a product relatively prime to \(q\). In the second case the seed's isolated points on \(q\) number at most \(\deg(q)\) times the largest sum of degrees of equalities in a mandatory product, by Bézout. Summing this bound across all initial equations and seeds overcounts harmlessly. In the first case \(q\) is a component that carries that seed generically, unless a forbidden divisor contains \(q\). The [component catalog](catalog.py) identifies these rational factors by exact divisibility. It need only factor initial equations for the seeds retained by at least one of the two transverse cuts. Rational polynomials that share no rational factor also share no absolute component, because all equations have rational coefficients.

Outside the union of the isolated seed loci, ten seeds require at least two distinct surviving rational components. For components of bidegrees \((a,b)\) and \((c,d)\) their number of intersection points is at most \(ad+bc\), by Bézout on \(\mathbb P^1\times\mathbb P^1\). The slice counts still apply if a rational component splits into conjugates over the algebraic closure, since divisibility of a rational equality by any one absolute factor implies divisibility by its rational irreducible factor.

| Row | Rational components | Bound for isolated seed loci | Bound for component crossings | Bound for ordered pairs admitting ten pins |
|---:|---:|---:|---:|---:|
| [0](catalog-0.txt) | 12 | 1,218,030 | 236 | 1,218,266 |
| [2](catalog-2.txt) | 112 | 3,201,937 | 198,640 | 3,400,577 |
