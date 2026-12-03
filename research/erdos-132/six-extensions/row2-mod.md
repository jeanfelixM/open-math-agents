# Projective modular certificates for six circular sites

Take the six distinct sites \(z^i w^j\), \(0\le i\le2,\ 0\le j\le1\), on the unit circle, with seven distinct positive chord lengths. In an eight-distance extension let \(N\) count all noncentral sites off this circle. If \(z\) is a primitive twelfth root, then \(N\le9\), for every unit phase \(w\). If \(5z^4+8z^2+5=0\), then \(N\le8\), again for every \(w\). Thus a set with these parameters and exactly six sites on the circle has at most sixteen or fifteen sites, respectively.

The certificate fixes \(z\) but permits arbitrary \(w\). It uses the [two-variable pin equations](six-extensions.md) and exact univariate arithmetic in finite fields. It tests all 2,317 seed records. A shared location where the reduced anchors collide, or a zero or infinite residue for \(w\), is retained whenever its equations permit it.

## Necessary equations on the projective line

Let \(h\) be the irreducible rational polynomial of the fixed unit phase \(z\). Choose an odd prime \(p\) and a nonzero residue \(r\) giving a simple root of one monic irreducible factor \(g(S)\) of \(h(S^2)\). The certificate checks that the monic factors are integral at \(p\) and that exactly one factor vanishes at \(r\). Set \(K=\mathbb Q(s)\) for a root of \(g\) with \(s^2=z\). Some such root lies over each conjugate of \(z\). Reduction \(s\mapsto r\) gives a prime of \(K\), and reductions of conjugate coefficients of the pin equations use \(s^{-1}\mapsto r^{-1}\).

For each assignment of three old labels, the [record generator](projection.py) supplies one norm equation \(f=0\) and several rows \((f_1,\ldots,f_b)\), each requiring at least one entry to vanish. These are rational polynomials in the two phases. Set the fixed phase equal to \(s^2\) and use \(W\) for the other phase. Each equation has a conjugate reciprocal counterpart obtained by substituting \(s^{-2},W^{-1}\), since both phases have absolute value one. These necessary equations remain valid even though the chosen prime need not be invariant under conjugation.

The old labels are nonzero and distinct in the original problem. For \(B=\pm s^j\), \(-9\le j\le9\), test by exact polynomial remainders modulo \(g\) whether \(W=B\) would make an old label zero or two old labels equal. For each such forbidden value, remove from each equation \(f(W)\) any certified powers of \(W-B\) **before** using its zero locus as a condition. Removal of \(k\) powers requires every Taylor coefficient of orders \(0,\ldots,k-1\) at \(B\) to vanish in \(K\). To check this, substitute \(W=\pm S^j\), multiply the resulting Laurent polynomial by a monomial to clear negative powers, and divide by \(g(S)\) over the rationals. A monic divisor \(W-B\) has locally integral coefficients. Therefore its removal commutes with reduction and can be implemented by division in \(\mathbb F_p[W]\) after those Taylor tests. The program treats at most one forbidden lift per residue and leaves any uncertified factor in place. The same procedure applies in the reciprocal chart before inversion.

Homogenize each quotient to the original degree bound in \(W\) minus the number of powers removed. This upper degree bound can exceed the exact degree after the fixed phase is specialized, which only admits further roots at infinity. Reduce on the entire projective line. In the reciprocal chart this requires reversing coefficients at the specified homogeneous degree. Intersect the finite root loci by polynomial gcd, use a product for the disjunction in each row, and separately evaluate every homogeneous condition at infinity. A polynomial which reduces to zero places no restriction. Factor the resulting univariate support for each seed. Its irreducible factors count all possible residues in an algebraic closure, including those outside the prime field. A true algebraic \(w\) has a projective residue at an extension of the chosen place, so it remains in the computed supports. If a realization with arbitrary real \(w\) exists, either a nonzero specialized polynomial already forces \(w\) algebraic, or the real algebraic transfer principle gives an algebraic realization with the same distance equalities and inequalities, fixing the real algebraic core phase. Thus the bound applies to transcendental phases as well.

## Translating residue records into a number of points

At a finite support block \(q\), first bound \(N\) by the number of eligible seed records: distinct true pins require distinct records. This bound always applies, including at a bad reduction. If all six anchors remain distinct with seven nonzero old labels in \(\mathbb F_p[W]/q\), evaluate the trilateration formulas there. The determinant for each triple is a unit by distinctness of the circle anchors. Every noncentral pin uses at least four old hits because one new squared label can occur at most twice against the core.

Different pins in a single eight-distance configuration give different reduced positions at such a block. All old labels remain distinct. The only possible ambiguity is at the residue of the one globally new squared label. A noncentral reduced point \((X,Y)\) takes any one projected distance at at most two of the six reduced sites \((v,v^{-1})\): the equation \((X-v)(Y-v^{-1})=c\) becomes a nonzero polynomial of degree at most two in \(v\). The reduced centre is impossible, since at least two distinct old labels occur among four true old hits. Consequently at least four anchors give unambiguous old labels for any two lifts of the same reduced position. Three of these determine identical true coordinates. Reduction to an original anchor is likewise impossible for an exterior pin, because its old hits would agree with that anchor's true labels. Other reduced positions on the circle are retained.

Count the distinct surviving positions which use only old residues, and add the largest number using just one common fresh residue. This yields a second upper bound. For a linear block the program also gives an independent upper check using all \(7^2\) assignments at each of the three matching pairs \((z^i,z^iw)\), without relying on selection of trilateration records. The infinity count remains a raw record bound.

## Two complete fibers

Use \(h(Z)=Z^4-Z^2+1,\ p=1009,\ r=648\). Two records have unrestricted finite support; at most four records support infinity. At finite roots the raw maximum is 21 records. Residue geometry on the large linear blocks and three quadratic blocks reduces the global maximum to nine. The count outside the large blocks uses the original seed bound.

For \(h(Z)=5Z^4+8Z^2+5\), all four roots lie on the unit circle since \(z^2+z^{-2}=-8/5\). They have infinite order because a rational algebraic integer would be an integer. This fiber is a [catalogued component crossing](catalog-2.txt). One component has \(w^2-w+1=0\), and another has polynomial
\[
        (z^4+1)(2w^2+3w+2)+z^2(3w^2+5w+3).
\]
On the former curve the latter reduces to \(w(5z^4+8z^2+5)\). Fixing this \(z\) and testing **all** \(w\) using \(p=557,\ r=68\) gives no unrestricted or infinite support. The raw maximum of 19 becomes eight after residue geometry.

From this manuscript's directory run

~~~
python -B row2-mod.py "w**4-w**2+1" 1009 648 --require-at-most 9
python -B row2-mod.py "5*w**4+8*w**2+5" 557 68 --require-at-most 8
~~~

The variable name in the first argument is the polynomial reader's convention for the fixed phase \(z\). The checker uses SymPy and the [same pin-equation sources](reproduction.md) as the six-family manuscript. Its optional projection argument accepts a row-2 projection certificate as an additional source of necessary seed restrictions. [Exact checker](row2-mod.py)
