# Four freely placed points and 29 prescribed anchor orientations

Let $S$ be the 32-point integer configuration in `sat/check_certificate.py`. Its point of index $i$ is $(2i,h_i)$, where `HEIGHTS` lists the $h_i$ in order. An order type specifies the signs of the determinants of all ordered triples. The heptagons below may contain other points.

**Statement checked by the full replay.** For any three deletions from $S$, every set of 33 planar points in general position containing the order type of the 29 survivors has a strictly convex heptagon. A simultaneous reflection is allowed. Consequently, a 33-point counterexample to the Erdős–Szekeres conjecture could share at most 28 points' order type with $S$. The largest size of a heptagon-free configuration containing each of the 29-point types is exactly 32, as witnessed by $S$.

## The geometric certificate

There are 1,802 variable triple signs. The other $\binom{29}{3}$ signs are fixed by the anchor order type. The proof assumes that no seven points are in convex position and derives a contradiction using four types of input clauses.

* **Determinant signs.** For four distinct sites, the four signed affine minors have both signs, because their sum is zero. At each pivot $t$, the three signed products $[tab][tcd],-[tac][tbd],[tad][tbc]$ have both signs by the Grassmann–Plücker identity, where $[ijk]=\det(j-i,k-i)$. For each proposed input clause of this type, the checker exhausts every orientation assignment on the clause's sites that obeys the fixed anchor signs and falsifies the clause. All such assignments violate one of these identities.
* **Choosing labels.** Write $s_p=\operatorname{sign}[01p]$ for each of the four new points. Writing $a_0$ for anchor 0, multiplication by $s_p$ places the vector $p-a_0$ on the positive side of the directed line from anchor 0 to anchor 1. Order the four resulting vectors by angle in that open semicircle and label the points accordingly. No two normalized rays agree, by general position. This proves $s_p s_q[0pq]>0$ for $p<q$.
* **One new point.** A clause can rule out an insertion of one new point into a convex old hexagon. The checker identifies six anchors that furnish the witness and verifies all 35 orientations of the resulting cyclically ordered heptagon by a finite truth table.
* **Two, three, or four new points.** The proof lists a proposed cyclic order on seven points and an order in which to insert the new vertices. The old vertices form a convex pentagon, quadrilateral or triangle as checked directly from the anchor orientations. At every insertion, let $a,b,c,d$ be successive old vertices around the replaced edge $bc$, allowing $a=d$ for a triangle. To insert $p$ between $b$ and $c$, the negation of the clause must imply $[abp]>0$, $[bpc]>0$, and $[pcd]>0$. These three conditions force the new cyclic polygon to be strictly convex. The checker verifies the implication for each polygon size from 4 through 7 by exhaustively assigning its still-free signs, imposing the two determinant identities, and checking that all triples in the proposed order are positive. Applying the implication one vertex at a time proves that the final seven sites form a convex heptagon.

Every remaining propositional clause, including the final empty one, is verified by reverse unit propagation from previously checked clauses. The replay uses integer arithmetic and the Python standard library. The SAT solver and the numerical arrays used to discover clauses play no role in verification.

## Reproducibility

The proof uses 116 representatives for the $\binom{32}{3}=4,960$ deletions. The file `triple-classes.json` supplies the point bijection and possible reflection from each deletion to its representative. For every bijection the verifier checks all $\binom{29}{3}=3,654$ anchor triple signs. It also checks that the original set is in general position and has largest convex subset of size six.

The completed replay checked 1,618,462 input clauses and 286,103 reverse-unit-propagation steps. The 116 compressed certificates occupy 37,305,251 bytes. The per-case counts and SHA-256 values are in `four_search/verification.json`.

To replay all the geometric clauses, propositional deductions and order-type isomorphisms, run this command from the directory containing the `four_search` and `sat` directories and `triple-classes.json`.

```
python -B four_search/check_four.py --all
```

The original Erdős–Szekeres question asks about every 33-point set. An unrestricted counterexample could avoid all the prescribed 29-point anchor order types and would still have to be considered. [Erdős Problem 107](https://www.erdosproblems.com/107)
