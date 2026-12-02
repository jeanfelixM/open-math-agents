# Twelve finite regular-host equality cases with exactly eight sites on a circle

**Theorem.** Suppose a twelve-point planar set has at most eight distances and exactly eight sites on a circle. If those eight belong to a regular polygon of order at most 32, there are exactly twelve similarity classes. All realize exactly eight positive distances. The ten octagonal classes each have seven distances occurring at most twelve times. The two dodecagonal classes each have six. The previously established bound for these finite hosts leaves only the regular octagon and eight vertices of a dodecagon as possible cores. [Host bound and reduction certificate](../eight-regular/regular-hosts.md)

## Ten classes based on an octagon

Write \(v=\exp(\pi i/4)\) and take all eight \(v^j\).

- For either \(R=\sqrt2+1\) or \(R=\sqrt2-1\), add the four sites \(Rv^j\) with index set \(\{0,1,2,3\},\{0,1,3,6\}\), or \(\{0,2,4,6\}\). These give six classes.
- Write \(u=\exp(\pi i/8)\). Add a concentric square with vertices \(R u^j\) for \(j=1,5,9,13\). For each \(U=2\cos(\pi/8),2\cos(3\pi/8)\), choose either \(R=(\sqrt{U^2+4}+U)/2\) or \(R=(\sqrt{U^2+4}-U)/2\). These give four classes.

## Two classes based on a dodecagon

Write \(u=\exp(\pi i/12)\). Use core vertices \(u^{2j}\) at the following indices. Each set also contains the centre.

| Core indices \(j\) | Three other sites |
|---|---|
| \(0,1,2,3,4,5,6,7\) | \(A u^5,A u^7,A u^9\), where \(A=2\cos(\pi/12)\) |
| \(0,1,2,3,5,7,8,10\) | \(C u,-C u^3,C u^5\), where \(C=2\cos(5\pi/12)\) |

## Why these lists are complete

Use the modular candidate libraries and injectivity bounds of [the finite-host proof](../eight-regular/regular-hosts.md). Their reductions preserve every equality and distinguish all points in their finite libraries. The [equality verifier](equality.py) searches every four-element subset of those candidates, testing all squared distances among the twelve positions against the eight-label budget. It enumerates the orbits of those four-element subsets under the core stabilizer in the host dihedral group.

An octagon has one additional case because a single pin can see its eight vertices at four entirely new squared distances. If at least two such pins are present the earlier finite library includes them. If just one is present, the three other off-circle sites are in the anchored library. Their modular extra palettes \(S\) have sizes three or four, on 16 and 160 triples respectively. Their genuinely new squared lengths must be among the four supplied by the last pin, so the reductions of its four lengths contain \(S\). Its axis is through a pair of opposite edge midpoints. Write its signed radius \(r\); along any such axis the four different doubled projections \(a\) give its four squared distances \(1+r^2-ra\). Choose any two different labels from \(S\) and try all ordered pairs of distinct projections. Subtracting the two distance equations fixes \(r\) at the chosen prime, because those projection differences are invertible. This also proves an unknown genuine \(r\) admits that reduction. Then test that the resulting four lengths contain \(S\) and that each distance to the three anchored points belongs to the available palette. No triple admits this last pin. This exclusion permits reduced points to coincide or a genuinely new length to reduce to an old one.

The octagon search gives 44 four-site subsets in ten dihedral orbits. In the dodecagon each of the two indicated core masks gives a single compatible four-site subset. All other masks give none. The verifier reduces the listed explicit constructions and matches their dihedral orbits bijectively to those twelve records.

For the first six octagon classes and both dodecagon classes the program evaluates all 66 squared distances in their cyclotomic fields. In the four concentric-square cases it instead computes in \(\mathbb Q(u)[r]/(r^2-Ur-1)\) with \(u=\exp(\pi i/8)\). The discriminant \(U^2+4\) is a nonsquare at the certified prime that splits in \(\mathbb Q(u)\). A square root in the number field would be integral and would reduce to a square root at this prime. Thus the quotient is a field. Both roots are real and their absolute values are the two radii listed for \(U\); changing the sign permutes the square's vertices. The exact calculations yield eight distinct nonzero values for all twelve constructions.

Two eight-site circles in a twelve-point set would share at least four sites, so the core circle is unique. Similarities must preserve it and, after normalization, act by rotations or reflections. A regular polygon on that circle containing a specified core vertex is determined by its order; the two host types have different primitive orders. The stabilizers used above therefore identify precisely the similarity classes.

From this directory run Python on equality.py. Its only nonstandard dependency is SymPy; it imports the modular candidate library from the sibling eight-regular directory.
