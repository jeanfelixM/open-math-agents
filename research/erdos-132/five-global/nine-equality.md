# The 24 extremal configurations with a circular core

**Theorem.** Up to Euclidean similarity, exactly **24** twelve-site planar sets determine at most eight distances and have a circle with at least nine sites and at least one noncentral site off its circumference. Each of the 24 sets determines exactly eight distances. Nine classes have ten sites on that circle; the other fifteen have nine. The twelve-site maximum and the nine classes with ten circular sites were proved previously. [Cardinality theorem](nine-on-a-circle.md) · [Ten-site equality cases](ten-on-a-circle.md)

## Twelve classes from a regular nonagon

Let \(w=\exp(2\pi i/9)\). Start with all nine vertices \(1,w,\ldots,w^8\). For one entry in the following table add the three sites \(rw^j\) with \(j\) in the indicated triple. The real radius \(r\) is signed. Write

\[
a=2\cos(\pi/9),\qquad b=-2\cos(2\pi/9),\qquad c=-2\cos(4\pi/9).
\]

| \(r\) | Allowed triples of exponents |
|---|---|
| \(a\) | \((0,1,2),\ (0,1,5),\ (0,3,6)\) |
| \(b\) | \((0,1,2),\ (0,2,4),\ (0,3,6)\) |
| \(c\) | \((0,1,5),\ (0,2,4),\ (0,3,6)\) |
| \(-1-a\) | \((0,1,2)\) |
| \(-1-b\) | \((0,2,4)\) |
| \(-1-c\) | \((0,1,5)\) |

## Three classes from a regular dodecagon

Let \(u=\exp(\pi i/12)\). Remove the three indicated vertices \(u^{2j}\) from the dodecagon \(\{u^{2j}:0\le j<12\}\). Add the centre and the two indicated sites. Use

\[
A=2\cos(\pi/12),\qquad B=\sqrt2,\qquad C=2\cos(5\pi/12).
\]

| Removed exponents \(j\) | Sites added along with the centre |
|---|---|
| \((0,1,2)\) | \(-Au,\ -Au^3\) |
| \((0,2,7)\) | \(Cu^7,\ -Cu^9\) |
| \((0,3,6)\) | \(-Bu^3,\ -Bu^9\) |

## Completeness and exact realization

The nine-site theorem reduces a twelve-site equality case with exactly nine circular sites to nine vertices of a regular polygon of order \(M=9,10,12\) and three off-circle sites. Its modular certificate embeds the union of possible pin positions injectively into ordered pairs of quadratic-field residues, preserving equal distances. An off-circle site is the centre or \(r u^j\), where here \(u=\exp(\pi i/M)\). At least one distance to a circular site has an old squared chord length \(\ell\); hence the candidate signed radius solves \(X^2-(u^k+u^{-k})X+1-\ell=0\) for some \(k\). The chosen reduction is injective on the distinct roots of these quadratics, including their common roots. [Proof of injectivity and moduli](nine-on-a-circle.md#the-finite-polygons)

For each normalized hole mask the equality checker enumerates **all** three-element subsets of modular candidate positions compatible with the eight-label budget, testing both pin-to-core and pin-to-pin distances. Under the dihedral symmetries preserving the holes, there are 90 triples in twelve orbits for \(M=9\), no triples for \(M=10\), and one triple for each of the three displayed dodecagon masks. All other dodecagon masks give none.

To lift a representative, factor each old-hit quadratic over \(\mathbb Q(u)\) and map every linear-factor root to its modular residue. Every radius in the fifteen surviving representatives has such a root. The program identifies each lifted root with the cosine expression in the tables by equality in the cyclotomic field. It computes all \(\binom{12}{2}=66\) squared distances there as products of a coordinate difference and its conjugate, and obtains precisely eight distinct nonzero values in each configuration. This also supplies the lower bounds for every listed orbit. [Exact enumeration and lift](nine-equality.py)

The circular core is unique because two distinct circles have at most two common sites and \(2\cdot9-2>12\). With the core radius normalized and its centre at zero, a similarity preserving the core reduces to a rotation or reflection. A dodecagon containing nine fixed dodecagon vertices is uniquely determined by its centre, radius and any one of these vertices. Thus the relevant symmetries are exactly those used in the orbit counts. The nine vertices of a regular nonagon cannot lie in a regular dodecagon since \(9\nmid12\), so the two tables are disjoint up to similarity. The earlier ten-circular-site classes are distinguished by core size.
