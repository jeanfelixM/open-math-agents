# Seventeen points containing a regular hexagon

**Theorem.** If seventeen distinct points in the real plane include the six vertices of a regular hexagon, at least two positive distances each occur on at most seventeen unordered pairs. Its other eleven points can lie anywhere in the plane.

The distance-count obstruction alone would give a false proof. There is a seventeen-point set with exactly this hexagon on the unit circle, at most four points on any line, and only eight distances. Its distance multiplicities are \(33,22,19,32,11,7,10,2\). The theorem correctly predicts at least two rare distances in this example. [Coordinates and checks](../six-extensions/rigid-four.md)

Suppose the theorem failed. Pair counting, the diameter graph and the previous line and circle theorems give at most eight distances, at most four sites per line and at most six per circle. Normalize the hexagon to the sixth roots of unity and put \(E=\mathbb Q(\sqrt{-3})\). Its three squared chord lengths are \(1,3,4\). At most two further sites belong to \(E\). Otherwise at least nine sites have all squared lengths rational. The [nine-site field theorem](../six-field/field-inheritance.md) puts all squared distances in \(\mathbb Q\) at this scale, and the [rational squared-distance theorem](../seven-global/ramification.md) gives both rare distances.

## Points determined by one or two old distances

Call a squared distance to a hexagon vertex *old* if it is \(1,3\) or \(4\). Handle the centre separately. Among the off-circle noncentral points, let \(\mathcal A\) consist of those with at least two old hits, or one old hit and an equal-distance pair of vertices. These positions form a finite list. Two old hits specify two circles, while equal distances to two vertices specify a diameter line through the centre. Intersecting that line with one old circle again gives at most two positions.

If four or more members of \(\mathcal A\) coexist under the counterexample hypotheses, they belong to the same one of five concentric regular hexagons rotated by thirty degrees. The squared radii of these five hexagons are
\[
        2,\quad (7\pm\sqrt{33})/2,\quad (9\pm3\sqrt5)/2.
\]
This finite assertion is checked against the coordinate boxes, their field constraints and all mutual distances. Four vertices of a regular hexagon realize all three chord lengths, since any set of four indices in \(\mathbb Z/6\) meets each of its translates. The original chords, the three pin-to-anchor values and those three ring chords consequently determine the full palette. For each of the five palettes, trilateration at three anchors with all \(8^3\) label assignments gives precisely **seven** possible additional points, the six rotated vertices and the centre. All mutually fit, for a maximum of thirteen sites. [Five-ring argument and certificates](../six-extensions/regular-hex-finite.md) · [Exact five-palette trilateration](../six-extensions/regular-hex-finite-palette.py)

It remains to consider \(|\mathcal A|\le3\). Even allowing the centre, at least \(17-6-3-1=7\) further points are required. Call these seven or more points free.

## What their shared squared distances imply

There are five available new labels. A free point seeing one old value has all six anchor distances distinct and uses all five new labels. A free point seeing no old value has a repeated distance and lies on one of the six pair-bisector axes. It sees four distinct new labels on a vertex axis, or three on an edge-midpoint axis. Each axis contains a nonzero vector of \(E\), including the perpendicular bisectors of opposite pairs.

We use three consequences of matching values at circle anchors, proved in the [heptagon argument](../six-extensions/rigid-hept.md).

* If two observers on \(E\)-directions share two distinct anchor distances and one is outside \(E\), both are outside \(E\) and their radii coincide. Indeed, subtracting two matched squared-distance equations makes their radial parameters proportional over \(\mathbb Q\), and the quadratic coefficient of a remaining equation must then vanish.
* Three matches determine an invertible linear correspondence over \(\mathbb Q\) in \(E\)-coordinates. It preserves membership in \(E\) and the property of having an \(E\)-direction.
* If two observers outside \(E\) match at five distinct values, they have the same radius. For directions outside \(E\), all five matches force an affine correspondence between five anchor sites. An affine map carrying five points of a unit circle to five points of that circle maps the whole circle to itself and is orthogonal.

If any free point uses five new labels, it shares at least three with every axial free point and five with every other point of its type. Thus the free points are all in \(E\), or are all on one concentric circle. In the latter conclusion use the three-match correspondence to obtain \(E\)-directions whenever an axial point participates. If none uses five but some uses four, all free points are axial and that four-label point shares at least two values with every other. The same dichotomy holds. In these cases the free points number at most two or six, contradicting the required seven.

## Three labels on edge-midpoint axes

All remaining free points lie on the six rays through the edge midpoints. A point at radius \(r>0\) sees the three squared values
\[
              S(r)=\{1+r^2,\ 1+r^2-\sqrt3\,r,\ 1+r^2+\sqrt3\,r\}.
\]
Their mean determines \(r\). Distinct radii with at least one observer outside \(E\) share at most one label by the two-match lemma. If there are two such radii with observers outside \(E\), their triples share exactly one and exhaust the five slots. No third off-field triple can meet both in at most one value. Each of the two existing triples has at most one rational value, since differences between its projection levels are nonzero rational multiples of the nonrational parameter \(\sqrt3 r\). Their union therefore cannot contain the three rational values of a point in \(E\). If there is only one off-field radius, a triple from \(E\) uses three rational values. At most one is in the off-field triple; the other two use both remaining slots. All in-field triples must consequently be these same three values and have the same radius. The cases where all points lie in \(E\) or all have the same radius were already excluded.

There are now two radii \(r\ne s\). Set \(u=\sqrt3 r,\ v=\sqrt3 s\), naming them so at least four of the seven free points have radius \(r\). Their angular indices occupy subsets \(A,B\) of \(\mathbb Z/6\) with \(|A|+|B|>6\). Hence \(A-B=\mathbb Z/6\), and \(A-A=\mathbb Z/6\) since \(|A|\ge4\). After multiplying all squares by three, the four cross distances and three internal distances
\[
       u^2+v^2+k uv\quad(k=-2,-1,1,2),\qquad u^2,\ 3u^2,\ 4u^2
\]
must each be among
\[
        3,9,12,\quad 3+u^2+3a u,\quad 3+v^2+3b v,\qquad a,b\in\{-1,0,1\}.
\]
The two triples also have a common value, so \(u^2-v^2+3a u-3b v=0\) for some \(a,b\).

This last test has a short exact calculation. Factor these nine common-value equations over \(\mathbb Q\), discarding \(u=\pm v\). Fix any remaining irreducible factor \(q(u,v)\). For each of the seven required values \(h\) take the union, over available labels \(l\), of the irreducible factors of \(\operatorname{Res}_v(q,h-l)\). A zero resultant makes that requirement vacuous on this component. Otherwise any true value of \(u\) is a zero of a retained factor. Intersect the sets over the nonvacuous requirements, then take the union over \(q\). Only \(u-1\) and \(u+1\) remain. [Short rational resultant checker](../six-extensions/hex-crosses.py)

Thus \(u=1\). An edge-midpoint ray at radius \(r\) has point \(r e^{i\pi/6}\) times a sixth root of unity, with \(r e^{i\pi/6}=u(1/2+i\sqrt3/6)\). All four or more points on the \(r\)-ring are therefore in \(E\), violating the two-site field allowance. This eliminates the last case and proves the theorem. A second calculation independently classifies the possible positive radius pairs and proves a seven-site upper bound on all off-circle sites in the mixed case with exactly one shared new label. [Independent real-root verification](../six-extensions/regular-hex-free.md)
