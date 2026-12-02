# Extremal signed areas with parallel fibers

**Theorem.** Every planar seventeen-site set whose rational affine rank is at most three has at least two distinct distances, each occurring on at most seventeen unordered pairs.

There are 136 unordered pairs. If only one distance is rare, nine distinct distances would need at least $1+8\cdot18=145$ pairs. Thus a counterexample has at most eight distances, as required by the five-collinear classification below.

The [Gram-matrix reduction](gram-three.md) treats all cases except the following. Choose rational coordinates \(p_i\in\mathbb Q^3\) of the sites using a rational affine basis, so that their Euclidean positions are \(Lp_i\) for a real linear map \(L\) injective on \(\mathbb Q^3\). A rational rank-two form \(H\) identifies equal Euclidean squared lengths and has split indefinite quotient. Thus equal original labels always have the same \(H\)-value. The preimages, on the given sites, of points in the plane quotient by \(\ker H\) will be called fibers. Their original sites lie on parallel lines. The case where all fibers have size at most two is already treated by the Gram-matrix reduction. A fiber of size at least five gives five collinear sites, also previously settled. We therefore assume that every fiber has size at most four and at least one has size three or four. [Five-collinear theorem](../five-result/seventeen.md)

Make the fiber direction vertical in the Euclidean plane. Factor the quotient form, changing the sign of one factor when treating the negative extremum, as the signed rectangular area \(H=(\Delta u)(\Delta v)\). The original *horizontal* coordinate is a nonzero real linear functional \(\alpha u+\beta v\) on this quotient, because it annihilates \(\ker H\). The collinear Euclidean case is immediate. The quotient sites span the quotient plane, since the original rational displacement coordinates span \(\mathbb Q^3\).

## A nonzero extremum with at least one triple fiber

Select the largest positive signed area \(K>0\), if any. The same argument applies to the most negative area of the original form by changing its sign. Orient each extremal pair from the lower site in both coordinates to the upper. The incident lower and upper sites form disjoint antichains. Order each by increasing first coordinate. As shown by the strict rectangle inequality, the resulting extremal index pairs form a chain in the product of these two orders. Their undirected graph is a forest. Indeed an undirected cycle would have a lowest indexed lower vertex. The edge from this vertex to its larger indexed cycle neighbor and the other edge at its smaller indexed neighbor are inverted. [Rectangular-area lemma](rectangles.md)

Take the **largest Euclidean length** \(R\) among original pairs of \(H\)-value \(K\). For any extremal quotient edge, all pairs between its two fibers have this \(H\)-value, and hence Euclidean length at most \(R\). A fiber \(v\) has vertical-coordinate interval with centre \(b_v\) and half-width \(h_v\ge0\), zero for a singleton. The largest vertical separation across an edge \(vw\) is

\[
                |b_v-b_w|+h_v+h_w.
\]

Since the horizontal separation is fixed, at most two original pairs over \(vw\) have length \(R\). Call an edge *active* if \(R\) occurs and *double* if it occurs twice. At a double edge \(b_v=b_w\) and \(h_v+h_w>0\). Its two attaining pairs use opposite interval endpoints, including the case where one fiber is a singleton. A singleton–singleton edge cannot be double.

There are two restrictions on double edges.

1. **Each nonsingleton has at most one singleton double neighbor.** If distinct singletons \(a,b\) both give double edges at \(v\), in the original plane they lie on the perpendicular bisector of the extreme pair of \(v\) and are equidistant from each endpoint at the prescribed length \(R\). Their midpoint equals the midpoint of the two extremes of \(v\). This midpoint identity lifts to the exact rational vectors in \(\mathbb Q^3\), because \(L\) is injective there. It therefore holds in the quotient, where \(a,b\) are opposite relative to \(v\). Their signed area is \(4K\), contradicting extremality.
2. **Each nontrivial connected component of the double-edge graph has at most two singleton leaves.** Order its edges by the product chain. Consecutive edges in this list share an endpoint: otherwise there would be a strict increase in both indices between them, disconnecting every earlier edge from every later edge. Suppose a singleton leaf were on an interior edge. The preceding and following edges must then both meet its nonsingleton neighbor \(v\). For these three edges the oriented first-coordinate displacement \(t=\Delta u>0\) varies strictly monotonically: one index is fixed, and the other varies strictly. The other oriented displacement is \(K/t\). At each double neighbor \(w\) the Euclidean squared-length equation is

   \[
      (h_v+h_w)^2=R^2-\left(\alpha t+\frac{\beta K}{t}\right)^2 .
   \]

   The squared horizontal displacement on the right is strictly convex in \(t>0\): its second derivative is \(2\alpha^2+6\beta^2K^2/t^4>0\). At the middle value of \(t\), the nonnegative \(h_v+h_w\) is consequently strictly greater than the smaller of its two outer values. Since all three candidate \(h_w\) are nonnegative, the middle neighbor cannot have zero half-width. Only the first and last edges can therefore support singleton leaves. If the component is a single edge, it has at most one singleton endpoint.

## Counting the original pairs

Write \(m\) for the total number of quotient sites and \(k\) for the number of nonsingleton fibers. The original size is

\[
                 n=m+k+h,\qquad
                 h=\sum_{v:\,|v|\ge2}(|v|-2)\ge1.
\]

Let \(c_0\ge1\) be the number of components of the active forest on all \(m\) vertices, counting isolated vertices. Its edge count is \(m-c_0\). If there are no double edges, the multiplicity of \(R\) is already at most \(m-1\). Otherwise write \(c\) for the number of nontrivial double-edge components, and \(s,d\) for the numbers of incident singleton and nonsingleton vertices. There are \(s+d-c\) double edges. Thus the original multiplicity of \(R\) equals

\[
                  (m-c_0)+(s+d-c).
\]

If it exceeds \(n\), then \(s\ge c+c_0+(k-d)+h+1\ge c+3\). Among the \(s\) singletons at most \(2c\) are leaves. Their total number of double incidences is at least \(s+\max(0,s-2c)\). Every incidence uses a different nonsingleton by restriction 1, so \(d\) is at least this quantity. In particular

\[
                 17=n\ge s+2d+h
                   \ge3s+2\max(0,s-2c)+1 .
\]

If \(c\ge3\), then \(s\ge6\) and the last bound is at least 19. If \(c=2\), then \(s\ge5\) and the bound is at least 18. Thus \(c=1\) and \(s\ge4\), with equality throughout: \(s=4,d=k=6,h=1,m=10,c_0=1\). The unique nontrivial double-edge component spans all ten quotient sites. It has nine edges. Since the entire signed extremal graph is a forest, these nine comprise the full signed extremal bucket, and all are double edges. Five of the nonsingletons are pairs and one is a triple.

The six nonsingletons supply exactly six edges to singletons, one at each nonsingleton. Indeed the four singleton vertices have at least six incidences by restriction 2, and restriction 1 permits at most six. Across the six corresponding fiber pairs there are \(5\cdot2+3=13\) original pairs in total. The remaining three edges join nonsingletons and each contributes at most \(3\cdot2=6\) original pairs. Hence the full bucket has at most \(13+3\cdot6=31\) original pairs. It contains at least two Euclidean labels: over a nonsingleton–nonsingleton double edge, the interval endpoints also realize a strictly shorter length, as \(|h_v-h_w|<h_v+h_w\). Two labels of multiplicity at least eighteen require at least 36 pairs. Since a Euclidean label cannot occur in another signed bucket, this bucket contains a rare label even in the exceptional counting case. In all other cases its largest Euclidean length \(R\) already has multiplicity at most seventeen.

## Both signs and a single sign

When both signs occur, the positive and negative extremal buckets each provide a rare label by the preceding argument. These labels are different.

If only one nonzero sign occurs, make it positive and order the quotient sites as a coordinatewise weakly increasing chain. They have at least two different positive values because there are \(m\ge\lceil17/4\rceil=5\) distinct quotient sites spanning a plane. More explicitly, on the chain every pair with positive product has a strictly larger product whenever either endpoint is extended outward. If only one positive product occurred, its pair would therefore consist of the two extremes, and each other site would have to be one of the two remaining rectangle corners; these corners are incomparable. The largest positive value is realized by at most one quotient pair and the second largest by at most two. A pair of descending rank \(j\) must begin at one of the first \(j\) sites, by extending its left endpoint outward, and from a fixed starting site positive products strictly increase with the other endpoint.

Each of these two buckets thus contains at most \(2\cdot4^2=32\) original pairs. If it contains two or more Euclidean labels, at least one is rare. If it is monochromatic, its only label is the maximal Euclidean length in that bucket. At most two pairs over any quotient edge attain that maximum, giving at most four occurrences. The two positive buckets therefore supply two distinct rare labels. All signed values cannot be zero since the quotient sites span a plane. This completes the rank-three case.
