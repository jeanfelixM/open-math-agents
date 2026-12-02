# Neither conjugate stretch extremum can contain six labels

**Theorem.** Consider a hypothetical seventeen-point counterexample to the two-rare-distances assertion in which the normalized squared lengths belong to a real quadratic field \(F\). Suppose the conjugate realization is also Euclidean and noncollinear. For a normalized squared label \(a\), write \(\sigma\) for the nonidentity automorphism and set \(s(a)=\sigma(a)/a\). Each of the largest and smallest stretch ratios occurs on at most **five distinct labels**.

The [real-ordering obstruction](rectangles.md) supplies the conjugate Euclidean realization in every counterexample of this type. We use the [five-collinear result](../five-result/seventeen.md) to bound collinear subsets by four. Pair counting bounds the number of labels by eight, and all but the diameter occur at least eighteen times. The theorem concerns the two extremal ratios only. When the ratio field is quadratic, two labels have the same ratio if and only if their quotient is rational.

## A plane counting lemma for a contraction

Let \(f\) be an injective map between two finite planar point configurations, nonincreasing all pairwise distances. Call a pair *tight* when its distance is unchanged. Suppose that among 17 source sites no five are collinear. If the tight graph contains no clique of size seven, it has at most **88 edges**.

On any tight clique \(C\), \(f\) agrees with a Euclidean isometry. After aligning its image, a point \(x\) of the source inside \(\operatorname{conv}C\) is fixed: average \(|f(x)-c|^2\le |x-c|^2\) over a convex combination of sites \(c\in C\) with mean \(x\). The excess on the left is \(|f(x)-x|^2\). Thus a maximal clique contains every site in its convex hull. For a site \(x\) outside a maximal clique its image is different from \(x\). The inequalities \(|f(x)-c|\le|x-c|\) put all sites of \(C\) in one closed half-plane bounded by the perpendicular bisector of \(x,f(x)\). All tight neighbors of \(x\) in \(C\) lie on this supporting line if any exist.

Two maximal noncollinear tight cliques have convex hulls with disjoint interiors. More generally, suppose tight cliques \(A,B\) have a common hull point given by convex weights \(\lambda_i,\mu_j\) on their respective sites. The identity

\[
 \sum_{ij}\lambda_i\mu_j |a_i-b_j|^2
 =\operatorname{Var}_{\lambda}(A)+\operatorname{Var}_{\mu}(B)
   +\left|\sum_i\lambda_i a_i-\sum_j\mu_j b_j\right|^2
\]

also holds for the images. The two variances are unchanged since the within-clique squared distances are unchanged. The last term vanishes in the source and is nonnegative in the target. Since each cross-distance is nonincreasing, all cross-pairs with positive weights must be tight. For a point interior to a polygon these weights can be chosen positive on all its sites. This proves interior disjointness and shows that a tight segment whose relative interior meets a polygon interior belongs to the corresponding clique. It also shows that two transversely crossing tight segments lie in a common noncollinear tight clique.

Consider next a maximal collinear tight clique of \(q\ge3\) sites. Every site strictly between its ends has no tight neighbor outside the clique. Indeed a neighbor from off its line, after aligning the clique, either is fixed or has its equality bisector supporting the clique at this interior site. In the latter case the bisector contains the clique line. In both cases the neighbor is tight to the entire clique, contradicting maximality. For a collinear outside site the same argument gives the same conclusion. Thus the \(q-2\) interior sites of every such clique are private to it. Removing them while keeping both ends costs \(\binom q2-1=(q-2)(q+1)/2\) edges, at most \(5/2\) per site since \(q\le4\). Private sites cannot simultaneously belong to another maximal clique.

Write \(n'\) for the number of remaining sites. Their convex hull stays two-dimensional since the removed sites were between retained endpoints. Triangulate them while respecting the boundaries of all maximal noncollinear clique polygons, subdividing collinear sides at any sites on them. Also include the remaining tight segments outside those polygons. These constraints do not cross by the preceding hull argument. A retained tight edge with a site in its relative interior must either belong to a noncollinear clique or have had that interior site removed. Thus all exterior tight segments can be included as individual edges. An endpoint lying on a polygon side is itself a site of that clique by the hull identity. Collinear boundary overlaps between polygons are therefore subdivided at the same sites. The remaining noncrossing edges can be completed to a triangulation, for example by adding segments inside its faces until all bounded faces are triangular.

A noncollinear clique of \(m\le6\) sites and \(h\) boundary sites occupies \(f_C=2m-2-h\) triangles and \(3m-3-h\) triangulation edges, by Euler's formula. Its number of edges in excess of these is at most \((m-3)f_C/2\), as immediate from \(h\le m\). All sites inside its polygon belong to it and are retained. The clique interiors are disjoint, so their triangle counts sum to at most \(2n'-5\). Counting surplus more than once can only increase the upper bound. The total tight-edge count is at most

\[
     (3n'-6)+\tfrac32(2n'-5)+\tfrac52(17-n')
       \ \le\ 88.5 .
\]

Integrality proves the lemma.

## A seven-site tight clique and only two exceptional labels

Scale the conjugate drawing relative to the original until the maximum stretch becomes one, so that \(f\) is a contraction. Normalize a tight pair to have squared length one in both drawings. The resulting source labels are in \(F\); the tight labels are precisely its rational labels and all others are irrational. For the minimum stretch interchange source and target. The five-collinear theorem also applies in the conjugate drawing, which preserves the complete equality pattern and hence would itself be a counterexample.

If at least six labels are tight, at least \(5\cdot18+1=91\) pairs are tight. The counting lemma gives a maximal tight clique \(C\) of size \(m\ge7\), necessarily noncollinear. There are at most two irrational squared labels in the full set. After normalizing a pair of \(C\) to \(0,1\), all its sites belong to \(E=\mathbb Q+i\eta\mathbb Q\) for some nonzero \(\eta\) with \(\eta^2\in\mathbb Q\). Indeed subtraction of the squared distances to \(0,1\) gives rational abscissae, and polarization shows that all products of ordinates are rational. Taking any nonzero ordinate as \(\eta\) gives the assertion. This further normalization divides squared labels by a positive rational and preserves every classification just made.

If all sites belong to \(C\), the theorem on [commensurable squared distances](../seven-global/ramification.md) excludes a counterexample. Otherwise any outside site \(y\) lies outside \(E\), since every site of \(E\) has rational squared distances to all of \(C\) and would enlarge the clique. Each irrational label can occur at most twice from \(y\) to \(C\): three such sites would place \(y\) at their circumcentre, which belongs to \(E\) by subtraction of their squared-distance equations in the rational coordinates \((a,b)\) for \(a+i\eta b\). Thus the rational hits from \(y\) include at least \(m-4\ge3\) sites and lie on a supporting line \(L\) of the clique. They comprise exactly the clique sites on \(L\), by the supporting half-plane argument. Since no five sites are collinear, \(m\le4+4=8\), and at least three sites of \(C\) lie off \(L\). This forces two different irrational labels to occur; write them as \(T,S\).

For each fixed candidate \(L\), translate and divide by a nonzero complex difference between two of its clique sites. This leaves \(E\) unchanged, puts \(L\) on the real axis, and scales squares by a positive rational. Write \(y=x+ih\). The rational squared distances to two clique sites on \(L\) give \(x,h^2\in\mathbb Q\). Since \(y\notin E\), \(h\eta\notin\mathbb Q\). For any clique site \(a+ib\eta\) with \(a,b\in\mathbb Q\), the coset of its squared distance to \(y\) modulo \(\mathbb Q\) is

\[
                           -2b\eta h+\mathbb Q .
\]

Different rational \(b\)'s give different cosets. Hence sites of a fixed distance coset occupy a single line parallel to \(L\).

* If \(T-S\notin\mathbb Q\), there are two nonzero height layers off \(L\), each with at most two sites, one layer for \(T\) and the other for \(S\). There are at most two assignments of these labels to the layers. For each assignment at least one layer has a pair; its two sites are equidistant from \(y\), fixing \(x\) to the midpoint of their abscissae. Fix one off-line site of height \(v\). Two possible heights \(h,h'\) would satisfy \(h^2,h'^2,v^2\in\mathbb Q\) and \(h v,h'v\notin\mathbb Q\). Their distances to that site have the same assigned label, so \(hv-h'v\in\mathbb Q\). Since \((hv)^2,(h'v)^2\in\mathbb Q\), a nonzero difference would imply their sum and then \(hv\) are rational. Thus \(h=h'\). There are at most two outside sites per possible \(L\). The number of supporting lines of \(C\) containing at least three sites is at most \(\lfloor m/2\rfloor\): each uses a distinct polygon side with an additional site in its relative interior, and the number of vertices is at least the number of these sides. This gives \(|X|\le m+2\lfloor m/2\rfloor\le16\).
* If \(T-S\in\mathbb Q\), all of \(C\) lies on two parallel lines, each carrying at least three sites and at most four. The direction is unique, since any transversal meets the two lines in at most two points. There are thus only two possible choices of \(L\). For a fixed \(L\), any two candidate sites have the same height: subtraction of the distance equations to one fixed off-line clique site gives \(hv-h'v\in\mathbb Q\), even if its assigned labels differ, since \(T-S\in\mathbb Q\) and both abscissae and squared heights are rational. The preceding difference-of-squares argument applies. Among any three clique sites on the other line there is an equidistant pair, since only \(T,S\) occur there. Its midpoint fixes \(x\), leaving at most three choices. Consequently \(|X|\le m+6\le14\).

Both possibilities contradict seventeen sites. The proof uses the eight-label budget, the multiplicity threshold, the five-collinear theorem, and the commensurable-squares case. It does not impose a separate circle-occupancy bound. Extremal classes of five or fewer labels, or a six-label class strictly between the two extremal ratios, are not excluded by this argument.
