# Two free radii outside a regular hexagon

Normalize the six vertices of a regular hexagon to the unit circle. Call an off-circle, noncentral site *free* if every distance it sees to the hexagon differs from all three old distances. On an edge-midpoint axis such a site of radius \(r>0\) sees three distinct lengths, each twice. The six oriented directions of these axes form a rotated regular hexagon.

**Seven-site exclusion.** Consider two distinct such radii with exactly one common squared length in their two triples. In a planar set with at most eight distances, their union contains at most six free sites on these six directions.

**Stronger extension bound.** Suppose each of the two radii is occupied, their triples share exactly one length, and at least one of the occupied sites lies outside \(E=\mathbb Q(\sqrt{-3})\) in the normalization with one core vertex at \(1\). Then there are at most seven sites off the core circle in the entire eight-distance set, including the centre if present. In particular if exactly six sites lie on the core circle, the whole set has at most thirteen sites.

## Squared labels and angular differences

Put \(u=\sqrt3r\), put \(v=\sqrt3s\) for the other radius, and order them by \(0<u<v\). Multiply every squared length by three. The old labels are \(3,9,12\), and the free labels at the first radius are

\[
 S(u)=\{3+u^2+3au:a=-1,0,1\}.
\]

The same formula gives \(S(v)\). One common element exhausts the full palette \(P=\{3,9,12\}\cup S(u)\cup S(v)\). It gives an equation \(u^2-v^2+3au-3bv=0\) for some \(a,b\in\{-1,0,1\}\). The scaled squared distance between pins at the two radii is \(u^2+v^2-Cuv\), where \(C=2\cos(k\pi/3)\) and \(C\in\{-2,-1,1,2\}\). A site on these axes lies in \(E\) exactly when its parameter \(u\) or \(v\) is rational. Indeed the oriented position at the first radius is \(u(3+i\sqrt3)\zeta_6^j/6\), and \(E\cap\mathbb R=\mathbb Q\).

If \(A,B\subset\mathbb Z/6\mathbb Z\) are the occupied directions with \(|A|+|B|\ge7\), every translate of \(B\) meets \(A\). Thus all four cross lengths must occur. In particular use \(C=1\). For each rational irreducible factor \(G\) of the common-element equation, discard the excluded lines \(u=\pm v\) and take all resultants \(\operatorname{Res}_v(G,u^2+v^2-uv-L)\) as \(L\) ranges over the nine displayed expressions, counting a shared expression twice. Every resultant in this step is nonzero. A true parameter \(u\) is a root of at least one factor, and symmetry gives the same necessary list for \(v\).

There are 51 distinct irreducible rational factors and 46 distinct positive real roots. The [checker](regular-hex-free.py) encloses each real root by an outward-rounded interval at scale \(2^{80}\), asserting disjointness. It tests a possible triple match and membership of all four cross distances in the palette by interval overlap. Among the ordered pairs only \((1,2)\) survives. Its two triples share both \(1\) and \(7\) in the scaled labels, contrary to the hypothesis. This proves the seven-site exclusion.

## Full extension at two occupied radii

Without a lower bound on the number of free sites only one of the four possible cross distances is forced. The same projection using all four choices gives 78 different factors of degree at least two, of degree at most four, together with linear factors. There are also identically zero resultants. Their only components in \(0<u<v\) are \(v=3-u\), where the pins are opposite, and \(v=u+3\), where they align. Both cases give the old scaled cross label \(9\). Off these lines the full projection has 82 positive candidate values. The one-match, one-cross interval tests leave 42 ordered pairs having at least one irrational member.

On each exceptional line the complete palette has eight distinct polynomial expressions in \(u\). For any extra site choose its three assigned labels \(a,b,c\) at the anchors \((1,0),(-1,0),(1/2,\sqrt3/2)\). In coordinates \(X=12x\) and \(Y=12\sqrt3y\) the two distance differences give

\[
 X=b-a,\qquad Y=X-4(c-a).
\]

An off-circle site satisfies \(a+b\ne12\), and the first distance requires \(3(X-12)^2+Y^2=144a\). For each of the at most \(8^3\) assignments, a nonzero norm polynomial supplies necessary univariate factors. If it vanishes identically, require the observation at each remaining anchor to be in the palette. At an anchor with transformed coordinates \((A,B)\) this demands that \(144a+6(12-A)X-2BY\) equal \(144L\) for some \(L\in P\). A nonidentical disjunction supplies further factors. Assignments surviving identically give polynomial positions. For each pair of those positions test whether their mutual scaled squared length belongs to the palette identically. If no identity holds, collect the factors where an equality could occur. Away from the collected real roots the compatibility graph on these positions has clique number two on each line. Thus at most two off-circle sites occur there.

The two lines yield 406 and 176 positive root candidates before retaining \(0<u<v\) and the off-field condition. Each line expresses \(v\) as a rational affine function of \(u\), so rational \(u\) can be discarded for the stronger theorem. Both lines and the isolated projections together give 303 dyadic parameter-box pairs to check. A box retained because of an interval overlap is permitted to be extraneous.

At each box the checker tries all triples of the nine scaled expressions, including a redundant slot for their common label. It encloses \(X,Y\), checks the norm, and checks every core observation against the palette. Since \(3+t^2-3t=(t-3/2)^2+3/4\), every unscaled distance is at least \(1/2\). Two true positions consequently cannot occupy one hull of widths less than one in the transformed coordinates. Candidate positions are merged only when the hull meets this strict bound. A clique is then necessary in the graph allowing a pair only when its distance interval meets a palette interval. The computation counts the centre as a possible extra site. It excludes assignments with the two fixed antipodal labels \(3,9\) in either order because such a pin is necessarily on the core circle.

| Upper bound on additional off-circle sites | Parameter-box pairs |
|---:|---:|
| 2 | 287 |
| 3 | 12 |
| 4 | 2 |
| 7 | 2 |

Run `python -B regular-hex-free.py` in this directory with SymPy 1.12 to verify both results. The option `--seven-only` checks the shorter seven-site exclusion.
