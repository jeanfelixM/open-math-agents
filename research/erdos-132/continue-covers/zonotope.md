# The second-largest distance in a sum of collinear sets

Let $A\subset\mathbb R^2$ be the Minkowski sum of finitely many nonempty finite collinear sets. Combine factors on parallel lines and absorb singleton factors in a translation. Let $d$ be the number of remaining directions, and $n=|A|$. Different tuples of summands may represent the same site.

**Theorem.** For every $n\ge5$, the second-largest distinct distance in $A$ occurs on at most $n$ unordered pairs. Its multiplicity is also at most $4d$. For each $d\ge2$ an example attains $4d$.

This proves the finite assertion of Erdős #132 throughout this class. For these sets the diameter itself occurs at most $d$ times. For general planar point sets, the second-largest distance can exceed $n$ in multiplicity, and the original question allows any rare distance besides the diameter. [Erdős #132](https://www.erdosproblems.com/132) · [Clemen, Dumitrescu and Liu](https://arxiv.org/abs/2505.04283)

## Extremal coordinate gaps

Write $A=\{\sum_i x_i v_i : x_i\in X_i\}$, up to translation, with pairwise nonparallel unit vectors $v_i$ and finite scalar sets $X_i$ of size at least two. Set $D_i=\max X_i-\min X_i>0$. The signed gaps form the symmetric set $G_i=X_i-X_i$. Its two extremes are $\pm D_i$. The next value below $D_i$ is $e_i\ge0$, and $\varepsilon_i=D_i-e_i>0$. Each extreme gap has a unique ordered endpoint representation. Each of the gaps $\pm e_i$ has at most two ordered endpoint representations. Indeed, for three or more ordered coordinates the second-largest gap is attained only by omitting the first point or the last point from the full span, giving $(x_2,x_{\max})$ or $(x_{\min},x_{\max-1})$ for the positive gap. With two coordinates $e_i=0$ has two representations.

Let $D$ and $r$ be the largest and second-largest distinct lengths. The case $d=1$ is collinear and each positive gap occurs at most $n-1$ times, with the second-largest occurring at most twice. Assume $d\ge2$. The hull of $A-A$ is the centrally symmetric polygon
$$
 Z=\sum_{i=1}^{d}[-D_i v_i,D_i v_i].
$$
It has $2d$ vertices. A generic supporting functional chooses one extreme on each segment according to sign. As its direction rotates, the $2d$ perpendicular directions give the only changes, each switching exactly one sign and producing an edge of length $2D_i$ parallel to $v_i$. This also gives uniqueness of each vertex's gap tuple. The entire polygon lies in the closed disk of radius $D$ about zero by convexity. Any displacement of length $D$ is a vertex since the Euclidean disk is strictly convex. Let $h$ be the number of antipodal pairs of such vertices, so $1\le h\le d$. Every such vertex uniquely specifies an ordered pair of sites. Thus the diameter multiplicity is $h$.

Consider a representation $z=\sum_i g_i v_i$, $g_i\in G_i$, of a displacement with $|z|=r$. The squared norm is strictly convex as a function of any one gap, holding the others fixed. If two gaps are interior, maximize the first over its endpoints, increasing the norm strictly; then maximize the other, increasing it strictly again. This would give two distinct lengths above $r$. Consequently at most one gap is interior.

If all gaps are extreme, then $z\cdot(g_i v_i)>0$ for each $i$. Otherwise changing $g_i$ first to zero and then to $-g_i$ gives two strict norm increases, by expanding $|z-t g_i v_i|^2$ at $t=0,1,2$. Hence $z$ uniquely maximizes projection in its own direction on $Z$. These pairs account for at most $d-h$ unordered pairs, since every non-diametral antipodal vertex pair has a unique endpoint representation.

If $g_i$ is interior, move it toward an endpoint in the direction in which the squared norm strictly increases from its present value (either direction when its derivative is zero). That endpoint must be the adjacent gap value, as two successive steps in the same direction would strictly increase the norm twice. The resulting vector $w$ has length $D$. Conversely, the only such candidate from a given $i,w$ is
$$
 z=w-\operatorname{sign}(w\cdot v_i)\varepsilon_i v_i,\qquad
 |z|^2=D^2+\varepsilon_i^2-2\varepsilon_i|w\cdot v_i|. \tag{1}
$$
The sign follows from the supporting functional at $w$. In particular $w\cdot v_i\ne0$, since a nontrivial support edge in that direction is impossible at a point of the radius-$D$ circle. Every candidate (1) is realizable and has norm strictly below $D$ because it has an interior gap.

For (1) to attain the runner-up $r$, the diametral axis $\{\pm w\}$ must minimize $|w\cdot v_i|$ over all $h$ axes. All have the same length $D$. On the circle of unoriented directions (angles modulo $\pi$), this makes the axis a nearest neighbor of $v_i^\perp$. If $h=1$ there is one choice. If $h\ge2$, there is one choice except at the midpoints of the $h$ open gaps between consecutive axes, where exactly two choices tie. The $d$ perpendicular directions are distinct, so there are at most $d+h$ admissible choices of $(i,\{\pm w\})$. Each such choice supplies at most two unordered pairs, by the gap-representation bound and reversal of both endpoints. Adding the all-extreme pairs gives
$$
 \mu_A(r)\le 2(d+h)+(d-h)=3d+h\le4d. \tag{2}
$$
Counting representations in this argument gives an upper bound even when a site has several representations.

## Sharpness

For $d\ge2$, take $v_j=(\cos(j\pi/d),\sin(j\pi/d))$ for $0\le j<d$, and $X_j=\{0,1/2,1\}$. The polygon $Z$ is invariant under rotation by $\pi/d$ and has $2d$ vertices, making it a regular $2d$-gon of side length two. All vertices are diametral, so (1) exhausts runner-up candidates. Here $\varepsilon_i=1/2$, and every diametral $w$ has $|w\cdot v_i|\ge1$: flipping the extreme coordinate by two cannot increase its norm. Equality holds at both endpoints of either edge parallel to $v_i$, since those endpoints have equal norm.

Therefore the quarter points on all polygon edges attain the largest candidate norm, $\sqrt{D^2-3/4}$, and this is the runner-up. The $4d$ oriented quarter points are distinct. Each gives two distinct ordered endpoint pairs, since the exceptional signed gap of magnitude $1/2$ has two realizations differing by a simultaneous translation of both endpoints by $v_i/2$. Different displacement vectors cannot duplicate an ordered pair. Division by two for the reversal yields $4d$ unordered pairs, as claimed.

## Binary factors and the number of sites

We give the finite-order argument for $\mu_A(r)\le n$, including the cases $n<4d$. Say a factor is binary if it has exactly two coordinates, and let $q$ be the number of other factors. For a binary factor $i$ with two nearest diametral axes, lift the two axes to radius-$D$ vectors $w_1,w_2$ lying on either side of the normal $v_i^\perp$, with equal positive projection onto it. If they are adjacent polygon vertices, their edge is parallel to $v_i$ and their gap tuples differ only in coordinate $i$. Stepping both to zero in this coordinate gives the identical gap tuple, including its two endpoint representations. Hence the tie adds no new unordered pairs.

If $w_1,w_2$ are nonadjacent, the support edge in direction $v_i^\perp$ must lie strictly beyond their common projection. At equal projection it would contain both vertices and they would be adjacent. Both endpoints of the support edge project strictly farther than $w_1,w_2$. Since they lie in the radius-$D$ disk, their directions lie strictly inside the same open angular gap between those diametral directions. They supply two distinct non-diametral antipodal vertex classes in that gap. Distinct tied factor directions occupy distinct gaps, as each tie is at its gap's unique midpoint. Consequently the number of ties capable of adding a second contribution is at most
$$
 T=\min\{h,\ q+\lfloor(d-h)/2\rfloor\}\quad(h\ge2).
$$
Put $T=0$ when $h=1$. This gives
$$
 \mu_A(r)\le 3d-h+2T. \tag{3}
$$

Put $a_i=|X_i|-1$. The size of $A$ satisfies
$$
 n\ge 1+\sum_i a_i+\sum_{j<i}a_i a_j. \tag{4}
$$
Indeed, when adding factor $i$, the existing points occupy at least $1+\sum_{j<i}a_j$ lines parallel to $v_i$. Project onto a perpendicular direction and use the elementary real sumset bound $|U+V|\ge |U|+|V|-1$ on the nonconstant projected factors. On each occupied line, adding $X_i$ increases its size by at least $a_i$, by the same bound. Summing the increments proves (4).

With four binary factors (4) improves from 11 to at least 12. Write $s_i$ for each full segment vector. The six $|\det(s_i,s_j)|$, $i<j$, cannot all be equal and nonzero: in the basis $s_1,s_2$ the last two vectors would then have both coordinates in $\{-1,1\}$, making their mutual determinant either zero or twice the prescribed magnitude. Consequently there is a choice of last vector whose three determinant magnitudes with the others differ. The projected three binary factors have at least five distinct sums, as two unequal positive magnitudes already have four subset sums and adding the third increases that number. Thus the final factor adds at least five points instead of four.

Here are the remaining cases. For $d\ge7$, (4) gives $n\ge 1+d(d+1)/2\ge4d$. For $2\le d\le6$, (2) handles $n\ge4d$. In the table, a nonlisted case either has $n\ge4d$ by (4), or is the binary $2\times2$ set of size four. The multiplicity bounds are the maxima in (3) over integer $1\le h\le d$.

| $d$ | $q$ | Lower bound for $n$ | Upper bound for $\mu_A(r)$ |
|---|---|---:|---:|
| 2 | 1 | 6 | 6 |
| 3 | 0 | 7 | 8 if $h=1$, 7 otherwise |
| 3 | 1 | 10 | 9 |
| 4 | 0 | 12 | 12 |
| 4 | 1 | 15 | 14 |
| 5 | 0 | 16 | 15 |
| 6 | 0 | 22 | 20 |

It remains to consider the seven-point sum of three binary factors with a unique diametral axis. Two of the eight tuples coincide. Their difference must involve all three nonparallel segment vectors, so after reversing and permuting some of them one vector is the sum of the others. Upon recentering at the symmetry center the seven points take the form $0,\pm a,\pm b,\pm c$ with $c=a+b$. Reversing and renaming vectors in this relation lets us arrange $|c|=R>\max(|a|,|b|)$, $|a|\ge |b|$. The diameter is $2R$. Both $|c+a|$ and $|c+b|$ exceed $R$, since $2c\cdot a=R^2+|a|^2-|b|^2>0$ and $2c\cdot b=R^2+|b|^2-|a|^2>0$. Both are strictly below $2R$.

The other possible subdiametral lengths are $|a|,|b|,R,2|a|,2|b|,|a-b|$, as is seen by taking all pairs of the seven displayed sites. The value $|a-b|<2|a|<2R$ cannot be the runner-up. Therefore all runner-up pairs belong to the four types $2|a|,2|b|,|c+a|,|c+b|$. These types contribute at most $1+1+2+2=6$ unordered pairs, including possible ties. This completes the proof at every order $n\ge5$.
