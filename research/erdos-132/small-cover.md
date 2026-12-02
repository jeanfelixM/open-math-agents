# Two frequent planar distances require a large vertex cover

Let $A$ be a set of $n$ distinct points in the Euclidean plane. Write $m_A(r)$ for the number of unordered pairs at distance $r>0$. An occurring distance is rare if $m_A(r)\le n$. Erdős #132 asks for at least two rare distances for every $n\ge5$, and for uniform growth of the number of rare distances. The bounds here concern the effect of deleting a small set of points. [Problem statement](https://www.erdosproblems.com/132)

**Theorem.** If distinct radii $r,s$ occur more than $n$ times each, every vertex cover $C$ of the union of their distance graphs has size

$$
 b=|C|\ \ge\ \frac{11+\sqrt{72n+265}}{18}.
$$

A sharper bound below gives $b\ge(1/2-o(1))\sqrt n$. Consequently, if $C$ has size $b$ with $9\binom b2<n+b+2$, all but at most one occurring radius greater than $\operatorname{diam}(A\setminus C)$ are rare. For $b=2$, **every** such radius is rare, with no restriction on $n$. Three deleted points can already allow an exception at arbitrarily large orders.

For every sufficiently large $n$, there are two frequent radii with a common vertex cover of size $(1/2+o(1))\sqrt n$. Thus $1/2$ is the sharp leading constant. Under the additional condition that both radii exceed the diameter after deletion, there are examples with cover size $(1/\sqrt3+o(1))\sqrt n$.

## Counting two radius graphs at once

Put $B=A\setminus C$ and let $e_C=m_C(r)+m_C(s)$. Center circles of both radii at each of the $b$ points in $C$. If an outside point $z\in B$ belongs to $h_z$ circles, then $h_z\le 1+\binom{h_z}{2}$. Circles centered at the same point with different radii are disjoint. For each unordered pair of distinct centers there are four choices of their two radii, and the corresponding circles meet in at most two points. Hence

$$
 m_A(r)+m_A(s)\le m_B(r)+m_B(s)+n-b+8\binom b2+e_C.\tag{1}
$$

Here $e_C\le\binom b2$ since an internal edge has a unique length. If $C$ covers both distance graphs, then $m_B(r)=m_B(s)=0$. The inequality $2(n+1)\le n-b+9\binom b2$ proves the displayed lower bound on $b$.

For the sharper estimate consider the graph of the two radii on $C$. Each pair of vertices has at most eight common neighbors, by the same four circle intersections. Double counting pairs of neighbors gives $\sum_{v\in C}\binom{d(v)}2\le8\binom b2$. Applying convexity to its average degree yields

$$
 e_C\le \frac b4(1+\sqrt{32b-31})\qquad(b\ge1).
$$

In particular (1) requires $n+b+2\le4b(b-1)+O(b^{3/2})$ for a common cover of two frequent distances, giving the improved asymptotic constant. Inequality (1) also applies without the covering assumption. For example, among radii having at most $T$ pairs on $B$, at most one can be frequent on $A$ if $2T+9\binom b2<n+b+2$.

## Sharp leading constant for a common cover

Fix $k$ distinct centers on the horizontal segment $[-1/100,1/100]\times\{0\}$. The two intersections of each pair of unit circles lie in the open disks of radius $1/20$ about $(0,1)$ and $(0,-1)$, one in each disk. Indeed the horizontal coordinate is the midpoint of the two center coordinates, and the vertical coordinates are $\pm\sqrt{1-d^2/4}$ for center separation $d$. Across different pairs the intersections are distinct, since a unit circle centered at an intersection meets the horizontal axis in at most two points.

Set $r=1$ and $s=1+\varepsilon$. For each pair of centers retain both intersections for all four ordered radius assignments $(r,r),(r,s),(s,r),(s,s)$. For every fixed finite set of centers, sufficiently small $0<\varepsilon<1/10$ preserves transversality, the two open-disk conditions and the separation between intersection points belonging to different center pairs. For a fixed center pair, points with different assignments differ because at least one of their distances to its two centers differs. This gives
$$
 K(k)=8\binom k2
$$
distinct candidate sites. Any two sites in the same disk are less than $r$ apart. Two sites in opposite disks are more than $s$ apart. Consequently neither radius occurs between sites.

Here is a second choice of centers for which the whole set of retained sites has diameter below $r$. Choose $\lfloor k/2\rfloor$ centers on the unit circle within $1/100$ of $(1,0)$ and the rest within $1/100$ of $(-1,0)$. Choose them all distinct with no antipodal pair. For any two center vectors $u,v$, the transverse unit-circle intersections are $0$ and $u+v$. For a pair of centers from opposite clusters retain both branches, each in the open disk of radius $1/20$ about the origin. For a pair in the same cluster retain only the branch through $0$.

First perturb all centers slightly so these conditions persist and no three centers belong to a unit circle. Such choices are dense. One can choose the centers successively in their prescribed open neighborhoods, avoiding the finitely many unit circles through pairs of earlier centers. After this perturbation all retained intersections from different center pairs are distinct. Now perturb the second radius to $s=1+\varepsilon$ as above. The four assignments on each retained branch stay inside the disk of radius $1/20$, and yield distinct sites as in the first construction. This gives
$$
 K(k)=4\binom k2+4\lfloor k^2/4\rfloor
$$
sites of diameter less than $r$, all disjoint from the centers.

To get every sufficiently large order $n$ in either construction, take the least $k$ for which its $K(k)\ge n$. In the first construction $k=(1/2+o(1))\sqrt n$, and in the second $k=(1/\sqrt3+o(1))\sqrt n$. Two additional sets of points supply frequent distances. Take the least $d$ such that $d2^{d-1}\ge3k+16$. For each target radius $R\in\{r,s\}$ choose $d$ vectors of length $R$ whose $2^d$ subset sums are distinct. They can be chosen inductively by avoiding the finitely many differences of earlier subset sums. Toggling each vector gives $2^{d-1}$ disjoint pairs, and pairs for two different toggles are distinct. Thus the subset sums have at least $d2^{d-1}$ unordered pairs of length $R$. Translate the two sets far from each other and the construction. Include these sets and the $k$ centers in $C$. Its size is $b=k+2^{d+1}=k+O(k/\log k)$, since minimality gives $2^d<4(3k+16)/(d-1)$ and $d\sim\log_2 k$.

For all sufficiently large $n$, one has $0\le n-b\le K(k)$. Order the sites in blocks of four, one block for each retained branch of a center pair. The assignments $(r,s),(s,r),(r,r),(s,s)$ in that order supply one edge of each length per site on average. For any prefix of a four-site block, the count for each radius is at least the number of selected sites minus one. Retain the first $n-b$ sites and call them $B$. Each radius now has at least $n-b-1$ pairs between $C$ and $B$, plus at least $3k+16>b+1$ pairs inside its translated subset-sum set. Hence both radii occur more than $n$ times. The condition $m_B(r)=m_B(s)=0$ holds in both constructions, and the second also satisfies $\operatorname{diam}(B)<r<s$.

## Two deletions and a sharp example

Take $C=\{a,b\}$, let $D=\operatorname{diam}(B)$ and suppose $r>D$. Then $B$ has no internal $r$-edge. The two circles about $a,b$ of radius $r$ meet in at most two points, so the number of cross pairs is at most $(n-2)+2=n$. To obtain $m_A(r)>n$ also requires $|a-b|=r$, and both circle intersections must belong to $B$. In that case the two intersections are separated by $\sqrt3\,r>D$, a contradiction.

The exception for three deleted points is genuine. Take three centers $(-1/2,0),(0,0),(1/2,0)$. Take $B$ to consist of the three upper intersections of the three pairs of unit circles. These are $(-1/4,\sqrt{15}/4),(0,\sqrt3/2),(1/4,\sqrt{15}/4)$. Their diameter is $1/2$. The unit distance has seven occurrences on six points, six between centers and intersections plus one between centers. Extra distinct points on a sufficiently short arc of the middle center's unit circle near $(0,1)$ keep $\operatorname{diam}(B)<1$, and add one unit distance each.

**Two distant observing points.** If a $b$-point deletion leaves a nonempty core of diameter $D$, and two distinct deleted points both see $M$ of the same core points at distances strictly greater than $D$, then those observations give at least $\lceil\sqrt{M/2}\rceil$ different radii. Indeed each ordered pair of observed distances determines at most two intersections of circles about the two points. When $9\binom b2<n+b+2$, at least $\lceil\sqrt{M/2}\rceil-1$ of the radii are rare. For $b=2$ the subtraction disappears. For example, two observing points outside a disk containing $n-2$ sites give at least $\lceil\sqrt{(n-2)/2}\rceil$ rare distances if all their distances to those sites exceed the diameter of the sites.

## Projection widths and earlier results

For a unit direction $u$, order the projections as $p_1(u)\le\cdots\le p_n(u)$. For $2\le t\le n/2$, put

$$
 W_t=\max_u\bigl(p_{n-t+1}(u)-p_t(u)\bigr).
$$

In a maximizing direction take the bottom and top $t$ points, resolving ties to obtain disjoint sets. Each cross pair has distance at least $W_t$. Equality forces the directed difference to equal $W_tu$, so at most $t$ cross pairs give equality. Thus $t^2-t$ pairs have distance strictly greater than $W_t$. On the union of the $2t$ selected points, the sum of squared distance multiplicities is $O(t^3\log(2t))$ by Guth and Katz's Proposition 2.2. Cauchy–Schwarz gives $\Omega(t/\log(2t))$ distinct radii exceeding $W_t$. If there exists any $b$-point deletion leaving diameter at most $W_t$ with $9\binom b2<n+b+2$, all but at most one of those radii are rare in the full set. [Guth and Katz, Proposition 2.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p02-p.pdf)

The outermost $t-1$ convex layers give one permissible deletion, whenever their total size satisfies the inequality. In each direction each removed layer contains a projection no greater and one no less than any surviving projection. The residual directional width is therefore at most $p_{n-t+1}(u)-p_t(u)$ for every $u$, and its diameter is at most $W_t$. An earlier layer-rank theorem already gives $\Omega(\sqrt{n/H})$ rare distances when every layer has at most $H$ points. That is stronger than the layer-size consequence of the present argument. The common-cover and two-observer estimates apply to other choices of deleted points. [Earlier layer-rank argument](https://erdosproblems.ai/wiki/research/erdos_132/independent/large_distance_graph_and_convex_extension) · [Clemen, Dumitrescu and Liu](https://doi.org/10.1007/s10474-025-01562-y)

The publicly returned 30 desk notes include @BAIPIAOKER's note 905830, which uses a one-radius form of the circle-intersection count for cores on lines, and @a1002103157-pixel's note 919791, which relates covers of two distance classes to a special 17-point classification. Note 901057 records independent replays of other contributors' proofs of the qualitative growth conjunct. The general two-radius inequality, exact two-deletion statement and three-deletion example above are partial finite statements. No publication priority or prize resolution is claimed. [Erdős #132 public desk](https://lefttosolve.com/api/desk/board?problem=erdos-132)

As a finite check on the counts, exact squared distances verified (1) on 84,568 choices of full set, deleted set and pair of distinct radii from subsets of a $3\times3$ integer grid containing at least five sites. All 3,564 two-point-deletion cases satisfied the sharper theorem. For a finite check on the two constructions, take $k=18$, $r=1$ and $s=1+10^{-20}$. For collinear centers $((2i-17)/2000,0)$, $0\le i<18$, rational interval arithmetic certified 1,224 distinct candidate sites, 306 for each ordered assignment, in boxes of sup-norm radius $1/20$ about $(0,\pm1)$. For the two-cluster test, start with the rational circle parametrization $u(t)=((1-t^2)/(1+t^2),2t/(1+t^2))$ at $t=(i+1)/1000$. Use $u(t)$ for $i<9$ and $-u(t)$ otherwise. Add a perturbation to each coordinate given in center order, horizontal then vertical, by consecutive draws from Python's `random.Random(437).randrange(1,100000)` times $10^{-18}$. Rational enclosures for circle intersection coordinates certified 936 distinct retained sites, 234 for each ordered assignment, in the square $(-1/12,1/12)^2$. In each test the enclosures followed from integer square roots at denominator $10^{62}$. These finite tests complement the arguments for all sufficiently large $n$.
