# Four-cycle versus star Ramsey numbers for graphs represented over fields

Let a simple graph have a **point-line representation over a field** when its vertices have distinct point labels $P_v$ and distinct line labels $\ell_v$ in the projective plane over that field, and every edge $uv$ gives both incidences $P_u\in\ell_v,\ P_v\in\ell_u$. Further incidences are allowed. Such graphs are four-cycle-free, since two distinct points cannot lie on two distinct common lines. The field may vary with the graph and may be infinite.

Write $F(n)-1$ for the largest order of such a graph whose blue complement has no star with $n$ leaves. Equivalently, on $N$ vertices its minimum graph degree must be at least $N-n$. The restriction is hereditary. This is the geometric subclass of Erdős's $100 problem #552(ii). Its full statement allows every four-cycle-free graph. [Original problem and prize](https://www.erdosproblems.com/552)

**Theorem.** For a positive integer $x$ tending to infinity, let $q$ be the smallest prime power at least $x$, and set $g=q-x$. Then

$$
 F(x^2)=x^2+\frac{x^2}{q}+O\!\left(1+\frac{g}{\sqrt{x}}\right).
$$

In particular, along every sequence with $g\to\infty$, the difference $x^2+x-F(x^2)$ is asymptotic to $g$. Infinitely often, writing $n=x^2$, this geometric difference is at least a constant times

$$
 \log n\,\frac{\log_2 n\,\log_4 n}{\log_3 n},
$$

where $\log_j$ is the $j$-fold iterated natural logarithm. A corresponding upper bound on the ordinary Ramsey number would have to cover graphs that admit no such representation.

The stability argument below extends the earlier fixed-excess proof of mkieffer1107, who had already excluded all finite Desarguesian hosts for an unbounded sequence of fixed-deficit tests on this problem. The grid, affine group, orbit and subfield arguments are theirs. We give the estimates as the relative excess tends to zero, including infinite ambient fields, and use the resulting subplane order to obtain the displayed two-sided estimate. The arithmetic input for the superlogarithmic consequence is the covering theorem of Ford, Green, Konyagin, Maynard and Tao. Publication priority for the quantitative estimate has not been established. [Prior geometric proof](https://github.com/mkieffer1107/open-math-agents/blob/c4b0ff671a6626c3ca508e3feb4dfbeef9e31281/certificates/Erdos552/PolarityHostOrders.md) · [Large-gap theorem, display (1.2)](https://arxiv.org/abs/1412.5029)

## Stability of a nearly full finite incidence configuration

Consider a sequence of field planes with nonempty finite sets of points and lines, each having size at most $(1+o(1))k^2$, where $k\to\infty$. Suppose every selected point and line has at least $k$ selected incidences. We prove that the sets lie in a finite subplane of order $(1+o(1))k$. The host fields and chosen incidences can vary along the sequence. Every little-oh estimate below is along that same sequence.

1. **Grid.** From a vertex of degree $s$ in the bipartite incidence graph, the $s(k-1)$ other endpoints of length-two walks are all distinct. Thus each side has size $(1+o(1))k^2$; the maximum degree is $(1+o(1))k$, for the selected or the full geometric incidences. For each point, only $o(k^2)$ other selected points lack a common selected line. Make a selected line the line at infinity, with two selected neighbors giving the vertical and horizontal directions. The selected lines through each of these two points, omitting the infinity line, specify coordinate sets $A,B$ of size $(1+o(1))k$. All but $o(k^2)$ selected points lie in $A\times B$. Indeed, apart from the $O(k)$ points at infinity, each exception lacks a common selected line with one of the two direction points.

2. **Rich affine maps.** At most $o(k^3)$ selected incidences have a point outside the grid. Consequently all but $o(k^2)$ selected lines have $k-o(k)$ selected incidences within it. For a common threshold, if the exceptional incidence count is $\epsilon k^3$, discard lines with more than $(\sqrt\epsilon+1/k)k$ such incidences. Also omit the infinity line and the $O(k)$ horizontal and vertical selected lines. The remaining $(1+o(1))k^2$ lines are invertible affine maps $h$ with $|h(A)\mathbin\triangle B|=o(k)$ uniformly. Normalize by one map $h_0$ on the left. The resulting finite set $R$ contains the identity, has size $(1+o(1))k^2$, and all maps in $R$, $RR^{-1}$, or $R^{-1}R$ carry $A$ to within $o(k)$ of itself.

3. **Finite group.** Put $m=|A|$. A map taking at least $m-o(k)$ points into $A$ accounts for $(1+o(1))k^2$ ordered pairs of distinct inputs and their prescribed images in $A$. An affine map is determined by two such images. The total number of quadruples is $m^2(m-1)^2$. Hence $|RR^{-1}|\le(1+o(1))k^2<3|R|/2$ eventually. The set $H=R^{-1}R$ is a group. Indeed, for $h=b^{-1}a$ with $a,b\in R$, the translates $aR^{-1}$ and $bR^{-1}$ overlap in more than $|R|/2$ elements, so $|R\cap Rh|>|R|/2$. For $h_1,h_2\in H$, intersect $R\cap Rh_1$ and $R\cap Rh_2^{-1}$. This yields $r_1h_1=r_2h_2^{-1}$, proving $h_1h_2\in H$. Inverses are automatic. In particular $|H|\ge|R|=(1+o(1))k^2$.

4. **Orbit and subfield.** All $h\in H$ take $A$ to within $o(k)$ of itself. On the finitely many orbits meeting $A$, let $r_i$ be the orbit sizes and $n_i$ their occupancies. Averaging over $H$ gives $\sum_i n_i(1-n_i/r_i)=o(k)$. There is at most one fixed point, since a nonidentity affine map has at most one. Every nontrivial orbit has $r_i(r_i-1)\ge|H|$, by the free action on ordered pairs of distinct points. Some nontrivial occupied orbit $O$ therefore has density $1-o(1)$, size $(1+o(1))k$, and contains all but $o(k)$ of $A$.

   Let $U$ be the finite additive group of translations in $H$. If it were trivial, the multiplier map would embed $H$ in the abelian multiplicative group of the field. A nonidentity element would have a unique fixed point, common to all of $H$; every other point would have trivial stabilizer. This contradicts the size of $O$. The stabilizer of a point in $O$ has at least $(1-o(1))k$ distinct multipliers, each preserving $U$. The subring $K$ they generate with the identity acts faithfully by multiplication on the finite nonzero $U$. It is therefore a finite integral domain, hence a field. In particular the ambient field cannot have characteristic zero. The group $U$ is a $K$-vector space and its translates act freely on $O$. Thus $(1-o(1))k\le |K|\le |U|\le |O|=(1+o(1))k$. Eventually $U$ is one-dimensional over $K$, and $O$ is one of its cosets.

5. **Entire configuration.** The product $O\times h_0(O)$ is an affine grid over $K$ in suitable affine coordinates. Its projective completion is a subplane of order $|K|=(1+o(1))k$. All but $o(k^2)$ selected points lie in it by steps 1 and 4 and $|h_0(A)\triangle B|=o(k)$. Each line outside it meets it in at most one point. Counting the remaining incidences at the outside points, using the maximum degree $O(k)$, shows there are only $o(k^2)$ outside lines. Each outside point also belongs to at most one subplane line. If any outside vertices remained, their selected incidence graph on the two outside sets would have minimum degree at least $k-1$. Its two-edge walks would force each side to have at least $1+(k-1)(k-2)$ vertices. This is impossible.

## Matching the order to the nearest prime power

For the lower bound write $x^2=kq+s$, $0\le s<q$. In the affine plane over $\mathbb F_q$, use $k$ whole vertical columns of points $(a,b)$, their $k$ direction points $w_a$ at infinity of slopes $a$, and $s$ ordinary points in one additional column if $s>0$. There is room for that column since $k=q$ implies $s=0$. Label $(a,b)$ by the line with equation $v=au-b$, and label $w_a$ by the vertical line $u=a$. These point labels and line labels are respectively injective. Between distinct columns retain the edges $b+v=au$. Join $w_a$ to its column. Every edge gives both required incidences. Every whole-column point has at least $k-1$ ordinary neighbors and its added neighbor; every partial-column point has $k$ ordinary neighbors and each added point has $q$ ordinary neighbors. This gives minimum degree at least $k$ on $x^2+k$ vertices. [Earlier affine construction, Section 6](https://arxiv.org/abs/1710.06383)

Let $D=F(x^2)-1-x^2$ and choose a maximizing graph on $N=x^2+D$ vertices. Counting distinct endpoints of two-edge walks in this graph gives $1+D(D-1)\le N$, hence $D\le x+1$. The construction gives $D\ge\lfloor x^2/q\rfloor$. The prime number theorem implies $g=o(x)$, so $D\sim x$ and $N=(1+o(1))D^2$. The two copies of its vertex set, as labeled points and lines, have minimum incidence degree at least $D$, by the two orientations of each edge. Stability puts them in a finite subplane of prime-power order $r\sim x$. Capacity implies $r\ge x$, since a plane of order $x-1$ has $x^2-x+1<N$. Thus $r\ge q$.

Write $V=r^2+r+1$. The incidence matrix of the subplane has row and column sums $r+1$ and its nonprincipal singular values are $\sqrt r$, because $BB^\top=rI+J$. Projecting the two set indicators onto the constants and their orthogonal complements bounds their incidences, giving

$$
 D \le (r+1)\frac{N}{V}+\sqrt r(1-N/V).
$$

Using $N=x^2+D$ and $V=(r+1-\sqrt r)(r+1+\sqrt r)$, this becomes

$$
 D\le \frac{x^2}{r}+1+
 \frac{(\sqrt r+1/\sqrt r-1)(r^2-x^2)}{r^2+\sqrt r}
 \le \frac{x^2}{r}+1+\frac{2(r-x)}{\sqrt r}.
$$

The second inequality uses $r\ge x\ge1$. As $r\sim x$, this gives $D\le x+1-(r-x)(x/r-2/\sqrt r)$, with the coefficient tending to 1. The lower bound gives $D\ge x-g-1$, so $r-x=O(g+1)$. Substituting this into the preceding bound and using $r\ge q$ proves the theorem, including the additive error. Finally $x-x^2/q=xg/(x+g)\sim g$ when $g\to\infty$.

## Transferring a sieved interval to a prime-power gap

For large $z$, Ford, Green, Konyagin, Maynard and Tao give residue classes $a_p\bmod p$ for primes $p\le z$ covering $[1,Y]$, where one may take $Y$ of order $z\log z\,\log_3 z/\log_2 z$. In particular $Y\le z^2$ for sufficiently large $z$. Let $P=\prod_{p\le z}p$; choose $0\le b<P$ with $b\equiv-a_p\bmod p$. Each integer in each of the disjoint intervals $b+tP+[1,Y]$, $1\le t\le\lfloor z^2\rfloor$, has a prime divisor at most $z$. A prime power in one of these intervals must therefore have base $p\le z$. For each such base, the entire range from $P$ through $(z^2+2)P$ contains at most $1+\log(z^2+2)/\log 2$ of its powers. Thus $O(z\log z)$ intervals can contain a prime power, fewer than the number of intervals. Choose one of the others and let $x$ be its first integer. Then $g\ge Y$, and $\log x\sim z$ since $\log P\sim z$. The theorem gives the claimed geometric difference. [Covering result](https://doi.org/10.1090/jams/876)

This leaves a precise obstacle for the prize. Any avoiding colorings on these orders with a deficit smaller than the geometric bound would have to come from four-cycle-free graphs whose incidences cannot be represented over any field in the sense defined above. We have no argument excluding those graphs.
