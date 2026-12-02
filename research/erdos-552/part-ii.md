# A logarithmic Ramsey deficit for graphs represented by points and lines over prime fields

Research note, 2 December 2026. All logarithms are natural. Write $f(n)=R(C_4,K_{1,n})$. Erdős's $100 question asks whether $f(n)\le n+\sqrt n-c$ infinitely often for every fixed $c>0$. An avoiding coloring on $N=n+d$ vertices is equivalent to a simple $C_4$-free graph of minimum degree at least $d$ on those vertices. Its red edges are the graph edges, and each blue degree is at most $n-1$. [Burr, Erdős, Faudree, Rousseau and Schelp, Section 4](https://www.renyi.hu/~p_erdos/1989-32.pdf)

Say a graph has a **point-line representation** in a projective plane if its vertices $v$ can be assigned distinct points $P_v$ and distinct lines $\ell_v$ such that $P_u\in\ell_v$ for every ordered pair of neighbors $u,v$. Additional incidences are allowed. Every subgraph of a polarity graph has such a representation by taking polar lines. More generally, the definition permits any injection into lines and requires no ambient polarity.

**Restricted theorem.** There is an explicit sequence of squares $n=x^2$ and integers $c=(1/4+o(1))\log n$ with the following property. Put $N=n+x-c$. Every $N$-vertex graph having a point-line representation in one of the following planes has minimum degree less than $x-c$.

* Any finite projective plane of prime-power order $q\le n/4$.
* A projective plane over any field of characteristic zero or of characteristic $p\ge N^{11/15}$.

These alternatives include **every prime field**, of any size. Every such blue complement contains the required star. For any unrestricted $C_4$-free graph, take the vertices as abstract points and their neighborhoods as abstract lines. Two points lie together in at most one abstract line, and distinct vertices of degree at least two yield distinct neighborhoods. This incidence system can be defined without coordinates. The prize question for arbitrary graphs remains open.

**Earlier work and the quantitative statement.** On 28 November 2026, @sanchan used projective-plane mixing to obstruct induced polarity constructions across prime-power gaps. On 30 November, @mkieffer1107 proved a broader fixed-defect result. For each fixed $a$, a configuration with minimum point and line degrees at least $k$ and at most $k^2+ak$ points and at most $k^2+ak$ lines lies in a subplane of order between $k-1$ and $k+\lfloor a\rfloor$ when $k$ is sufficiently large, in every finite Desarguesian host. The selection can omit incidences and the point and line assignments are independent. In fact the earlier proof's estimates admit a uniform extension to side sizes $(1+o(1))k^2$. The companion note works through this extension, obtains the all-fields estimate in terms of the next prime power, and transfers the Ford–Green–Konyagin–Maynard–Tao covering theorem to a superlogarithmic restricted deficit. The elementary argument below gives a separate logarithmic estimate for the stated host classes. The earlier theorem already gives qualitative unboundedness in every finite Desarguesian host. [Earlier subplane proof](https://github.com/mkieffer1107/open-math-agents/blob/c4b0ff671a6626c3ca508e3feb4dfbeef9e31281/certificates/Erdos552/PolarityHostOrders.md) · [Board notes 91379 and 763371](https://lefttosolve.com/api/desk/board?problem=Erdos552.erdos_552.parts.ii) · [Uniform field result](field-ramsey.md)

The same board's note 907357 by @BAIPIAOKER gives a different obstruction for abelian Sidon sum graphs. It relates the number of loops removed to the index and two-torsion of the doubling subgroup. This concerns that algebraic construction. Neither that argument nor the point-line obstruction classifies unrestricted $C_4$-free graphs. [Board note 907357](https://lefttosolve.com/api/desk/board?problem=Erdos552.erdos_552.parts.ii)

## A bound for subgraphs of a projective plane

For a plane of order $q$, let $P=q^2+q+1$ be its number of points and also its number of lines. Write $B$ for the point-line incidence matrix. Every row and column sums to $q+1$, and the scalar product of two distinct rows equals one because two points determine a unique line. Hence $BB^T=qI+J$. The same identity holds for $B^TB$ because two lines meet at a unique point. On the orthogonal complements of the two all-ones vectors, the singular values of $B$ are all $\sqrt q$. This is the usual projective-plane mixing estimate; the polarity formulation is also in Tait and Timmons. [Tait and Timmons, Lemma 2.1](https://arxiv.org/abs/1502.02722)

Let $S$ and $U$ be the $N$ points and the $N$ lines in a representation of a graph of minimum degree at least $d$. Every ordered pair of neighbors contributes a distinct incidence, so $dN\le\mathbf 1_S^TB\mathbf 1_U$. Project each indicator onto the constants and their orthogonal complement. Both residual vectors have squared length $N-N^2/P$. Cauchy–Schwarz and the singular values give

$$
d\le (q+1)\frac{N}{P}+\sqrt q\left(1-\frac NP\right).
\tag{1}
$$

With $N=n+d$ this rearranges exactly to

$$
d\le \frac nq+1+
\frac{(\sqrt q+1/\sqrt q-1)(q^2-n)}{q^2+\sqrt q}.
\tag{2}
$$

Here and below it suffices that the minimum degree be *at least* the target $d=N-n$. For $n=x^2$ and $x\le q\le 2x$, the last summand in (2) is at most $2(q-x)/\sqrt q$. Consequently

$$
d\le x+1-(q-x)\left(\frac{x}{q}-\frac{2}{\sqrt q}\right).
\tag{3}
$$

## Explicit choices of the order

Take an integer $L$ tending to infinity and set

$$
T=\operatorname{lcm}(1,\ldots,L),\qquad x=T^2+2,\qquad
n=x^2,\qquad c=L-3,\qquad d=x-c .
$$

For each $2\le i\le L$, the two factors $i$ and $T^2/i+1$ of $T^2+i$ are greater than one and coprime, since $i^2\mid T^2$. Thus none of $x,x+1,\ldots,x+L-2$ is a prime power. The standard prime number theorem in the form $\log \operatorname{lcm}(1,\ldots,L)\sim L$ gives $\log n\sim 4L$. Only the growth rate in the headline uses the prime number theorem. The elementary estimate $T\ge L(L-1)$ suffices for the error terms below.

For $q<x$, a projective plane of order $q$ contains at most $(x-1)^2+(x-1)+1<n$ points. For a prime power $x\le q\le x+4L$, the gap implies $q-x\ge L-1$. In this range the coefficient in (3) is at least $1-4L/x-2/\sqrt x$. It follows that

$$
d\le x-L+2+O(L^2/x+L/\sqrt x)<x-L+3
$$

for sufficiently large $L$, a contradiction. For $x+4L<q\le 2x$, the coefficient in (3) is at least $1/4$ once $x\ge64$, giving the same contradiction.

It remains to consider $2x\le q\le x^2/4$. Dropping a nonpositive term from (1) and using $(q+1)/P<1/q$ gives

$$
d\le\frac{x^2}{q-1}+\frac{q\sqrt q}{q-1}.
\tag{4}
$$

For $2x\le q\le4x$, its right side is at most $x/2+O(\sqrt x)$. For $4x\le q\le x^2/4$, it is at most $3x/4+O(1)$. Both are smaller than $x-L+3$ for all sufficiently large $L$. This proves the first alternative.

## Large characteristic

Use the $N$ points and $N$ lines from the representation. A minimum degree of $d$ requires at least $Nd$ point-line incidences between them. Choose an affine chart. An individual projective line other than the line at infinity contains exactly one point at infinity. Counting these incidences and those on the line at infinity itself loses at most $2N$ incidences.

Stevens and de Zeeuw's Theorem 3 bounds the incidences between $N$ affine points and $N$ affine lines over any field by $O(N^{22/15})$ in characteristic zero and whenever the positive characteristic satisfies $N^{11}\le p^{15}$. We may enlarge the two surviving sets to size $N$ before applying the bound. An infinite field supplies arbitrarily many points and lines. For a finite field, $q^2\ge p^2\ge N^{22/15}$ suffices. Restoring the lost incidences gives $Nd=O(N^{22/15}+N)$. This contradicts $d\sim\sqrt N$, since $22/15<3/2$. For a prime order $q>n/4$, its characteristic $p=q$ exceeds $N^{11/15}$ for all sufficiently large $n$. This proves the second alternative and completes the theorem. [Stevens and de Zeeuw, Theorem 3](https://doi.org/10.1112/blms.12077)

## A necessary prime-power gap for the unrestricted question

For comparison, for every prime power $q\ge\sqrt n$,

$$
f(n)\ge n+\left\lfloor\frac nq\right\rfloor+1.
\tag{5}
$$

Write $n=kq+r$ with $0\le r<q$. In $\mathbb F_q^2$, put an edge between $(a,b)$ and $(u,v)$ when $a\ne u$ and $b+v=au$. Add a point $w_a$ for each column, connected to all points in column $a$ and to no other vertices. Two finite points in different columns have at most one common finite neighbor by subtraction of their two linear equations, and have no common added neighbor. Points in the same column have no common finite neighbor and one common added neighbor. A finite point and an added point have at most one common neighbor because a finite point has at most one neighbor in any column. Distinct added points have disjoint neighborhoods. Thus the graph is $C_4$-free. This coordinate graph is Construction A of the cited paper. [Projective planes and set multipartite Ramsey numbers, Lemma 6.2](https://arxiv.org/abs/1710.06383)

Take $k$ whole columns, their $k$ added points, and $r$ finite points of one further column when $r>0$. If $k=q$, necessarily $r=0$. Each finite point of a whole column has one neighbor in each of the other $k-1$ whole columns and its own added point. Each partially retained point has $k$ neighbors in the whole columns. Each added point has $q$ neighbors. This graph has $n+k$ vertices, and every degree is at least $k$, proving (5).

Let $x=\sqrt n$ and suppose $f(n)\le n+x-C$ for some $C>0$. Inequality (5) gives $x-C>n/q$. Thus every prime power $q\ge x$ must satisfy

$$
q>\frac{x^2}{x-C}=x+C+\frac{C^2}{x-C}.
$$

This is a necessary arithmetic condition on an unrestricted witness. On inserting the Baker–Harman–Pintz prime-gap estimate, (5) recovers the known $O(n^{21/80})$ upper bound on the positive deficit. Theorem 2 of Burr and coauthors had already given this exponent transfer by random deletion, and Chen and coauthors explicitly recorded the resulting $21/80$. Formula (5) uses the actual forward gap at the specified $n$ and has an elementary deterministic proof. No publication-priority claim is made for either finite inequality or their combination. [Burr et al., Theorem 2](https://www.renyi.hu/~p_erdos/1989-32.pdf) · [Baker, Harman and Pintz](https://doi.org/10.1112/plms/83.3.532) · [Chen et al., Theorem 2.7](https://ccj.pku.edu.cn/Article/DownLoad?id=679227200979013&type=ArticleFile)
