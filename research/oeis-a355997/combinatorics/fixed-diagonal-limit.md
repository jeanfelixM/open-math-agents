# The binary-cube fraction on every fixed diagonal

Fix an integer $j\ge0$. Let $D(n,d)$ count connected sets of $n$ unit lattice cells in $\mathbb Z^d$, up to translation, whose centers span $d$ dimensions. Let $T(n,d)$ count those whose centers fit in a translate of $\{0,1\}^d$. For $d=n-1-j$ and $n\to\infty$,

$$
\frac{T(n,d)}{D(n,d)}=2^{-j}+O_j(n^{-1}).
$$

Thus the fourth diagonal ($j=3$) has limiting fraction $1/8$, and the fifth has limiting fraction $1/16$. The exact fourth-diagonal polynomial is proved separately. The argument here gives the same limit without computing that polynomial. [Russell's conjecture](https://oeis.org/A355997) · [Barequet–Shalah framework for ordinary polycubes](https://cris.iucc.ac.il/en/publications/counting-n-cell-polycubes-proper-in-nk-dimensions/)

## A labeled tree model

Take a uniformly random labeled tree on $n$ vertices. Assign its $m=n-1$ edges coordinate labels using a uniform surjection onto $[d]$. Root the tree at vertex 1, set its position to zero, and give each edge a uniformly random sign, independently. Traverse the tree, adding the signed coordinate unit vector along each edge. Some trees fold onto themselves. In general an injected image can also have lattice edges beyond the tree.

Let $L$ be the total number of these labeled, colored, signed trees. Every proper polycube, together with a spanning tree of its adjacency graph and a labeling of its cells, produces one of these encodings. Conversely each injective encoding specifies that data. In particular any proper polycube has at least $n!$ encodings, and one with a tree adjacency graph has exactly $n!$.

## Almost all encodings have tree images

A uniformly chosen surjection induces a uniformly random partition of $m$ edges into $m-j$ nonempty blocks. For fixed $j$, the chance that all nonsingleton blocks are pairs is $1-O_j(1/n)$. Indeed the number of such partitions is $m^{\underline{2j}}/(2^j j!)$. Every other block-size profile uses at most $2j-1$ edges in its nonsingleton blocks, and hence contributes $O_j(m^{2j-1})$. For $j=0$ the assertion holds exactly.

Given the pairs, their $2j$ edges form a uniformly chosen subset of the edges of the tree. With probability $1-O_j(1/n)$ they form an induced matching: no two of them share an endpoint, and no two of their endpoints from different edges are adjacent. To see this, for $\ell=2,3$ the expected number of unoriented paths of length $\ell$ in a uniform Cayley tree is

$$
\frac{n^{\underline{\ell+1}}}{2}\frac{\ell+1}{n^\ell}=O(n).
$$

The probability of containing a specified path is $(\ell+1)/n^\ell$, by contracting the path and applying weighted Cayley (a component of size $w$ has $w$ choices for the endpoint of every incident edge). Each bad pair of edges lies at the ends of a path of length 2 or 3. The probability that those two edges both belong to the designated $2j$ edges is $2j(2j-1)/(m(m-1))$. A union bound proves the assertion.

Call an encoding good if both conditions hold. Contract the designated matching edges. Each resulting component is a singleton or a two-cell piece. The contracted graph is a tree, with a different singleton coordinate on each edge. The distance between two pieces *in these coordinates* in the $\ell_1$ metric equals their tree distance, since no coordinate can cancel along their path. Different pieces therefore cannot overlap, and only neighboring pieces can be lattice-adjacent. No two neighboring pieces are both nontrivial, by the induced matching condition. Between a singleton and its neighboring piece of size two, only the one tree link can occur: the two points in the piece differ in a repeated coordinate. Thus every good encoding is injective and its full cell-adjacency graph is exactly its tree, for every sign assignment. Connectedness and the presence of all $d$ edge directions give full affine dimension.

## The signs decide confinement

A singleton coordinate always has width one. For a coordinate used twice, deleting its two tree edges gives three components, each with a constant value in that coordinate. They form a path after contraction. Along the path, the two signed steps use independent fair signs (reversing a rooted orientation simply flips its sign). The coordinate occupies two levels exactly when the two steps have opposite signs. This has probability $1/2$. Distinct repeated coordinates use disjoint pairs of signs. Thus exactly the fraction $2^{-j}$ of good encodings fits a binary cube.

Every good image consumes exactly $n!$ encodings. All other images combined contribute at most the number of remaining encodings divided by $n!$ to either count. Consequently

$$
D(n,d)=\frac{L}{n!}\big(1+O_j(1/n)\big),\qquad
T(n,d)=\frac{L}{n!}\big(2^{-j}+O_j(1/n)\big),
$$

which proves the ratio.

If desired, write $S(m,d)$ for the Stirling number of the second kind. Cayley's formula gives $L=n^{n-2}2^{n-1}d!\,S(n-1,d)$. The pair-partition calculation gives $S(m,m-j)=m^{2j}/(2^j j!)\,(1+O_j(1/m))$. Substitution yields leading counts $D(n,n-1-j)\sim2^{n-j-1}n^{n+j-3}/j!$ and $T(n,n-1-j)\sim2^{n-2j-1}n^{n+j-3}/j!$.

This proof is an independent asymptotic check and extension of the exact calculation. Historical priority for the general fixed-diagonal limit has not been established here.
