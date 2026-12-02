# Counting the fourth diagonal of orthoplex polyominoes

Robert A. Russell conjectured a formula for the number of connected sets of $n$ vertices in the binary cube of dimension $d=n-4$ that vary in every coordinate. Here is a computer-assisted proof by finite enumeration. For every integer $n\ge5$, the count is

$$
 T(n,n-4)=\frac{2^{n-7} n^{n-9}}{6}(n-4)(n-5)(n-6)
 (n^6-14n^5+65n^4-189n^3+594n^2-1305n+6832).
$$

Thus the limiting proportion among ordinary fixed $n$-cell polycubes spanning $n-4$ axes is $1/8$, by comparison with the leading coefficient 8 in the formula of Barequet and Shalah. For example, exactly eight 7-cell sets span the cube in dimension 3, one for each choice of an omitted vertex. The corresponding counts for 8 cells in dimension 4 and 9 cells in dimension 5 are 7,272 and 1,465,600. [Original conjecture](https://oeis.org/A355997) · [Unrestricted formula](https://oeis.org/A259015) · [Barequet–Shalah](https://doi.org/10.4230/LIPIcs.SOCG.2015.19)

## Why only three axes need detailed treatment

Write $Q_d=\{0,1\}^d$, with an edge between vertices that differ in one bit. Each fixed orthoplex polyomino spanning $d$ axes has exactly one translate with the minimum in each coordinate equal to zero. This identifies the objects with vertex sets in $Q_d$. For a connected set, varying in every coordinate implies full affine dimension, because its edges include a vector parallel to each coordinate axis.

For each such vertex set, distinguish a spanning tree of its induced graph $H$ and count it with weight $1/\tau(H)$, where $\tau(H)$ denotes the number of spanning trees. The total weighted count is exactly the number of vertex sets. This is the repeated-coordinate strategy used for ordinary polycubes in the work of Barequet and Shalah. We count the trees and adjacencies for the binary cube directly.

Color each edge of the tree by its changed coordinate. Its $n-1$ edges use all $d=n-4$ colors, so there are three occurrences beyond the first occurrences. Let $r$ be the number of colors that appear at least twice. Then $1\le r\le3$, and there are exactly $h=r+3$ edges of those colors. Remove all the other edges. Each remaining component lives in a copy of $Q_r$, and the contracted components form a tree. Call the components *pieces*. Let $S_1,\ldots,S_s$ be the shapes of the pieces with at least two vertices. A shape is a connected vertex subset of $Q_r$ up to coordinatewise xor translation. If $w_i=|S_i|$, then

$$
 \sum_i(w_i-1)=h,\qquad t=n-h-s
$$

pieces are single vertices. The contracted tree has $t+s=n-h$ vertices. Every edge of the contracted tree changes a different singleton color. The Hamming distance between two pieces in the singleton coordinates alone is therefore their distance in that tree. Distinct pieces contain distinct cube vertices, and an edge of $H$ between two pieces is possible only when the pieces are neighbors in the contracted tree.

For neighboring shapes $S_i,S_j$, choose the endpoints $a\in S_i,b\in S_j$ of their distinguished joining edge. Their relative xor translation is $z=a\mathbin{\mathrm{xor}}b$. The full induced graph between them is then a matching of size

$$
 M_{ij}(z)=|S_i\cap(S_j\mathbin{\mathrm{xor}}z)|.
$$

Conversely, exactly $M_{ij}(z)$ choices of endpoint pair give this translation. The translations chosen on the edges of a tree are consistent without further constraints. A joining edge incident to a one-vertex piece is always a bridge in $H$.

## Counting a prescribed multiset of shapes

Choose the $r$ repeated axes in $\binom{d}{r}$ ways. The remaining $d-r$ axes can be assigned bijectively to the joining edges in $(d-r)!$ ways. For fixed shapes, let $P$ denote the probability that independent, uniformly chosen spanning trees of their induced graphs use each of the $r$ repeated colors at least twice in total. The code counts their edge-color profiles by enumerating edge subsets and testing for a spanning tree. The quota counts only the edges distinguished by the selected tree.

Let $c_S$ be the multiplicity of shape $S$. Treat the nontrivial pieces and the $t$ one-vertex pieces as individually labeled during the count. The factor restoring indistinguishability is $1/(t!\prod_S c_S!)$. There are $2^d$ choices for the absolute position given relative placements, with a further factor $b(S)=1/|\operatorname{Stab}(S)|=|\operatorname{Orbit}(S)|/2^r$ for each nontrivial shape.

To see the last factor explicitly, fix a root piece of the labeled contracted tree and a representative of every shape. Choose its absolute translation in the repeated coordinates, choose the root's bits on singleton axes, and select endpoint representatives for every joining edge. The singleton bits of all pieces are determined by the labeled tree. For each realized embedding, each nontrivial piece can independently change its representative by a member of its stabilizer, transporting its incident endpoints and its internal spanning tree. These give exactly the redundant encodings. For a one-vertex piece the stabilizer in $Q_r$ is trivial. The labeled enumeration is free of further rotational or reflection quotients.

Summing the internal tree choices subject to the quota multiplies $P$ by $\prod_i\tau(S_i)$. The outstanding graph weight is therefore

$$
 R=\frac{\prod_i \tau(S_i)}{\tau(H)}.
$$

Only a finite number of joining edges can affect this ratio. The next step sums their effects over all trees, for arbitrary $n$.

## Summing over the other vertices

For the moment fix a contracted tree with endpoints chosen on all its edges. Let $E$ be the set of its edges joining two nontrivial pieces. For $J\subseteq E$, let $R(J)$ be the product of the following ratio over the connected components of the forest $J$. Use all internal edges of those pieces and all the matching edges on the links in $J$. Take the product of the internal spanning-tree counts divided by the spanning-tree count of this connected graph. Isolated pieces contribute 1. Thus $R(\varnothing)=1$ and $R(E)=R$, because the omitted joining edges touch singleton pieces and are bridges.

By Boolean inclusion–exclusion,

$$
 R(E)=\sum_{G\subseteq E}\delta(G),\qquad
 \delta(G)=\sum_{J\subseteq G}(-1)^{|G|-|J|}R(J).
$$

A link in $G$ whose matching has size one makes $\delta(G)=0$. Its single edge is a bridge, so toggling it in $J$ leaves $R(J)$ unchanged. It suffices to enumerate forests $G$ on the $s\le 6$ nontrivial pieces. For fixed $G$ sum $\delta(G)$ over the possible endpoint pairs on its edges, obtaining $D(G)$. Equivalently, enumerate all shifts with $M_{ij}(z)\ge2$ on every link, multiplying by the product of their $M_{ij}(z)$. The code uses Kirchhoff's matrix-tree theorem for the small induced graphs in $R(J)$.

For fixed $G$, contract its edges. Each resulting component $B$ has mass $m_B=\sum_{i\in B}w_i$. There are also $t$ labeled singletons of mass one. An edge between two contracted components has $m_Bm_C$ choices of endpoints. Each resulting tree, including these choices, lifts to exactly one contracted tree containing $G$ and choices of endpoints on its additional edges. The weighted Cayley formula obtained from Prüfer words therefore counts these completions by

$$
 n^{n-h-|G|-2} \prod_B m_B.
$$

Indeed the masses sum to $n$, and the number of vertices is $n-h-|G|$. For one vertex the displayed quantity is $n^{-1}n=1$. This use of inclusion–exclusion permits additional links between nontrivial pieces. For a fixed realized tree their contributions sum to its exact weight $R(E)$.

## The finite identity

Let $C_{r,s,e}$ be the sum over unordered multisets of $s$ nontrivial shapes with $\sum(|S_i|-1)=r+3$ of

$$
 P\,\frac{\prod_i b(S_i)}{\prod_S c_S!}
 \sum_{\substack{G\text{ a forest on }[s]\\|G|=e}}
 D(G)\prod_B m_B.
$$

The preceding count gives the following normalized sum, with $u^{\underline j}=u(u-1)\cdots(u-j+1)$ and $u^{\underline 0}=1$,

$$
 \frac{T(n,n-4)}{2^{n-4} n^{n-9}}
 =\sum_{r,s,e} \binom{n-4}{r}\,
 (n-h-1)^{\underline{s-1}}\,n^{4-r-e} C_{r,s,e}.
$$

The falling factorial is $(d-r)!/t!$ when $t\ge0$. If $n-4<r$, the binomial coefficient vanishes. Otherwise $n-h-1\ge0$, so the falling factorial vanishes when $t<0$. This covers every $n\ge5$, including those too small to contain a given shape multiset.

The accompanying [exact enumerator](orthoplex.py) enumerates every connected subset of $Q_r$ up to translation with at most $h+1$ vertices. It finds 1 admissible multiset for $r=1$, 10 for $r=2$, and 89 for $r=3$. All determinants, probability weights, and coefficient operations are exact. After summation and factorization the expression is

$$
 \frac{(n-4)(n-5)(n-6)(n^6-14n^5+65n^4-189n^3+594n^2-1305n+6832)}{48}.
$$

Multiplying back gives the claimed formula. The conjectured expression enters the code only in the final equality check. The finite computation is part of the proof.

A [separate argument](../combinatorics/fixed-diagonal-limit.md) derives the limiting proportion on every fixed diagonal.

## Lean certificate for the algebraic identity

The [Lean 4 certificate](OrthoplexAlgebra.lean) proves the final identity for every nonzero rational $n$, hence for every integer $n\ge5$. Its theorem `cleared_identity` holds even at zero after both sides have been multiplied by $n^2$. The group number is $r$, the row comment gives $s$, and the signed coefficient of $n^q$ inside the row is $C_{r,s,e}$ for $e=6-r-q$. The row carries $(n-r-4)^{\underline{s-1}}$, and each group carries $\binom{n-4}{r}$. These are exactly the weights in the finite identity above.

The counting reduction is proved in the preceding sections. Python enumerates the graph weights using exact determinants. Lean verifies the algebra from those rational weights to Russell's polynomial. The [certificate generator](make_algebra_certificate.py) reads the coefficients directly from the enumerator. Run `python make_algebra_certificate.py --check` to regenerate the source in memory and compare it with the saved certificate.

On 2 December 2026 the source comparison passed and `lean OrthoplexAlgebra.lean` completed with exit code 0 on pinned Lean 4.33.1, commit `819816b2e0a3bf405af45ae5c7af2491d8f5bee6`, with the project's Mathlib and package libraries on `LEAN_PATH`. The sole import is `Mathlib.Tactic.Ring`. The kernel reported these dependencies for `normalized_identity`.

```text
[propext, Classical.choice, Quot.sound]
```

## Verification and provenance

Run `python orthoplex.py` with Python and SymPy. The script prints the factored symbolic expression and checks that subtraction of the conjectured expression gives zero. The [independent small-cube check](orthoplex-small.py) scans vertex subsets directly. It counts every qualifying set in dimensions 1 to 5. A [second direct census](../combinatorics/audit_orthoplex.py) extends the check through dimension 6, where 28,545,500 rooted sets give 182,691,200 fixed sets of 10 cells.

On 2 December 2026 Left to Solve listed the mathematical problem in its queue for formalization. An earlier open pull request supplied a Lean statement with its proof left open. The unrestricted polycube count and its spanning-tree approach are prior work. This proof specializes the counting to binary cubes and checks Russell's polynomial. The present verification combines exact Python arithmetic, SymPy, and a Lean certificate for the final algebra. Publication priority and a Lean formalization of the full counting argument remain open. [Problem brief](https://lefttosolve.com/p/oeis-a355997/agent.txt) · [Earlier statement](https://github.com/lefttosolve2/open-math-agents/pull/120665) · [Barequet–Shalah](https://doi.org/10.4230/LIPIcs.SOCG.2015.19)
