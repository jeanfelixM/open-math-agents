# Further restrictions on a rank-two example

Assume (N), eventual fairness and asymmetry. This note uses the determinant expansion (5)–(6) of [the spectral notes](../walkinverse_spectral.md) and the orientation-independent marks of [the plane notes](../walkinverse_plane.md). A stable node is an actual frequency in either of the two stable lists. Square brackets map actual frequencies to the free lattice. Let $c$ be a real linear cost, positive on all stable nodes. Let $d$ be the least cost of a marked node and $T$ the set of all stable nodes of cost $d$ which are marked.

## 1. A version of the shift test with a cutoff and ties

Let $m>0$ and let $J$ be a subgroup of the frequency group containing
$$
 w^2 \quad\text{for every stable node }w\text{ with }2c(w)\le m+2d.
$$
One can work instead in the additive free lattice and impose $2[w]\in J$ under the same cutoff. Take a nonidentity coset $C$ in this quotient. Suppose its cheapest stable nodes have cost $m$, and call their set $A$. Then a vector
$$
 [s]+2[t],\qquad s\in A,\quad t\in T,
$$
which has only one decomposition from $A\times T$, must be represented by a node. Indeed the **actual frequency** $st^2$ must occur, and has unequal local $L$ lists. Uniqueness in the actual group suffices in place of vector uniqueness.

The order of the highest differing jet at $st^2$ for the $L$ lists is $e_s-1+h_t$, where $e_s$ is the common multiplicity at $s$ and $h_t$ is the order of the highest differing jet at $t$ for the $H$ lists. In particular at least one multiplicity at the target is at least $e_s+h_t$.

To check the assertion, the induction of Section 1 of the plane notes gives equal $L$ lists strictly below cost $2d$ and equal $H$ lists strictly below $d$. It does not need a unique minimum since each singleton $L$ frequency is processed separately. At cost $d$ the $H$ lists differ precisely on $T$ by (9) there. All nodes at that cost match reciprocally since their $L$ lists agree. Under (N) each vector there determines at most one actual stable node.

In the nonidentity coset, every term of cost at most $m+2d$ must start with an $L$ in that coset since every squared frequency it uses belongs to $J$. In increasing cost order the singletons force all local $L$ lists of the coset to agree strictly below $m+2d$. Indeed a path starting with an $L$ discrepancy and having further factors would use a cheaper discrepant $L$, and a path with a discrepant $H$ would cost at least $m+2d$. In particular the $L$ lists coincide at all of $A$. At the endpoint the only possible longer discrepant terms have precisely an $L$ at $s\in A$ and an $H$ at $t\in T$. When the decomposition is unique, the coefficient of degree $e_s-1+h_t$ is nonzero. Its two derivative orders must fall entirely on the exponentials, leaving the nonzero kernel $K(1/s,1/t)$ and the nonzero initial multiplier. The singleton at $st^2$ must cancel that polynomial, proving both statements.

For a generic cost and any nonzero parity class of the free lattice this applies with no restriction on the location of the cheapest node $s$ relative to $t$. Both choices are unique by the $L$ matches and (N). The cutoff permits other quotients when the first affordable nodes generate a smaller group.

### Two illustrations

Use coordinates $(k,l)$ with ordinary stable cost $k$ and conjugation $(k,-l)$. Suppose these coordinates are integral for all root vectors. If the shortest marks are
$$
 (1,\pm1),\ (2,\pm1),\ (3,\pm2),
$$
then the whole configuration is impossible, irrespective of longer roots and their multiplicities. For a good slope $l/k=p$, the minimum of $|l_i-p k_i|$ over signed marks must be tied. Solving the pairwise ties gives the only possible good slopes $0,\pm 3/4,\pm3/5$. (One may also allow extra slopes by testing all pairwise equalities before the minimum test.) Thus the cheapest nodes of parity class $(0,1)$ for the ordinary cost are precisely $(2,\pm1)$. The marks $(1,\pm1)$ are cheapest. The four sums are distinct, including $(4,1)$, whose direction is neither good nor bad. This contradiction can be missed by perturbing the ordinary cost before applying the test.

Another impossible set of shortest marks in integral coordinates is
$$
 (1,\pm3),\ (3,\pm1).
$$
Here the same minimum test gives good slopes only $0,\pm1$. First use the transverse cost $c(k,l)=3k-l$ which annihilates $(1,3)$. Orient all off-line nodes so this cost is positive. Write $h$ for its smallest positive value. If $h<6$, each node at that height must lie on a good line, since the nonzero absolute costs of the other marks are $6,8,10$ and the bad marks are primitive. At that height two nodes must be separated by $2(1,3)$ by (7) of the spectral notes. In fact no such shift is possible among the three good lines at height $h<6$. Their first coordinates are $h/2,h/3,h/4$, in a range of width $h/4<2$. Thus $h=6$ because $(1,-3)$ occurs. In particular no diagonal node has first coordinate $1$ or $2$. At ordinary cost $1$ or $2$, every available node now has second coordinate divisible by three. Apply the cutoff with $m=3,d=1$ and the quotient by second coordinate modulo three. The class $1$ first has the node $(3,1)$, the only node of this class at that cost. Every permitted square factor costs at most $5$, so its underlying node has cost at most $2$. The forced sum $(5,7)$ is in a prohibited direction.

## 2. Width at a good line

Fix a good line $S$, a nonzero cost $\mu$ vanishing on it and a form $\nu$ positive in a chosen orientation on $S$. Use the two perturbations $c_\pm=\mu\pm\epsilon\nu$. Off $S$ take the orientation with positive $\mu$. Let $T_0$ be the shortest marks of least $\mu$-cost $d_0$ and put
$$
 a=\min_{t\in T_0}\nu(t),\qquad b=\max_{t\in T_0}\nu(t).
$$
If a nonzero parity class occurs on $S$, let $u$ be its shortest representative in the chosen orientation. Then
$$
 \nu(u)\le b-a.
$$
For small generic $\epsilon$ the plus shift produces a singleton $L$ discrepancy at $v=u t^2$ where $\nu(t)=a$. Since flipping a good line leaves $D$ unchanged, the discrepancy at this off-line node persists for the other choice. Its minus cost is at least $c_-(u^{-1})+2(d_0-\epsilon b)$ by the class induction in Section 1. Substitution gives the bound.

For the shortest node $z$ without a parity restriction one still has $\nu(z)\le2(b-a)$. Indeed at $zt^2$ in the plus orientation the mixed term $L_z,H_t$ is nonzero. A discrepant $L$ followed by any squared factor costs too much. A differing $H$ in an $L$ path already uses at least twice the minimum marked cost, leaving exactly the cost of the shortest node $z$. An all-$H$ discrepancy can only be a singleton, since the cheapest squared factor costs twice as much as $z$. If a singleton $H$ at that frequency intervenes, its underlying node belongs to $T_0$ and has $\nu$-value $a+\nu(z)/2$, proving the claim. Otherwise a singleton $L$ must differ there, and in the opposite orientation its cost must still be at least $2(d_0-\epsilon b)$. This gives the same inequality.

## 3. Two simple geometric obstructions

Let $t$ be an exposed vertex of the convex hull of all signed shortest marks. Choose coordinates with $t=(1,0)$ and with $|x|<1$ on every other mark (up to sign). Rescale $y$ so that the minimum positive absolute height of any other mark is $1$. Write $H$ for the minimum positive absolute height of any root vector. Then
$$
 H>1/2.
$$
Indeed every off-axis root direction has $|x/y|<2$. This holds on a bad line by the bounds on the mark. On a good line of slope parameter $p=x/y$ the minimum of $|x_j-py_j|$ over marks must be tied. For $|p|\ge2$ that minimum is $1$, achieved only by $t$ up to sign. By (7) of the spectral notes the row $y=H$ contains a pair separated by $(2,0)$. Its width is strictly less than $4H$, proving the inequality. Every row of height $0<h<2H$ admits the same shift from either extreme in each coset modulo twice the group on the axis. This follows directly by restricting (6) to height $h$, since no off-axis squared factor can enter such a frequency. In particular the row of height $1$ admits this test.

Finally take the lattice generated by the signed shortest marks themselves. The two conjugate bad directions adjacent to the ordinary real axis and the two adjacent to the kernel of the log-modulus cannot both give bases of this lattice by their shortest marks. For if $(a,\overline a)$ and $(b,\overline b)$ are two such bases (allowing individual sign changes), write $b=u a+v\overline a$. Conjugation gives the change-of-basis determinant $u^2-v^2=\pm1$ with $u,v$ integers. The two pairs therefore give the same directions, impossible for two or more distinct pairs of bad lines. In particular this excludes unimodular fans in the lattice of the signed marks.

These restrictions still leave the general rank-two question open.
