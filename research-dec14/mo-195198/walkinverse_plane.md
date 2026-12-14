# An obstruction from two directions of asymmetry

We use Sections 1–3 of [the spectral notes](walkinverse_spectral.md), including the determinant and the expansion (6). The hypothesis in this note is

* **(N)** No two distinct nonunit roots of the reduced walk have a quotient that is a root of unity.

There is no simplicity or algebraicity hypothesis. A *bad* line of root vectors is one on which the multiset of actual roots fails to be closed under inversion. Every other root line is *good*.

**Theorem.** Under (N), if the finitely supported integer walk is eventually fair and asymmetric, its nonunit roots generate a group of rank exactly two. At least three lines are bad. In fact there are at least four, in conjugate pairs. The group has no nonunit roots fixed by complex conjugation on any bad line.

The two main tests used below are (i) every good line requires a tie between two intrinsic measures of asymmetry and (ii) in each nonzero parity class absent from a bad line there must be a shift by twice a particular vector. The parity classes refine the square-class argument by JohnnyHBomb in [the problem notes](https://lefttosolve.com/p/mo-195198). We apply them within two-dimensional subspaces only.

## 1. Orientation-independent data

Give the free group of root vectors the real vector space $V$ of the spectral notes. Use costs $c(s)$ positive on the stable nodes, choosing a generic real linear form. By test 2 there, every choice is balanced. The multisets $U,W$ consist of the roots of positive cost and the inverses of those of negative cost, respectively. All nodes on the same line are oriented the same way. Write
$$
 D(z)=G_U(z)/G_W(z),\qquad B(z)=D(z)/D(1/z).
$$
Flipping the orientation of a whole line replaces its factor $D_0(z)$ by $1/D_0(1/z)$. Indeed $(1-z/s)/(1-1/s)=z(1-s/z)/(1-s)$ and the two counts on that line agree. In particular $B$ is independent of all choices. Flipping a good line even preserves $D$.

At any common node $s$ of equal multiplicity $e$ we have
$$
 L_{U,s}=L_{W,s}
 \quad\Longleftrightarrow\quad
 D(z)=1+O((z-1/s)^e)\quad (z\to1/s).
 \tag{8}
$$
This criterion is also in the degree obstruction of JohnnyHBomb. For a direct proof use the local interpolation formula in the spectral notes, with $Q=G_S/(1-sz)^e$. Its value $Q(1)$ is independent of the side $S$. The pairing of jets $f,g$ by evaluating the Taylor truncation of $fg$ at $1$ is nondegenerate, since multiplication by a suitable power of $z-1/s$ isolates the lowest nonzero coefficient at order $e-1$. Thus equality of the local evaluations is equivalent to equality of the jets of $1/Q$. At unequal multiplicities the $L$ lists necessarily differ by their top orders, including when a node is absent on one side.

Once $L$ matches, the two local $H$ lists match if and only if $D=1$ through order $e-1$ at $s$ as well. This follows by the same nondegeneracy, since $H$ is obtained by multiplying the input to $L$ by $G_{\mathrm{opposite}}(1/w)$, and $G_U,G_W$ are nonzero at $s$. Thus under an $L$ match the $H$ test is exactly
$$
 B(z)=1+O((z-s)^e)\quad (z\to s).
 \tag{9}
$$
Call a vector *marked* if it lacks an exact reciprocal match with equal multiplicity or, with such a match, fails (9). The definition is independent of orientation, since $B(1/z)=1/B(z)$. Here and below a paired vector refers to both opposite vectors and the matching roots.

**Every vector of a good line is unmarked.** Choose a cost vanishing on just this line and perturb it slightly in either direction. On the line, process nodes in order of increasing length, with all off-line costs larger than twice the largest cost on the line. In either orientation, if all shorter nodes match for $L,H$, the singleton $L$ coefficient in (6) at the current cost forces an $L$ match. All longer paths there use only shorter nodes. The current $L$ match for both orientations gives $D=1$ to the required orders at both $s$ and $1/s$ since $D$ did not change. This gives the $H$ match and completes induction.

Each bad line $R$ has a shortest marked vector, since at least one node is unpaired. Let $t_R$ denote that vector with either sign, and use $t$ for the actual stable node when oriented. For any generic cost let $d$ be the least cost of a marked vector. In (6) all $L$ lists of cost less than $2d$ match, and all $H$ lists of cost less than $d$ match. Indeed proceed in increasing positive cost. At cost $v<2d$ all nonsingleton $L$ terms and all terms using just $H$ have matched factors, since the $H$ costs they use are at most $v/2<d$. The singleton $L$ terms at that cost match separately by independence of actual frequencies and triangularity in the jet order. For $v<d$, (9) now gives the $H$ match. This proves the assertions.

In particular a minimum marked vector has an exact reciprocal match and its $H$ lists differ. By (N) its stable node is unique at that vector. A small perturbation of a form vanishing on just $R$ makes $t_R$ such a minimum. At its doubled cost, the $H$ discrepancy requires an $L$ discrepancy at the actual node $t^2$. No other term can intervene, using generic distinct vector costs. The node $t^2$ cannot be a positive real number, by strict convexity of the centered moment generating function. Consequently $t$ is nonreal. Conjugation cannot fix the line $R$, since it preserves the ordinary log-modulus form, nonzero on $R$, and then (N) would imply $\bar t=t$. This also rules out rank one.

## 2. A tie forced by a good line

Suppose $S$ is a good line and some bad line exists. For a generic real form $\mu$ annihilating $S$ (no other root line in its kernel), the minimum of
$$
 |\mu(t_R)|,\qquad R\text{ bad},
 \tag{10}
$$
must occur on at least two lines. Here genericity may be required to avoid the finitely many accidental equalities of projected vector costs.

If the minimum $d_0$ were unique, say at $t=t_R$, perturb $\mu$ a little in both directions across $S$, keeping $t$ stable. The least marked node is still $t$. By (8) the presence of a local $L$ discrepancy at any stable node off $S$ is unchanged by the flip of $S$. For either cost $c_\pm=\mu\pm\epsilon\nu$ the preceding section forces any such discrepancy to have cost at least $2c_\pm(t)$. In particular, on the layer of $\mu$-cost $2d_0$ it must have $\nu$-cost exactly $2\nu(t)$.

In the plus orientation take $u$ the shortest stable node of $S$, with $\nu(u)>0$. The coefficient in (6) at $u t^2$ has no singleton $L$ discrepancy by the preceding paragraph. For small enough $\epsilon$ its only possible uncancelled contribution consists of $L$ at $u$ followed by $H$ at $t$. To see this, the $L$ discrepancy at cost at least $2c_+(t)$ cannot be followed by even the cheapest squared node, of cost $2c_+(u)$. A discrepant $H$ must be at $t$, since all other marked nodes have projected cost strictly greater than $d_0$, while unmarked nodes below $2c_+(t)$ have both lists matched. The residual cost is just $c_+(u)$. This length-two contribution is nonzero. Its highest power of the polynomial variable $n$ comes from the leading nonzero jet in $L_u$ and the leading differing jet in $H_t$, with all derivatives on the exponentials. Its multiplier includes $K(1/u,1/t)\ne0$ from (5). This contradiction proves the tie.

## 3. Parity inside a plane

Take a plane $E$ spanned by root vectors. All equations involving only vectors in $E$ are available with the same $L,H$ as in the full problem. More precisely choose a form annihilating $E$ and no outside root line, then perturb it slightly by a prescribed generic cost on $E$. In the resulting expansion the projected cost of every outside factor is strictly positive, so no such factor can enter a frequency whose vector lies in $E$. If $E=V$, this restriction is automatic.

Let $R\subset E$ be bad. Take any additive map on the lattice generated by the vectors of roots in $E$ to an elementary abelian two-group. Fix a nonzero class $C$ represented in the plane but absent on $R$. Take an auxiliary cost $\eta$ on $E$ with kernel $R$, and perturb by a small generic linear form so $t=t_R$ is oriented with small positive cost. Choose the cheapest stable node $s$ of class $C$ under the perturbed cost. Then
$$
 [s],\quad [s]+2[t]\quad\text{are both represented in } C.
 \tag{11}
$$
In fact the actual frequencies $s,st^2$ are both nodes.

Indeed, paths of class $C$ in (6) must start with an $L$ node in $C$. All other factors are squared. The first possible $H$ discrepancy is at $t$, by taking the perturbation small. Inductively all $L$ lists of class $C$ match below $c(s)+2c(t)$, in particular at $s$. At $s t^2$ the only nonsingleton possible discrepancy is the nonzero length-two contribution $L_s,H_t$ as in Section 2. This forces a singleton $L$ discrepancy at the indicated frequency.

## 4. Excluding two bad lines

If a plane $E$ contains just one bad line and any other root line, (10) fails. Indeed take a form annihilating $E$ as in Section 3 and perturb it to vanish on the good line but be small and nonzero on the bad one.

Now suppose $E$ contains exactly two bad lines. Use their shortest marked vectors as the two coordinate vectors $(1,0),(0,1)$. By (10), applied with the same small perturbation construction to any good line in this plane, all other lines must be the two diagonals. In fact a form annihilating a good line must have the same absolute value at both coordinate vectors.

All vector coordinates in this basis are rational, as they belong to the rational span of two independent elements of the free lattice. Let $D$ be the least positive integer clearing all the denominators of the root vectors in this plane. Color each vector $(x,y)$ by $(Dx,Dy)$ modulo two. Class $(1,0)$ could occur only on the horizontal axis. Applying (11) with the vertical axis as $R$ makes this impossible. Similarly $(0,1)$ is absent. Thus $D$ is even, since $(1,0)$ is a vector of the root configuration. By minimality of $D$ there is some vector of color $(1,1)$, necessarily on a diagonal. Apply (11) with $R$ horizontal and its mark oriented to the right. Two diagonal vectors at the same nonzero height, differing by $(2,0)$, must have coordinates $(\pm1,\pm1)$. But $D$ is even, so these would have color zero. This contradiction excludes the plane.

If the bad lines span a subspace of dimension at least three, the real Sylvester–Gallai theorem applied in an affine chart gives a plane containing exactly two bad lines. For completeness normalize each line by setting its ordinary log-modulus to one. In the resulting finite noncollinear set of points choose a point and a connecting line with smallest positive distance. If the line has at least three of the points, two lie on the same closed side of the foot of the perpendicular. The nearer point has strictly smaller positive distance from the line joining the farther one to the original off-line point, by comparing the two bases in the common triangle. This contradiction gives an ordinary line, whose span with the origin is the prohibited plane.

If the bad lines span a space of dimension one or two and some root line lies outside that space, its plane with any bad line contains just that one bad line, also impossible. Rank one was already excluded. Hence the rank is two and at least three lines are bad. They occur in distinct conjugate pairs, proving the theorem.

The remaining cases include rank two with several bad lines, and the root-of-unity coincidences excluded by (N).
