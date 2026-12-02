# A rare distance at every binary scale

Among any \(n\ge2\) distinct points with rational Cartesian coordinates there are at least **\(\lceil\log_2 n\rceil\) different positive distances**, each realized by at most \(n\) unordered pairs. The bound holds after an arbitrary similarity. At five points the bound of three is attained by the origin and the four signed unit coordinate vectors. The square attains the bound of two at four points. This explicit all-orders result applies to the finite question in [Erdős #132](https://www.erdosproblems.com/132). The unrestricted asymptotic power bound in [our earlier manuscript](../dec-layers/rank-budget.md) eventually grows faster, with an unspecified starting order and constant.

## A binary partition criterion

Suppose the points are separated by a finite succession of binary partitions. At each step each current block may split into two nonempty children or stay whole. The **level of a pair** is the step that first separates it. Assume pairs of the same Euclidean length always have the same level. Several different lengths may have one level. Omit steps that separate no pair anywhere. At least \(\lceil\log_2 n\rceil\) occupied steps remain, since each step at most doubles the number of blocks.

**Bichromatic diameter lemma.** For disjoint nonempty finite planar sets \(A,B\), at most \(|A|+|B|\) ordered pairs \((a,b)\in A\times B\) attain the largest cross-distance. Indeed if \(z=b-a\) has largest possible norm, then \(\langle z,z'\rangle\le |z|^2\) for every \(z'\in B-A\), with equality only at \(z'=z\). Thus \(z\) uniquely maximizes that linear functional on the Minkowski sum \(P=\operatorname{conv}(B)+\operatorname{conv}(-A)\). Both supporting faces of the summands in direction \(z\) must be singletons, since their sum is a singleton. The maximizing pair realizing \(z\) is therefore unique. A planar sum of convex polygons has no more vertices than the sum of the vertex counts of its summands: turning the support direction once, a maximizing vertex can change only when it changes in one of the summands. A segment changes twice and a singleton never changes, with the case of two singletons immediate. Hence the number of such \(z\) is at most \(|A|+|B|\).

At each occupied step choose the largest length among all pairs first separated there. In every contributing block this is the largest cross-distance between its two children. By the lemma its multiplicity in that block is at most the number of sites in the block. The splitting blocks are disjoint, and the same length cannot occur at another step. Its full multiplicity is therefore at most \(n\). Distinct occupied steps give distinct rare lengths. Even an incomplete hierarchy certifies one rare length for each successful step, provided no label occurs across different steps or in both a separated and an unresolved pair.

Multiply rational coordinates by a common denominator to put them in \(\mathbb Z^2\). Use congruence modulo the nested sublattices

\[
 L_{2j}=2^j\mathbb Z^2,\qquad
 L_{2j+1}=2^j\{(x,y)\in\mathbb Z^2:x+y\text{ is even}\},\quad j\ge0.
\]

Each has index two in its predecessor. A nonzero integer vector \(v=(a,b)\) belongs to \(L_k\setminus L_{k+1}\) exactly when \(v_2(a^2+b^2)=k\). Indeed, divide \(a,b\) by their common power of two. Different parities give an odd sum of squares; two odd coordinates give a sum congruent to two modulo four. Thus equal distances first separate at the same step. Finiteness of the point set lets us terminate once all residues are distinct. Woodall's classical two-coloring of each single-distance graph in the rational plane uses related parity structure. The argument here orders all distance classes together and applies the bichromatic diameter bound separately at every partition. [Woodall, *Distances realized by sets covering the plane*](https://doi.org/10.1016/0097-3165(73)90020-4)

The same criterion applies if the complex coordinates, after a similarity, lie in a conjugation-stable valued subfield of \(\mathbb C\) with a discrete valuation \(v\), residue field of order two and \(v(\overline z)=v(z)\). Equal squared lengths then have equal \(2v(z-w)\). The cosets of the valuation ideals split into two at a time. Start below the minimum pair valuation and stop above the maximum. This includes imaginary quadratic fields in which 2 ramifies, with the valuation at the prime above 2.

There is a coordinate-free consequence for sets whose squared distances are all rational multiples of one number. In the noncollinear case, send two sites to \(0,1\) by a similarity. For any site \(x+iy\), subtracting its two squared distances to these anchors gives \(x\in\mathbb Q\), then \(y^2\in\mathbb Q\). Fix a site with nonzero ordinate \(y_0\). Its squared distance to each other site gives \(yy_0\in\mathbb Q\). Hence all ordinates are rational multiples of \(\sqrt d\) for the same positive squarefree integer \(d\), the square class of \(y_0^2\). The field is \(\mathbb Q(\sqrt{-d})\). Whenever \(d\equiv1,2\bmod4\) its discriminant is even, so 2 ramifies and the all-orders logarithmic bound applies. Collinear sets have at least \(n-1\) rare lengths directly. [Quadratic fields and ramification, Proposition 2.5](https://math.uchicago.edu/~may/REU2018/REUPapers/Li%2CChe.pdf#page=6)

## Testing a distance equality pattern

The existence of a suitable hierarchy depends only on the list of equal distances. It can be decided by linear algebra over \(\mathbb F_2\). Begin with one block. At each round use only pairs \(ij\) inside a current block. For each equality class of such pairs choose a representative \(ab\) and impose

\[
                  x_i+x_j=x_a+x_b \quad\text{in }\mathbb F_2 .
\]

Seek a solution for which at least one internal pair has \(x_i+x_j=1\). Test nullspace basis vectors, since a linear functional nonzero somewhere is nonzero on at least one basis vector. Refine every current block by the bit \(x_i\). All internal edges of a given label separate simultaneously or all stay internal. A round increases the number of blocks, so there are at most \(n-1\) successful rounds.

If the search stalls with two sites still in the same block, **no complete hierarchy** existed, regardless of earlier choices. To see this, fix any hypothetical successful hierarchy. Of its steps that separate a pair still internal in the current partition, take the earliest. Give each point the child bit from that step, assigning zero to an unsplit block. Every currently internal pair either first separates at this step in the hypothetical hierarchy, giving one, or first separates later, giving zero. The choice of earliest step excludes any other case. This bit assignment satisfies all current equations and makes a split, contradicting a stall.

There is a direct lower bound even when the hierarchy stalls. Form the matrix \(H\) over \(\mathbb F_2\) of the initial equality equations, with one column per site and rows \(e_i+e_j+e_a+e_b\). For any finite planar configuration,

\[
                  R(X)\ \ge\ n-1-\operatorname{rank}_{\mathbb F_2} H .
\]

Indeed, let \(d=n-1-\operatorname{rank}H\) and choose a basis of solutions modulo constant colorings. Their bits at each site give a vector in \(\mathbb F_2^d\), whose pairwise differences depend only on the distance label. The differences span \(\mathbb F_2^d\): a nonzero functional annihilating them would make a nontrivial combination of basis colorings constant. Choose \(d\) independent differences and change basis so they become the standard unit vectors. Splitting successively by the \(d\) bits leaves at least one pair first separated at each step, witnessed by the corresponding unit vector. The partial-hierarchy argument proves the bound. A hypothetical set with exactly one rare distance must therefore have equality-matrix rank at least \(n-2\). This rank test uses the real planar geometry only in the bichromatic diameter lemma.

In particular, a real counterexample cannot have even a finite modular realization of the following kind. For some \(k\ge1\), assign two integer coordinates to each point, distinct as pairs modulo \(2^k\). Require that equally long edges of the real pattern have congruent squared norms modulo \(2^{2k}\) in these coordinates. Every nonzero displacement modulo \(2^k\) has norm valuation strictly below \(2k\), so these congruences produce a binary hierarchy. Distances of different real labels may merge in the modular test. This also excludes any counterexample whose equality pattern can be realized by distinct sites in \(\mathbb Q_2^2\), by clearing denominators and reducing sufficiently accurately.

The accompanying exact checker compares the greedy test with exhaustive binary refinements on small distance patterns, checks all subsets of a 12-point integer rectangle, and verifies the sharp small examples. The rational-plane proof itself uses no finite enumeration. [Checker](check.py)
