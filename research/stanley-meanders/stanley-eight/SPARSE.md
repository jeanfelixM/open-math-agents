# A two-matrix test for the full power-sum determinant

At order eight, fix a signed rotation/reflection sector for a real rotation character, or a single rotation eigenspace for a nonreal character. Write $d$ for its dimension. Let $A$ count connected overlays (type $(8)$), and $B$ indicate type $(7,1)$, both restricted to this space. The projective plane curve
$$
                    \det(xI-yA-zB)=0
$$
is smooth and irreducible over $\mathbb C$. Projection to $[y:z]$ is simply branched and its geometric monodromy is the full symmetric group $S_d$. Consequently the **full multivariate block determinant is absolutely irreducible**. The descent of products of conjugate blocks over $\mathbb Q$ is given in the [rational factorization proof](FACTORS.md).

## Why a plane curve suffices at any order

Fix $n\ge3$ with the same sector definitions, and suppose $A=T_{(n)}$ is invertible there. This is automatic from the nonsingularity of the full connected-overlay matrix. In the full restricted determinant the variable $p_n$ occurs only through $p_n A$. The determinant therefore has degree $d$ in $p_n$, with nonzero constant leading coefficient. In any nontrivial factorization both factors have positive degree in $p_n$ and constant leading coefficients. Indeed their leading coefficients multiply to a nonzero constant, and a degree-zero factor would divide this constant.

Set $p_1=1$, $p_n=y$, $p_{n-1}=z$ and all remaining power sums up to $n$ equal to zero. The only surviving types are $1^n$, $(n)$ and $(n-1,1)$. The resulting matrix is $I+yA+zB$. A factorization would persist under this specialization by preservation of both positive $p_n$ degrees. Thus absolute irreducibility of the plane section suffices. Changing the signs of both free variables does not affect the test. [Connected-overlay nonsingularity, Di Francesco, Golinelli and Guitter, §5.3](https://arxiv.org/pdf/hep-th/9602025#page=22)

## Discriminant certificate and its consequences

Form $f(x,t)=\det(xI-tA-B)$ and $D(t)=\operatorname{Res}_x(f,\partial_x f)$. Up to a constant sign this is the discriminant in $x$. Its degree in $t$ is at most $d(d-1)$ by homogeneity: the discriminant of the homogeneous form is a binary form of exactly that degree unless identically zero. Full affine degree also says the direction $z=0$ has distinct eigenvalues. The test at order eight gives the following sector dimensions and discriminant degrees:

- Rotation $+1$, reflection $+,-$: dimensions $65,30$, degrees $4160,870$.
- Rotation $-1$, reflection $+,-$: dimensions $30,65$, degrees $870,4160$.
- Primitive rotation orders $4,8,16$: dimensions $94,93,85$, degrees $8742,8556,7140$.

In each case $D$ has the displayed degree and $\gcd(D,D')=1$ after reduction modulo 65537, with a primitive sixteenth root supplied by $3^{4096}$. The orbit-sum bases have entries in the cyclotomic integer ring. The leading coefficient and the resultant with the derivative are both nonzero modulo the chosen prime, hence nonzero in characteristic zero. All inverse characters are obtained by reflection and the remaining primitive characters by Galois conjugation. This proves projective squarefreeness of the discriminant for all geometric sectors.

If the plane form factored over $\mathbb C$, its factors could be taken homogeneous and monic in $x$ of positive degrees $a,b$. Their resultant in $x$ is homogeneous in $(y,z)$ of degree $ab$. It is either identically zero or has a projective zero, and its square divides the discriminant. Both possibilities contradict the test. The plane form and its degree-preserving dehomogenization are therefore irreducible.

For smoothness, factor locally over convergent power series into clusters for the distinct roots at a given value of $t$. This factorization follows by integrating the logarithmic derivative on separate circles enclosing the clusters to recover their power sums, then their coefficients. For a cluster of multiplicity $m$ its monic polynomial about the common root has its lower coefficients $O(t-t_0)$, so all roots in the cluster are $O(|t-t_0|^{1/m})$ away from that root (divide the equation by the leading power). The cluster discriminant vanishes to order at least $m-1$. Different-cluster resultants are units. A simple zero of $D$ thus means exactly one double root. Completing the square in the local quadratic then gives $w^2=(t-t_0)u(t)$ with $u(t_0)\ne0$. This is a smooth simple ramification point. Unbranched points, including all points over infinity, are smooth by the implicit function theorem.

Loops around the branch values act by transpositions. The monodromy action is transitive: otherwise the elementary symmetric functions on an orbit give a proper monic polynomial factor. Its coefficients are single-valued away from the branch values, extend across them by boundedness, and are polynomial by the linear growth bound on eigenvalues at infinity. Since these loops generate the fundamental group of the punctured plane, the transitive group is generated by transpositions. The graph of the swapped pairs is connected, and transpositions along a connected graph generate $S_d$. This conclusion concerns this pencil's eigenvalue variable $x$.

## Where the all-orders test breaks

For every odd $n\ge11$, some sector has $\dim\ker B\ge2$, hence the same two-matrix plane is singular at $[0:0:1]$. The sign of each matching's parity permutation gives the dimension imbalance forcing this. Singular examples already occur at orders five, seven and nine. Singular curves can still be irreducible. [Proof and exact instances](ODD-OBSTRUCTION.md)

In the six-dimensional doubly positive order-five sector, direct symbolic calculation gives a useful repair test. Replace $B$ by $B+cT_{(3,1,1)}$. At $c=0$ the monic gcd of $D,D'$ is $t$. At $c=1$ it is $t-1/2$: the collision moves. At $c=2$ the gcd is 1 and the discriminant has its full degree 30. The third type is available on an actual section of the power sums because two parts of size three cannot fit in a partition of five. A suitable section or an irreducibility test allowing singularities is still needed in arbitrary order.

## Reproduction

Run `python -B sparse_pencil.py` with NumPy and python-flint. It evaluates exact resultants at a complete finite Fourier grid longer than the degree bound, inverts the transform, checks the degree and gcd, and compares additional evaluations. The [saved certificates](sparse-certificate.json) identify the reconstructed polynomials by SHA-256. [Independent check](review_sparse.py) uses a different prime and interpolation method in one dimension-30 sector. Run `python -B repair_order_five.py` with SymPy for the rational gcds in the preceding paragraph.
