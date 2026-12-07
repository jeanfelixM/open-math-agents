# A fixed three-shape repair in orders five through eight

For $n\ge5$ let $A=T_{(n)}$, $B=T_{(n-1,1)}$, $C=T_{(n-2,1,1)}$. Consider any nonzero signed dihedral sector with real rotation character or a single eigenspace of a nonreal rotation character. At **each** order $n=5,6,7,8$, the same projective plane section
$$
     \det\bigl(xI-y(A+2C)-z(B+3C)\bigr)=0
$$
is smooth and geometrically irreducible on every such sector. Projection to $[y:z]$ is simply branched with symmetric geometric monodromy. Each individual full multivariate determinant on these geometric sectors is absolutely irreducible. This repairs the two-shape test's explicit odd-order collisions without discarding the power-sum specialization. No general-order smoothness assertion follows from these calculations. [Odd-order obstruction](ODD-OBSTRUCTION.md) · [Discriminant and monodromy argument](SPARSE.md)

## Finite certificates

Using the rotation-orbit and signed-orbit construction, [three_shape.py](three_shape.py) constructs matrices for each of the three indicated overlay types. It specializes a primitive $2n$-th root of unity to an element of order $2n$ modulo the indicated prime, and evaluates the resultant in $x$ of
$$
 f(x,t)=\det\bigl(xI-t(A+2C)-(B+3C)\bigr),\qquad \partial f/\partial x
$$
on a complete root-of-unity grid of size greater than $d(d-1)$, where $d$ is the sector dimension. An inverse Fourier transform reconstructs the polynomial in $t$. Its degree is exactly $d(d-1)$ and its gcd with its derivative is 1 in every listed case. The leading coefficient and squarefreeness therefore lift to characteristic zero. In each list the four signed sectors come first in $(+,+),(+,-),(-,+),(-,-)$ order. The further entries are indexed by rotation frequency in the stated order. Galois conjugation supplies the rest. The coordinates $x,y,z$ and the three coefficient matrices have the same roles throughout.

- Order five modulo 40961: signed dimensions $6,0,0,4$, then dimensions $3,5$ at $k=1,2$.
- Order six modulo 147457: signed dimensions $12,2,2,12$, then dimensions $9,12,10,12$ at $k=1,2,3,4$.
- Order seven modulo 86017: signed dimensions $27,7,7,22$, then dimensions $28,33$ at $k=1,2$.
- Order eight modulo 65537: signed dimensions $65,30,30,65$, then dimensions $85,93,94$ at $k=1,2,4$.

Thus there are 25 nonempty representatives. The squarefree-discriminant proof of smoothness, geometric irreducibility, and full symmetric monodromy is identical to that in [the two-shape test](SPARSE.md). The monodromy is for the $x$ projection.

## Transfer back to the full power-sum matrix

Because $n-2>n/2$ for $n\ge5$, a partition of $n$ contains at most one part from $\{n-2,n-1,n\}$. Put $p_1=1$ and set all other power sums to zero except $p_n=u,p_{n-1}=v,p_{n-2}=w$. The restricted full determinant becomes
$$G(u,v,w)=\det(I+uA+vB+wC).$$
The connected-overlay matrix $A$ is invertible on every sector, so the determinant of the full block has degree $d$ in $p_n$ with nonzero constant leading coefficient. A factorization in the full power-sum ring would persist with positive $u$-degrees on this first restriction. In particular $G$ has total degree exactly $d$.

Next set $w=2u+3v$. The resulting affine plane polynomial is irreducible by dehomogenizing the smooth plane form, changing the signs of both free variables. Its total degree remains $d$: otherwise the original homogeneous form would be divisible by $x$, which contradicts its irreducibility in degree $d\ge2$. If $G$ had any two nonconstant factors, the degrees of both would have to survive under the linear plane substitution because their sum is $d$ before and after the restriction. This rules out a factorization. The argument does not require the coefficient $A+2C$ to be invertible. [Connected-overlay nonsingularity source and earlier transfer](../stanley-structure/STRUCTURE.md)

## A concrete all-order question

For a sector of dimension $d\ge2$, consider the determinant surface in projective three-space given by $\det(xI-yA-zB-wC)=0$. If its singular locus is finite (possibly empty), a generic projective plane has smooth irreducible section. Indeed one can avoid every singular point and all planes tangent to the smooth locus: the tangent-plane map has image of dimension at most two in the three-dimensional dual projective space. The resulting plane curve is smooth, and two components of a positive-degree plane curve would have to meet by Bézout. Such a generic plane can also be chosen with degree preserved on passing to the affine chart $x=1$; the argument for $G$ then applies. Conversely, if the singular locus contains a curve, every projective plane meets it, and every proper plane section through such a point is singular there. The fixed section verified above therefore also shows that this surface has only finitely many singular points in each of the listed sectors at orders five through eight.

This formulation separates the structural bottleneck from certification in any finite order. It suffices to rule out curves of singularities in a four-matrix pencil. At a corank-one point, the adjugate has rank one and the four partial derivatives of the determinant are its trace pairings with $I,A,B,C$. At corank at least two the adjugate vanishes. Controlling these loci uniformly in $n$ remains open here.

Run `python -B three_shape.py` with NumPy, SymPy and python-flint. An optional order argument from 5 through 8 checks just that order.
