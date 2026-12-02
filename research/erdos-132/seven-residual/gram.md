# Rationalizing a planar distance pattern, and a six-site obstruction

A distance pattern records which unordered pairs of a labeled point set have equal lengths. Any two realizations of the same pattern have identical distance multiplicities.

**Proposition.** Every finite planar set of rational affine rank at most two admits a planar realization of the same distance pattern with rational squared distances. In particular every seventeen-site set of rational affine rank at most two has at least two lengths occurring at most seventeen times, by the theorem for commensurable squared distances. This gives another derivation of the lattice corollary; the earlier lattice argument also gives quantitative bounds at other orders. [Seventeen-site commensurable theorem](../seven-global/ramification.md) · [Earlier lattice theorem](../five-arithmetic/lattices.md)

Translate one point to the origin and use a rational basis of the span of the differences. First suppose the sites are noncollinear. The rational rank is then two, and the basis also spans the real plane. Write \(x_i\in\mathbb Q^2\) for the coordinates in this basis, and \(G_0\) for its positive definite real Gram matrix. For every equal-length pair of displacements \(a,b\), impose

\[
                  a^\mathsf T G a=b^\mathsf T G b
\]

on the three entries of the symmetric matrix \(G\). These rational linear equations define a real vector space with a rational basis. Its rational points are dense. In a sufficiently small neighborhood of \(G_0\), positive definiteness persists and all finitely many original strict inequalities between squared lengths retain their signs. Choose a rational \(G\) in this neighborhood satisfying the equations. Factoring \(G=L^\mathsf T L\) over the reals gives a planar realization \(Lx_i\) with the desired pattern, and every squared distance is rational.

For collinear sites, two displacement vectors of equal length must agree up to sign. This is also true of their coordinates in a rational basis since the coordinate representation is injective. Hence no nontrivial equality constraint is imposed. A generic rational positive definite form in at most two variables distinguishes all originally unequal labels. This also handles a collinear set of rational rank two, for which the original Gram matrix would be singular.

**Six sites of rank three.** In \(\mathbb Q(\zeta_{12})=\mathbb Q(i,\sqrt3)\) consider

\[
                    0,\quad 1,\ -1,\quad i,\ -i,\quad c=\sqrt3 .
\]

These six have rational affine rank three. Every planar realization of their distance equalities forces incommensurable squared distances. Indeed, the four edges joining \(\{1,-1\}\) to \(\{i,-i\}\) all have equal length. Each segment between a labeled opposite pair therefore lies on the perpendicular bisector of the other segment. The two segments have the same midpoint and are perpendicular. Their lengths are equal by another original equality, so their endpoints form a square. The marked zero is equidistant from all four and is its centre. After a similarity its marked vertices can be placed at \(\pm1,\pm i\). The three distances between \(c,i,-i\) are equal. Consequently \(c=\sqrt3\) or \(-\sqrt3\), and its squared distances to \(1,-1\) are \(4-2\sqrt3,4+2\sqrt3\) in some order. The square already supplies squared length \(1\).

The rank obstruction can also be seen directly. Keep the rational coordinates of the six sites in the basis \(1,i,\sqrt3\). The equal radii give \(G_{11}=G_{22}=g\). Equality between the two lengths from \(1\) to \(i,-i\) gives \(G_{12}=0\). Equality between the lengths from \(c\) to \(i,-i\) gives \(G_{23}=0\), and comparison with the edge \(i,-i\) gives \(G_{33}=3g\). The remaining entry \(G_{13}=t\) is free in the linear system of length equalities. Thus

\[
        G=\begin{pmatrix}g&0&t\\0&g&0\\t&0&3g\end{pmatrix},
        \qquad \det G=g(3g^2-t^2).
\]

Distinctness gives \(g>0\). Requiring a planar Gram matrix now forces \(t/g=\pm\sqrt3\). Both choices give positive semidefinite matrices of rank two and are exchanged by the two real embeddings of the squared-distance field. The positive definite matrices between them have rank three. Thus the rational approximation used in rank two cannot be carried across this constraint. The six-site pattern itself has squared-distance multiplicities \(4,4,1,4,1,1\) at \(1,2,3,4,4-2\sqrt3,4+2\sqrt3\), respectively. The general seventeen-site case over this field remains open in this analysis.
