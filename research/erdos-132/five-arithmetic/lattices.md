# Rare distances on lattices with incommensurable squared lengths

Let \(X\) be any \(n\)-point subset of a translated planar lattice. Suppose the squared lengths of the lattice vectors are not all rational multiples of one number. For each fixed \(0<\eta\le1\) and sufficiently large \(n\), at least \(c_\eta n\) distinct positive distances of \(X\) occur on at most \(\eta n\) unordered pairs. The constant is uniform over the lattice and the subset. For every \(n\ge2\), at least \(\lceil\log_2 n\rceil\) distances occur on at most \(n\) pairs. The arguments work equally for finite subsets of the rational span of two independent real vectors, by clearing finitely many denominators.

The linear lower bound has the optimal order even for collinear subsets. This theorem concerns arbitrary sparse subsets and places no size bound on the coordinates or the containing rectangle. The integer square lattice, whose Gram coefficients are rationally proportional, has square portions with \(o(n)\) distinct distances in total. The all-orders logarithmic bound for the square lattice follows by a separate parity argument. [Parity criterion](dyadic.md) · [Guth and Katz, grid construction](https://arxiv.org/abs/1011.4105)

## Counting long pairs with few displacements

In any Euclidean dimension, let \(M\) be the largest number of vectors of any one positive length in \(X-X\), counting \(v,-v\) together. Take an integer \(2\le t\le\lfloor n/2\rfloor\) such that \(2M(t-1)\le\eta n\). Then

\[
 R_\eta(X)\ \ge\ \frac{t}{2M}.
\]

For a unit direction \(u\), order the \(n\) scalar projections, including ties. Let \(W\) be the maximum, over \(u\), of the difference between the \(t\)-th projection from the top and the \(t\)-th from the bottom. The maximum exists by compactness and continuity of the order statistics. Fix a displacement \(v\) longer than \(W\), oriented positively along itself. An edge with this displacement must start strictly below the lower boundary or end strictly above the upper boundary in that direction. There are at most \(2(t-1)\) such endpoints, each giving at most one edge in its prescribed role. Consequently every length above \(W\) occurs on at most \(2M(t-1)\) pairs in the full set.

In a maximizing direction take the top and bottom \(t\) sites, disjointly and breaking ties arbitrarily. All \(t^2\) cross-pairs have projection gap at least \(W\). A pair of length at most \(W\) must have displacement exactly \(Wu\), so there are at most \(t\) such pairs. Divide the remaining \(t(t-1)\) edges by \(2M(t-1)\) to obtain the displayed estimate. With \(M\) bounded this proves a linear lower bound directly. The maximizing-direction construction appeared in our earlier argument, where a distance-energy estimate gave order \(n/[M\log(2+n/M)]\). The direct edge count here gives order \(\eta n/M^2\) when the indicated \(t\) exists. [Previous proof](../continue-geometry/structured-core.md)

## The lattice shapes

If two equal-length lattice vectors \(v,w\) are different even up to sign, \(e=v+w\) and \(f=v-w\) are perpendicular and independent. They span a finite-index sublattice. In their basis every lattice point has rational coordinates. Put \(A=|e|^2\) and \(B=|f|^2\). The quotient \(A/B\) must be irrational, since otherwise every squared length \(Ax^2+By^2\) for rational \(x,y\) would be a rational multiple of \(A\). Thus two lattice displacements have the same length precisely when their coordinate differences agree in absolute value on both axes. Each label has at most two displacement vectors up to sign, so \(M\le2\). Taking \(t=\min(\lfloor n/2\rfloor,\lfloor\eta n/4\rfloor+1)\) when \(t\ge2\) proves the stated growth. For example \(R_1(X)\ge\lceil(\lfloor n/4\rfloor+1)/4\rceil\) for \(n\ge5\).

For the finite statement send \(e,f\) to perpendicular unit coordinate vectors. The map is injective and preserves each distance **equality**. Replacing the metric may merge distinct old labels. Each rare new label nonetheless contains at least one rare old label, and distinct new labels give distinct old labels. The rational-plane theorem gives the claim.

If there were no two such lattice vectors, \(M=1\). Every distance occurs on at most \(n-1\) edges, since translation by a fixed nonzero oriented vector gives disjoint finite paths. Moreover there are at least \(n-1\) lengths: all other sites have distinct distances from a site uniquely minimizing a generic scalar projection. This also covers the finite statement directly. The same maximizing-direction count proves the claim at lower thresholds.
