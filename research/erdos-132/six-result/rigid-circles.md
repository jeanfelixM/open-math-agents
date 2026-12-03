# Seventeen points containing six angularly rigid circular sites

**Theorem.** Suppose six of seventeen distinct planar points lie on one circle. Fix one of the six angles and impose all equalities of directed angular differences among the six. If the associated homogeneous system has no nonzero angular velocity, then at least two distinct distances each occur on at most seventeen unordered pairs of the full set.

In particular this proves the seventeen-point case of Erdős #132 whenever the set contains the vertices of a regular hexagon or six vertices of a regular heptagon. The other eleven points have arbitrary coordinates. [Regular hexagon proof](regular-hexagon.md) · [Heptagon proof](../six-extensions/rigid-hept.md)

Suppose the assertion fails. The entire set has at most eight distances, at most four sites per line and at most six per circle. A rank-five system of directed-difference relations on six angles forces the six sites into one rotated regular polygon of order at most 32. The determinant giving the denominator is a sum of at most 32 signed incidence minors, each zero or of absolute value one. [Determinant bound](../six-extensions/width.md)

Listing all primitive six-site subsets of all cyclic groups up to this order gives the following 208 rigid orbits after rotations and multiplication of exponents by a unit. The extension proofs below retain all geometric unit multiples, either by computations invariant under field automorphisms or by enumerating the actual dihedral classes. Other circles with more than six sites in the full set are already covered by the [seven-circle theorem](../seven-variable/variable-families.md). [Reproduce the orbit table](../six-extensions/rigid-list.py)

| Chord lengths among these six sites | Abstract cyclic orbits | Argument |
|---:|---:|---|
| 3 | 2 | The hosts are the regular hexagon and the regular heptagon. The two linked proofs compare squares shared by additional points and use nine-site field inheritance. |
| 4 | 5 | The hosts have orders eight and nine. Field membership and the circle radii of points with few old distances exclude a counterexample. [Four-chord cases](../six-extensions/rigid-four.md) |
| 5 | 15 | The 37 dihedral classes are in orders ten, eleven and twelve. Their eight-distance extensions with exactly six sites on the original circumference have at most fifteen sites. [Five-chord theorem](../six-extensions/rigid-five.md) |
| 6 | 38 | The eight-distance extension maximum is twelve even over all eligible six-chord cores of conductor at most 32, including nonrigid ones. [Sharp bound and twelve-site example](../six-extensions/rigid-six-low.md) |
| 7 | 58 | Only two rigid classes permit a noncentral off-circle site, and each permits only one. Both have order eighteen. [Exact coordinates and checks](../six-extensions/rigid-six.md) |
| 8 | 90 | No rigid class permits a noncentral off-circle site. [Eight-chord calculation](../six-extensions/rigid-six.md) |

This exhausts the rigid cases. The separate [two-parameter theorem](circles.md) handles the opposite possibility of two independent angular deformations.
