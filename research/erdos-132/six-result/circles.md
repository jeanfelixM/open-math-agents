# Seventeen points and six points on a circle

**Theorem.** Suppose a planar set has at most eight distinct positive distances and exactly six points on the circumference of a circle. If those six have two independent angular deformations preserving their directed-difference equalities, the set has at most sixteen points.

**Consequence for Erdős #132.** Any seventeen distinct points containing such six circular sites determine at least two distances, each occurring on at most seventeen unordered pairs. If a counterexample had nine or more distinct distances, at least eight of them would have to occur at least eighteen times each, which already exceeds its 136 unordered pairs. If its circle contained a seventh site, the earlier seven-circle result would apply. [Seven-circle bound](../seven-variable/variable-families.md) · [Official problem](https://lefttosolve.com/p/erdos-132)

To define angular dimension, fix one of the six angles at zero. For every true congruence \(\theta_i-\theta_j=\theta_k-\theta_l\bmod 2\pi\), impose \(v_i-v_j=v_k-v_l\) on their angular velocities, with the fixed point's velocity zero. The dimension is the number of real degrees of freedom in this homogeneous linear system. The theorem includes isolated algebraic choices of the two angles, even if they are rational multiples of a full turn.

The [six-site classification](../seven-next/six-angles.md) lists six two-parameter families. Write \(z,w\) for the corresponding unit phases and \(H=\{1,-1\}\). The seven-chord families are \(H\{1,z,w\}\) and \(\{1,z,z^2\}\{1,w\}\), where adjacent sets are multiplied term by term across all choices. Four more families have eight chords.

| Six-circle core | What rules out seventeen |
|---|---|
| Three antipodal pairs | 399 necessary rational factors reduce to 142 angular triples. After the exact degeneracy and separation tests, the largest number of remaining candidate sites per triple is four. [Antipodal proof](../six-extensions/antipodal.md) |
| Two rotated copies of \(1,z,z^2\) | A two-axis projection and two certified geometric screens exclude every putative ten-pin extension. [Projection, geometry and replay](../six-extensions/grid-method.md) |
| The four eight-chord families | Polynomial elimination and exact calculations in the remaining parameter fibers bound the off-circle sites. The aligned three-anchor argument closes the final eight-chord row. [Four-family proof](../six-extensions/six-extensions.md) · [Aligned anchors](../six-extensions/supplement.md) |

In the two-row family a counterexample would require eleven sites off the circumference. At most one is the centre, so at least ten must be noncentral. Every such site has old chord lengths to at least four of the six anchors. Three assigned distances determine its coordinates. This turns the extension question into polynomial conditions on the phases and permits an exhaustive calculation over all real drawings.

For this family the exact elimination produced 11,955 possible first-angle cosines and 12,837 possible second-angle cosines. Out of their 153,466,335 pairs, an integer screen retained 126,281. Exact angular identities rejected 26,879 degenerate cores. The remaining 99,402 gave at most three candidate boxes each. The two projection lists were required only for a putative ten-site extension, so the final box count provides no universal three-site bound. [Certified first-axis projection](../six-extensions/low-projection-2-z.json) · [Second-axis projection](../six-extensions/grid-orbit-w.json)

The result has a written proof with exact algebra and directed interval calculations. The rank-two classification and calculations are separate from the [Lean proof about affine grids in the plane](../six-field/RealGrid.lean). The unrestricted seventeen-point conclusion remains open.
