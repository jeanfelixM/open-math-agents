# Further bounds in the six circular families

The row indices, phases and full-palette hypotheses are those of the [six-family manuscript](six-extensions.md). Each statement below concerns the same six-site core in a planar set with at most eight distances.

## Counting distinct generic pins

In the seven-chord families, each noncentral off-circle pin sometimes supplies old lengths at several of the anchor triples. A curve can therefore carry several seeds representing the same pin. Retain the numerator pair and denominator \((x_s,y_s,D_s)\) of each seed. On a rational irreducible curve \(q\), valid seeds \(s,t\) produce the same coordinates precisely when \(q\) divides both \(x_sD_t-x_tD_s\) and \(y_sD_t-y_tD_s\). Those equalities persist at every point of the curve where both seeds are valid. At a real phase we only need the resulting upper bound on distinct admissible pin positions.

All twelve rational curves for row 0 carry only two distinct coordinate pairs each. In row 2 the 112 curves have one coordinate pair on 105 curves, two on four curves, and three on three curves. Let \(s_q\) denote these counts, and let \(M=\max_q s_q\).

Fix a parameter pair permitting ten geometrically distinct noncentral off-circle pins and choose one valid seed per pin. A seed either belongs generically to one of the catalogued components containing the parameter, or contributes an isolated incidence to the seed-specific Bézout bound \(I\) in the main manuscript. At a point lying on several catalogued curves, all generic positions together number at most

\[
 M+\sum_{\{p,q\}\text{ through the point}}\min(s_p,s_q).
\]

Indeed, choose a curve of maximum weight through the point and pair it with each of the others. The estimate also holds at points lying on no catalogued component. Sum over the parameter pairs that can accommodate ten pins. The weighted crossing term is bounded by the sum of \(\min(s_p,s_q)(a_pd_q+b_pc_q)\) over all unordered pairs of different components, where the components have bidegrees \((a_p,b_p)\) and \((c_q,d_q)\). Therefore the number of ordered phase pairs permitting ten pins is at most the floor of \((I+\text{weighted crossing bound})/(10-M)\).

| Row | \(M\) | Isolated seed incidences \(I\) | Weighted crossing bound | Ordered phase pairs permitting ten pins, at most |
|---:|---:|---:|---:|---:|
| 0 | 2 | 1,218,030 | 472 | 152,312 |
| 2 | 3 | 3,201,937 | 198,748 | 485,812 |

Run `python -B curve-pins.py 0 2` to verify these counts. This [checker](curve-pins.py) uses the source files in the [reproduction manifest](reproduction.md).

## Complete aligned-anchor projection for row 4

Row 4 has eight old chord labels and contains the triple \(w,zw,z^2w\). After rotation these are \(1,z,z^2\). Assign the three old labels at those anchors, retaining every one of the \(8^3\) assignments. The remaining three anchors, the norm constraint, the forbidden divisors, real-unit-circle reciprocity and the exact fiber calculation are those of the main manuscript. The projection is to the original first phase \(z\). Reordering or jointly rotating the anchors does not affect the lengths or the number of admissible positions.

The [aligned checker](aligned.py) divides the 512 assignments into eight disjoint blocks according to the first label and unions their exact projection results. In each critical fiber it need only test the seeds whose necessary projection conditions permit that fiber, together with all seeds on a dominant curve. Every omitted seed has already been excluded at that projected value by a nonzero resultant or a forbidden divisor.

For row 4 there are no dominant seeds and 19 critical projected irreducibles carrying at least ten necessary seeds. Every remaining projected factor carries at most six. The exact number-field tests give fewer than ten eligible pins at every critical fiber. Thus a planar eight-distance set containing this full-palette core and exactly six sites on the given circumference has at most sixteen sites. Run `python -B aligned.py 4 3` from this directory. The final argument gives the number of worker processes and does not affect the calculation.

The same method completes row 5. Rotate its first three consecutive same-layer anchors \(w,zw,z^2w\) to \(1,z,z^2\). There are no dominant seeds and 18 critical projected irreducibles. At most one seed survives on any critical real fiber, and all other projections already have fewer than ten. Run `python -B aligned.py 5 3`. Together with rows 1 and 3 of the main manuscript, this excludes **all four eight-chord families** as 17-site full-palette cores when exactly six sites lie on the given circle.

Two explicit isolated row-4 examples contain a phase of infinite order. For the shorter construction put \(z=(-1+i\sqrt{15})/4\) and \(t=-z^{-2}=(7-i\sqrt{15})/8\). The six phases \(1,z,z^2,t^{-1},zt^{-1},zt\) have eight old squared lengths. The point \(3z/2\) sees four of them. The phase \(z\) has infinite order since its trace \(z+z^{-1}=-1/2\) is rational and is not an algebraic integer.

For another construction let \(u\) be the root of \(u^3+2u^2-3u-8\) in \((7/4,2)\), let \(y=(u^2+u-2)/2\) and put \(t=u/2+i(1-y)/2\). Take the same six phases with \(z=i\). The pin \(iy\) sees four of the eight old squared lengths. Here \(t+t^{-1}=u\) is not totally real, since the irreducible cubic has negative discriminant. A root of unity plus its inverse has only real conjugates, so \(t\) has infinite order. Both examples contain a diameter. They realize the full eight-chord palette. Run `python -B cubic-example.py` for the [exact coordinate checks](cubic-example.py).
