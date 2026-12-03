# Three antipodal pairs cannot extend to seventeen sites

Let a circle contain three distinct antipodal pairs determining seven distinct distances. In an eight-distance planar set with exactly those six sites on this circle, there are at most sixteen sites. This settles row 0 of the [two-parameter classification](../seven-next/six-angles.md) at every full-palette phase.

Normalize the phases to \(\pm1,\pm z,\pm w\). A noncentral off-circle pin sees at least four of the six anchors at old lengths, since any other length is the unique new one and its circle about the pin meets the core circle at most twice. The [seed projectors](six-extensions.md) and [component computation](supplement.md) apply. On each of the twelve rational pin components there are at most two distinct generic positions. If ten pins occur away from an intersection of two such components, then at least eight different seeds must meet an isolated constraint. Project every such seed by the exact resultant procedure of the main manuscript and accumulate its allowed irreducible factors. A component independent of the eliminated variable is added at its one projected value. Components involving the eliminated variable for which every product is automatic are recorded separately. Add the projections of all intersections of distinct nonvertical components, using their nonzero pairwise resultants. These operations cover the alternatives of eight isolated seeds or two intersecting components.

For the retained phase the [projector](low-project.py) gives 399 irreducible rational factors, including 14 from crossings. All have degree at most sixteen. Permuting and reorienting the three axes preserves the core. Thus the phase ratio of **any two oriented axes**, including either sign and inverse, must lie on the critical list if there are ten noncentral off-circle pins.

Represent the directions of the three unoriented axes on a circle of circumference \(\pi\). Their three consecutive gaps sum to \(\pi\). A rotation and reflection put them in the order \(0<\alpha<\beta<\gamma\) with \(\alpha+\beta+\gamma=\pi\). All three gaps have different absolute cosines, and none has cosine zero, since otherwise two old labels coincide. In particular \(\alpha<\pi/3\) and \(\beta<\pi/2\). For a reciprocal irreducible of degree \(2d\), divide by its central monomial and use the cosine recurrence to obtain a rational polynomial in the cosine of its phase. Discard factors whose sign-reversed partner is missing. Real root isolation with rational endpoints gives 702 distinct candidate cosines in \((-1,1)\). Their fixed-point dyadic enclosing intervals are pairwise disjoint; each reflected interval meets exactly the interval containing its opposite root.

The [angle sieve](angle-sieve.py) tests the identity

\[
\cos\gamma=\sin\alpha\sin\beta-\cos\alpha\cos\beta.
\]

All sines here are positive. Outward-rounded interval multiplication and integer square roots leave just 142 possible ordered gap triples. This test may retain extraneous triples, which is harmless for exclusion.

For each retained triple the unit axes are represented by \(u_0=(1,0),u_1=(\cos\alpha,\sin\alpha),u_2=(-\cos\gamma,\sin\gamma)\). The seven old squared labels are \(4\) and \(2\pm2\cos\eta\), \(\eta=\alpha,\beta,\gamma\). The four or more old hits of a pin include an opposite anchor pair \(\pm u\) and at least one other anchor \(v\). Assign squared old labels \(A,B,C\) to \(u,-u,v\). The pin \(p\) must satisfy

\[
 |p|^2=(A+B)/2-1,\quad p\cdot u=(B-A)/4,\quad p\cdot v=(A+B-2C)/4.
\]

The two dot products determine a coordinate box by an interval linear solve. Complementary old labels at \(\pm u\) force \(|p|=1\); three equal old labels force \(p=0\). Exclude these cases. Reject a candidate if its norm misses the prescribed interval or if two distances to the core are both certainly new and their intervals have empty common intersection. Test both choices of sign for the third anchor.

Distinct exterior sites have a uniform separation that depends only on the core's seven distances. Let \(\delta\) be the smallest old length and \(\Delta\) the smallest positive gap between old lengths. If two distinct exterior sites were separated by a distance \(0<s<\min(\delta/2,\Delta)\), it would be the sole new length. Each site can see at most one core anchor at distance \(s\), since distinct anchors are at least \(\delta>2s\) apart. At four or more common anchors, both lengths are old and differ by at most \(s<\Delta\), so they coincide. Three such anchors are noncollinear, which forces the two sites to coincide. This proves the claimed separation for arbitrary eight-distance sets.

Combine pin boxes only when the hull's upper diameter is strictly smaller than a rigorous lower bound for that separation. Two true sites can never lie in the same hull. The [pin-box calculation](antipodal-boxes.py) gives zero boxes for 22 triples, two for 112, and four for eight. Hence no triple permits ten noncentral off-circle pins. Seventeen sites with only six on the given circumference would require at least ten such pins, even allowing the centre.

## Reproduction

Use the base source files listed in [the reproduction manifest](reproduction.md), together with [low-project.py](low-project.py), [angle-sieve.py](angle-sieve.py) and [antipodal-boxes.py](antipodal-boxes.py). The certifying commands below use fresh checkpoint names. The projector and angle sieve create only the output files named on their command lines.

```text
python -B low-project.py 0 6 phase-replay.json
python -B angle-sieve.py phase-replay.json angles-replay.json
python -B antipodal-boxes.py angles-replay.json
```

The programs use exact arithmetic and rational root isolation before the directed interval calculations with scale \(2^{80}\). The last step checks a finite superset of phase triples and candidate positions. The saved [phase factors and seed indices](low-projection-0.json) and [cosine intervals and canonical triples](angle-candidates-0.json) are optional replay checkpoints.
