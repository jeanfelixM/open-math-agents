# Seven vertices of a regular polygon in a planar eight-distance set

Let \(X\) be a finite planar set with at most eight distinct positive distances. Choose seven of its sites on a circle \(C\) among the vertices of a regular polygon. Their **primitive order** \(M\) is the smallest such polygon order on \(C\). Equivalently, after rotating a vertex to 1, the selected phases generate the \(M\)-th roots of unity. Write \(e_M\) for the largest possible number of sites of \(X\) off the circumference of \(C\), including its centre if present.

**Theorem.** For \(7\le M\le32\), the exact maxima are

| Primitive order \(M\) | \(7\) | \(8,9,10\) | \(12\) | \(18,24,30\) | All other orders in the range |
|---|---:|---:|---:|---:|---:|
| Off-circle sites \(e_M\) | 3 | 4 | 5 | 2 | 1 |

With exactly seven sites on \(C\), at most twelve sites are possible. Up to planar similarity, precisely two sets attain twelve. Let \(w=\exp(\pi i/6)\). Each set consists of the seven \(w^j\) in its row, the centre, and the four sites \(w^a+w^b\) listed there.

| Core indices \(j\) | Additional pairs \((a,b)\) |
|---|---|
| \(0,1,2,3,4,5,6\) | \((1,2),(2,3),(3,4),(4,5)\) |
| \(0,1,3,5,6,8,10\) | \((1,8),(3,10),(3,8),(5,10)\) |

Both sets have distance multiplicities \(1,3,3,4,6,12,14,23\), and each is inclusion-maximal among planar sets with at most eight distances. If \(X\) has at least one off-circle site different from the centre, the bound \(|X|\le12\) holds even when the circumference contains further sites.

For Erdős problem 132, a seventeen-site counterexample with at most one distance occurring at most seventeen times must have at most eight positive distances, since eight distances with multiplicities at least eighteen already require 144 pairs, and there are only 136 pairs. Thus it cannot contain one of these seven-site cores and a noncentral off-circle site. In the case of sites on the circle and possibly the centre, every chord has multiplicity at most the number of circle sites, and the centre changes at most one chord multiplicity. There are at least three chord lengths already among seven circle sites, since a fixed vertex sees at most two other circle sites at the same distance. This excludes the remaining case. The general seventeen-point question is larger than this class. [Problem statement and discussion](https://www.erdosproblems.com/132)

## Masks and anchored points

Represent a core by seven distinct indices modulo \(M\). The recursion starts at zero, prunes any prefix with more than eight unsigned cyclic differences, takes the least translate or reflection with a vertex at zero, and requires the gcd of the indices and \(M\) to be one. For each mask write \(L\) for its old squared chord set, \(k=|L|\), and \(c=8-k\). The minimum \(k\) is three for \(M=7\), four for \(M=8,9\), five for \(M=10,11\), and at least six for every larger host. [Mask enumeration](masks7.py)

Call an off-circle point *anchored* if it is the centre or its distance to some core vertex is old. A noncentral pin sees each squared length at at most two circle vertices. It therefore has at least \(7-2c=2k-9\) old hits. With three old hits, its coordinates \((P,Q)=(z,\bar z)\) lie in \(K=\mathbb Q(\zeta_M)\). Subtracting three equations \((P-v)(Q-v^{-1})=\ell\) gives two linear equations with nonzero determinant because three circle sites are noncollinear. In Cramer's rule, each coordinate numerator has conjugate magnitudes bounded by 16 and its denominator by 8. This suffices for all \(M\ge12\).

A repeated pin-to-core length puts a noncentral pin on one of the \(M\) axes \(z=ru^j\), \(u=\exp(\pi i/M)\), \(0\le j<M\), with real signed \(r\). An axial pin with an old hit satisfies the monic quadratic \(r^2-Ur+1-\ell=0\), \(U=u^j v^{-1}+u^{-j}v\). Its conjugates have magnitude at most three. A pin off every axis sees seven different labels, at least \(k-1\) of them old. Only the complete heptagon permits just two old hits here. Normalize two hit vertices to \(1,v\), put \(P=1+x,Q=1+y\), \(A=1-v^{-1},B=1-v\), and \(E=b-a-AB\) for the two prescribed old lengths \(a,b\). Then \(xy=a\), \(Ax+By=E\), \(Ax^2-Ex+Ba=0\). The elements \(Ax\) and \(By\) solve \(T^2-ET+ABa=0\). At every embedding \(|E|\le8,|ABa|\le16\). Hence their magnitudes are less than 10. Either coordinate of the pin has an algebraic-integer numerator of magnitude at most 12 and a denominator of magnitude at most two over a quadratic extension of \(\mathbb Q(u)\). For implementation the same two-hit formula generates the three-hit list by restricting to the base residue field and checking the necessary hit count. [Modular candidate and subset checker](regular7.py)

## The zero-old-hit points

A noncentral pin with no old hit will be called free. At least four distinct projections occur on any axis because seven sites cannot be partitioned into fewer than four doubletons and singletons. A free pin can therefore occur only in hosts 7, 8 and 9. There it is axial. Its palette is

\[
 F(r,U)=\{1+r^2-ra:a\in U\},\qquad
 U=\{u^j v^{-1}+u^{-j}v:v\in\text{core}\},
\]

where \(4\le |U|\le c\). Distinct free pins share at least \(8-c\ge3\) labels, since the total new palette has size at most \(c\). For two shared labels, match projections \(a,a'\) on one axis to \(b,b'\) on the other and put \(A=a-a'\), \(B=b-b'\). Then \(rA=sB\). If the absolute radii differ, \(B^2-A^2\ne0\), and the first equality of labels gives

\[
 r=\frac{B(Ba-Ab)}{B^2-A^2}.
\]

If at least two absolute radii occur, every free pin participates in a pair of different radii. All such pins therefore come from a finite base-field list. The numerator and denominator here have conjugate magnitudes at most 64 and 32.

Otherwise all free pins have the same absolute radius \(R\), on at most \(2M\) possible directions. Fix one of their core palettes. For hosts 8 and 9 it exhausts the four available new labels, so the distance between two free pins must be old or in that palette. For host 7 the four-element core palette omits at most one of the five available new labels. Three directions of a regular 14-gon cannot form an equilateral triangle because \(3\nmid14\), hence at least two distinct mutual distances occur among three free pins. One must be old or in the fixed palette. In either situation \(R\) satisfies \(VR^2=\ell\) or \(VR^2=1+R^2-Ra\), where \(V\) is a positive squared chord between allowed unit directions. The signed radius convention is absorbed by enumerating both signs. The linear case \(V=1\) in the latter equation is \(aR=1\). Otherwise the leading coefficient \(J\) of the quadratic has magnitude at most four at every embedding, and \(JR\) is an algebraic integer with conjugates of magnitude at most six by its monic quadratic. These candidates complete the finite list apart from at most two equal-radius free pins in host 7, or one in hosts 8 and 9.

## Faithful reduction of the finite list

For \(M\ge12\) use a certified prime \(p>512^{[K:\mathbb Q]}\) split at a primitive \(M\)-th root. Distinct coordinates from the rational three-hit list stay distinct because a cross-multiplied difference between two such coordinates has absolute norm at most \(256^{[K:\mathbb Q]}\). A nonzero numerator of \(PQ-1\) has norm at most \(320^{[K:\mathbb Q]}\), so an off-circle pin stays outside the modular unit conic. The denominators remain nonzero.

For \(7\le M\le11\) use \(K=\mathbb Q(u)\), \(D=[K:\mathbb Q]\), and a certified split prime \(p>256^{4D}\). Fix one place of the compositum of the candidate fields over the chosen prime. Each of the individual degree-at-most-two lists takes residues in \(\mathbb F_{p^2}\). All coordinates except those from \(B(Ba-Ab)/(B^2-A^2)\) have numerator and denominator bounds 16 and 8. Two such sites lie in a common field of degree at most \(4D\), giving the preceding cross-difference bound. For a coordinate from the exceptional rational family the bounds are 64 and 32. Cross differences of two exceptional rational coordinates have bound 4096 in degree \(D\). Cross differences of a rational exceptional and a quadratic coordinate have bound 1024 in degree at most \(2D\). The corresponding unit-conic numerator bounds are 5120 in degree \(D\) or 320 in degree \(2D\). All are covered by the chosen prime. Distinct projections remain distinct since their differences have conjugate magnitudes at most four.

The shared arithmetic code certifies each prime using a known factor \(3^a>\sqrt p\) of \(p-1\), and tests directly for a residue of exact order \(M\) or \(2M\). The compatibility search visits subsets of residue pins, adding all core and mutual labels as it goes. Extra equalities modulo the prime can only relax its upper bound. [Prime certificate and subset recursion](../eight-regular/regular.py) · [Earlier finite-field proof](../eight-regular/regular-hosts.md)

## The final free pins

On the heptagon, the best anchored set and the best set from the full finite list both have size three. On the octagon and nonagon the largest such sets have size at most four. To exclude an improvement, fix a compatible anchored subset and let \(S\) be its squared labels outside the old palette after reduction. For a free pin with \(h\) distinct projections, at most \(c-h\) of the true new labels can be absent from its core palette. This bound also applies to the number of modular elements of \(S\) not represented there. If \(|S|\ge c-h+2\), the first \(c-h+2\) distinct residues in \(S\) contain two represented labels \(e,f\). Assign them to distinct projections \(a,b\). Subtraction gives \(r=(f-e)/(a-b)\), with a nonzero denominator in the residue field and \(r\ne0\) there. This also shows that the free pin has a well-defined reduction at the chosen place. Two pins on the same true ring and different directions must have different reductions because their common absolute radius reduces to a nonzero element and the \(2M\)-th roots remain distinct. Try every assignment and check all core, anchored and free-to-free labels. The test allows a hypothetical free pin to coincide after reduction with an anchor.

For the heptagon, the only possible four-site exceptions require either three anchors and at least one free pin, or two anchors and two free pins on the same ring. The 483 three-anchor subsets each have five new residues and admit no such free pin. Among the 882 two-anchor subsets, half have four new residues and half have five. After taking dihedral representatives, all 63 surviving records identify the pair of putative free sites with the pair of anchors modulo \(p\). This equality is impossible in characteristic zero. In fact the two anchors themselves must then be axial: the numerator in the axiality condition \(P-u^{2j}Q=0\) has conjugate magnitude at most 256 and degree at most \(2D\), so the condition lifts. Both anchors are noncentral and have an old hit. Their coordinates are consequently algebraic integers with conjugates of magnitude at most three. Every label within these two anchors and the seven core sites is integral with conjugates of magnitude at most 36. For a free pin, use two true shared labels lifting the distinct matched residues. Its signed radius has numerator of magnitude at most 72 and denominator of magnitude at most four, over the compositum of the two anchor fields, of degree at most \(4D\). A difference from an anchored coordinate has numerator of magnitude at most 84 at every embedding. Its reduction could vanish only if the two coordinates were equal over the complex numbers. This contradicts the distinctness of the sites.

In the once-punctured octagon the 44 four-anchor subsets all have four new labels and none extends freely. In the four nonagon masks the numbers of four-anchor subsets are \(1,1,0,1\), all with full new palette and no free extension. The one mask with maximum anchored size three also admits no free extension of such a triple. [All final-pin checks](completions.py)

## Equality and the range of the result

Only the two displayed dodecagon masks attain five in the finite upper certificate, each in exactly one modular subset. Direct evaluation of all 66 squared distances in \(\mathbb Q(w)\) verifies both lifts. The squared length of multiplicity 14 divided by that of multiplicity 23 is \(2+\sqrt3\) and \(2-\sqrt3\) respectively, proving inequivalence even if the circle is unmarked. To test any additional site, prescribe its squared distances to the first three noncollinear circle sites. The eight existing labels give \(8^3\) ordered choices. Subtract the equations to recover \((P,Q)\) and test its distances to all twelve sites. No choice extends either set. [Exact lifts and maximality test](twelve.py)

For each other order with \(e_M>1\), exact examples use the seven consecutive vertices and a selection of short sums of roots of unity. The witness program checks all squared distances and the nonunit norm of every additional site in the cyclotomic field. For each host with \(e_M=1\), seven successive vertices give at most six chord lengths, and the centre adds at most one. A second implementation, using cyclic gap compositions and a full scan on modular anchor circles at independent small primes, reproduces every mask count and maximum at orders 12 through 32. [Exact attainment by host](witnesses.py) · [Independent replay](replay.py)

If eight sites lie on \(C\), a thirteenth site in the full set would require five off-circle sites. Taking the seven selected vertices with those five would give one of the two inclusion-maximal twelve-site sets, precluding the eighth circle site. If at least nine sites lie on \(C\) and a noncentral off-circle site occurs, the earlier nine-circular-site result gives the twelve-site bound. [Nine-circular-site theorem](../five-global/nine-on-a-circle.md)

The unrestricted classification at five distances is due to Shinohara. The present computation fixes a seven-point angular core and permits eight distances on the entire configuration. [Shinohara, *Uniqueness of maximum planar five-distance sets*](https://www.sciencedirect.com/science/article/pii/S0012365X07006498)

To reproduce the table, run Python on `regular7.py`, `completions.py`, `witnesses.py`, `twelve.py`, and `replay.py` from this directory. The sole nonstandard package is SymPy. The first checker gives a deliberately loose intermediate bound in the three lowest hosts until the final free-pin test is applied.
