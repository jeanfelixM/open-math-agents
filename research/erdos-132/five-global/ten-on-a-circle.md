# Eight distances and ten concyclic sites

**Theorem.** Let a finite planar set determine at most eight distinct positive distances. Suppose a circle contains at least ten of the sites and the set has a site off that circle other than its centre. Then the set has at most twelve sites. Exactly nine configurations attain twelve, up to similarity.

Consequently, any seventeen planar sites with ten on a circle determine at least two lengths each occurring on at most seventeen unordered pairs. If at most one length had such a multiplicity, nine different lengths would require at least \(1+8\cdot18=145>136\) pairs. If all the sites are on the circle or at its centre, each chord has multiplicity at most the number of circular sites, and the centre can increase only one multiplicity. There are at least eight chord lengths in this case, since a fixed circular site has at most two other sites at any one distance.

The preceding project result for order seventeen required eleven concyclic sites. An independent desk note treats configurations with eleven sites determining at most six lengths. The unrestricted seventeen-site case remains open in this analysis. [Earlier circle result and certificate](../new-finite/circle-and-pin.md) · [Problem desk, note 919791](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=919790)

## Angular alternatives

Choose any ten circular sites, normalize the circle to radius one and write \(T\) for their complex phases. Chord lengths identify a ratio with its inverse, so \(L=|T/T|\le17\). Let \(H\) be the stabilizer of \(T/T\), \(s=|H|\), and \(t=|TH|/s\). This stabilizer is finite and consists of all \(s\)-th roots of unity. Kneser's theorem gives \(L\ge(2t-1)s\), with \(ts\ge10\). For \(t\ge4\), the right side is at least \((2-1/t)10>17\). At \(t=3\) one needs \(s\ge4\), contradicting \(5s\le17\). At \(t=2\) one must have \(s=5\), and both cosets are full pentagons. At \(t=1\) the sites are contained in a regular \(M\)-gon with \(10\le M=s=L\le17\). This application of Kneser to chords follows Momihara and Shinohara. [Distance Sets on Circles](https://doi.org/10.4169/amer.math.monthly.124.3.241)

## Two full pentagons

If their union is a regular decagon, use the regular polygon case below. Otherwise, write \(\omega=\exp(2\pi i/5)\). There are seven different old squared lengths, two internal pentagon chords and five cross chords. The cross chords are distinct because equality of two distinct cosines would make the relative rotation an integer multiple of \(\pi/5\), the angles giving coincident pentagons or a regular decagon. An internal length can equal a cross length only for coincident pentagons.

Suppose a noncentral off-circle site \(p\) exists. Its ten distances to the core take at most eight values, so two core sites lie at equal distance from \(p\). Reflection in the line through \(p\) and the circle centre exchanges these two sites. Rotate that line to the real axis and put \(r=p\in\mathbb R\setminus\{0,1,-1\}\). There are two possibilities.

* If the two sites belong to one pentagon, orient the real axis through one of that pentagon's vertices. The two pentagons have phases \(\omega^j\) and \(z\omega^j\), where \(|z|=1\) and \(z^{10}\ne1\). There are eight distinct projections onto the axis, three from the first pentagon and five from the second. A cross-pentagon projection coincidence would give \(z\in\langle\omega\rangle\), and a repeated projection within the second pentagon would give \(z^{10}=1\).
* If the sites belong to different pentagons, the reflection exchanges the pentagons. They have phases \(z\omega^j\) and \(z^{-1}\omega^j\), where \(z^{20}\ne1\). Opposite reflected sites have the same projection, giving five distinct projections.

The following finite polynomial calculation proves that neither case admits such a pin. Its parameter \(z\) ranges over the complex numbers throughout the elimination, with the indicated excluded roots. This includes all possible real rotations.

Define \(V_{d,j}=z^2(z^d\omega^j+z^{-d}\omega^{-j})\) for \(0\le d\le2\). List the doubled projections times \(z^2\) as \(U_i\), and the seven old squared lengths times \(z^2\) as \(L_a\). For the first axis the projection list comprises \(V_{0,j}\) for \(0\le j\le2\) and \(V_{1,j}\) for \(0\le j<5\). For the second axis the list comprises just the five \(V_{1,j}\). In both cases the length list consists of \(2z^2-V_{0,j}\) for \(j=1,2\), together with \(2z^2-V_{d,j}\) for \(0\le j<5\), using \(d=1,2\) for the first and second axes respectively.

The squared distances from \(p\) at the distinct projections are distinct. At most one may fall outside the seven old lengths. Thus some pair \(i<j\) among the first three projections hits two different old labels \(a,b\), in order. Set \(D=U_i-U_j\), \(N=L_b-L_a\). Subtraction gives \(r=N/D\), and the first match requires

\[
F=z^2(N^2+D^2)-ND U_i-L_aD^2=0.
\]

There are \(3\cdot7\cdot6=126\) branches per axis. The certificate skips identities \(N=0,\pm D\), which force an excluded pin. All remaining \(F\) are nonzero. Its squarefree part over \(\mathbb Q(\omega)[z]\) lists all distinct candidate roots. Remove factors shared with \(z(z^e-1)ND(N-D)(N+D)\), for \(e=10\) or \(20\) as appropriate. For a further projection \(U_h\), a hit on some old label is equivalent to

\[
P_h=\prod_{c=1}^7\big[(L_c-L_a)D-N(U_i-U_h)\big]=0.
\]

For each remaining candidate polynomial \(G\), its roots yielding a hit lie in \(\gcd(G,P_h)\), and the complementary quotient lists its misses. Carry both through the remaining projections, discarding a branch at its second miss. The final count of branches with any root is zero in both axis cases. All operations use exact cyclotomic rational coefficients. [Polynomial elimination](pentagons.py)

A second implementation constructs the chord polynomials directly from all 45 pairs of phases. It enumerates the choice of a possibly missing projection, then fixes the first two hits amongst the others. After removing excluded roots in characteristic zero, it takes the remaining first-equation polynomial monic and reduces modulo a prime. All additional matching products have integral coefficients at the chosen prime. A hypothetical common root would give a nonconstant monic common divisor whose coefficients are integral at that prime: they are symmetric polynomials in a subset of the roots of a monic integral polynomial, and the localized ring of integers is integrally closed. The monic divisor survives reduction and divides each matching product by monic division. A constant modular gcd therefore excludes the branch over the complex numbers. All 336 and 210 branches close, including 296 and 180 modular gcd exclusions. The same replay separately scans every modular pin radius on regular polygons of orders 10 through 17 and recovers the six rows of the dodecagon table below. [Second implementation](replay.py)

## Regular polygon

Since \(20>M\), any ten vertices realize every polygon chord, hence all \(\lfloor M/2\rfloor\) old lengths. The pin must be equidistant from two selected vertices and therefore lie on a polygon reflection axis. At least \(10-2(8-\lfloor M/2\rfloor)\) of its distances to the ten vertices must be old, counting sites, because each new length can appear at most twice. The earlier finite-field upper certificate, on the complete polygon and maximized over both parities of the axes, gives the following lower requirement and upper bound. [Certificate and reduction proof](../new-finite/circle-and-pin.md#the-finite-certificate) · [Modular computation](../new-finite/cyclotomic_check.py)

| \(M\) | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Old hits required | 4 | 4 | 6 | 6 | 8 | 8 | 10 | 10 |
| Upper bound on complete polygon | 3 | 2 | 6 | 2 | 3 | 4 | 3 | 2 |

It remains to consider ten vertices of a regular dodecagon. With \(u=\exp(\pi i/12)\), its vertices are \(u^{2j}\). Up to dihedral symmetry the two holes are \(1,u^{2h}\), \(1\le h\le6\). A possible noncentral off-circle pin has form \(r u^a\), \(r\in\mathbb R\setminus\{0,1,-1\}\), \(0\le a<12\). At least six old hits on the polygon mean at least three distinct projections hit old labels. Enumerate the ratio \(r=(b-a')/(x-y)\) from two distinct unscaled doubled projections \(x,y\) and two distinct old squared lengths \(a',b\). Test all twelve distances exactly in \(\mathbb Q(u)\). Even axes give zero allowable signed radii, and odd axes give precisely \(\pm A,\pm B,\pm C\), with

\[
A=2\cos(\pi/12),\qquad B=\sqrt2,\qquad C=2\cos(5\pi/12).
\]

Remove the two holes and retain a pin only if it introduces at most two labels. The centre introduces none. The complete surviving list is:

| Hole separation \(h\) | Off-circle noncentral pins |
|---:|---|
| 1 | \(r u\), \(r\in\{-A,-B,-C\}\) |
| 3 | \(r u^3\), \(r\in\{-A,-B,C\}\) |
| 5 | \(r u^5\), \(r\in\{-A,B,-C\}\) |
| 2, 4, 6 | none |

Testing pairs of distinct noncentral candidates against their combined labels and their mutual distance excludes all pairs. The centre works with every single candidate. To see the effect of possible other sites **on** the circle, eleven circular sites and one off-circle noncentral pin already exceed eight lengths by the earlier eleven-site certificate, whose hypothesis uses only the palette bound. Thus every set in the extremal list has exactly the ten chosen circular sites. The ten-point circle of a twelve-point set is unique, since two distinct circles have at most two common sites. A similarity therefore preserves its missing-vertex separation, and the symmetry fixing the two holes as an unordered pair fixes the axis of the listed pins pointwise. This proves that the nine configurations are pairwise distinct up to similarity. [Exact dodecagon calculation](dodecagon.py) · [Eleven-site exclusion](../new-finite/circle-and-pin.md#the-finite-certificate)

For an example, take \(h=1\) and \(r=-C\). The extra noncentral site is \((-1/2,\sqrt3/2-1)\). The squared lengths \(1,2-\sqrt3,2,3,2+\sqrt3,4,5-2\sqrt3,4-2\sqrt3\) have multiplicities \(20,12,10,8,8,4,2,2\) on the twelve sites. The multiplicities sum to \(66\).

## Boundary of the reduction

With just nine circular sites, Kneser's inequality permits trivial stabilizer and \(|T/T|=17\). For example the nine phases \(1,v,\ldots,v^8\) for a nontorsion unit complex number \(v\) have exactly eight chord lengths. This gives continuously many circular shapes outside a single bounded-order regular polygon and the two-pentagon classification used here. The example alone gives no seventeen-site counterexample.
