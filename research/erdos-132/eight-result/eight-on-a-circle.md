# Eight distances and eight points on a circle

**Theorem.** Suppose a finite planar set \(X\) determines at most eight distinct positive distances. Suppose a circle contains at least eight sites of \(X\) and there is a site of \(X\) off that circle other than its centre. Then \(|X|\le14\). Up to similarity, exactly **one** configuration attains fourteen: the \(4\times4\) square grid with two adjacent corners deleted. Exactly **three** configurations have thirteen sites, and each extends to the fourteen-site grid. The assertion includes points inside the circle as well as outside it.

![Fourteen lattice sites. Eight highlighted sites lie on the drawn circle.](fourteen.png)

In the ordinary unit grid the eight squared distances and their respective unordered pair counts are

| Squared distance | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pairs | 20 | 16 | 12 | 20 | 6 | 5 | 8 | 4 |

These counts total \(\binom{14}{2}=91\). Five of the eight labels are rare at order fourteen. The integer-coordinate example in the Lean certificate is a rotated copy scaled by \(\sqrt2\), so its squared labels are twice those in the table. Lean 4.33.1 verified all 91 pairs, eight sites of squared radius five, and a noncentral site off the circle. The spectrum theorem uses no axioms. The upper bound and uniqueness are proved by the geometric reduction and exact algebraic certificates below. [Lean witness](Fourteen.lean) · [Grid drawing and direct count](figure.py)

## Proof

Nine or more sites on the given circle already give at most twelve sites when a noncentral site lies off it. We may therefore take exactly eight circular sites. Normalize them to unit complex numbers. Each chord identifies a directed phase ratio with its inverse, so those eight points have at most seventeen distinct ratios, including one. [Nine-concyclic theorem](../five-global/nine-on-a-circle.md)

Regard their angles as seven unknowns after rotation. All equal directed differences impose integer linear congruences. Their solution sets have at most one free real parameter by the planar difference-set bound. Isolated solutions lie on cyclic groups of order at most 128 by an incidence determinant bound. Every one-dimensional segment of fixed equality pattern contains a rational angular sample of order at most 128 as well. Two enumerations using different branching rules and different primes agree on the 1,543 sampled affine classes. Restoring unit multiples of angle coordinates gives **nineteen** families and the isolated cases on polygons of order at most **twenty**. Thus arbitrary real angles are included. [Inverse theorem, proof and reproducible catalogue](../eight-inverse/classification.md)

For each resulting core, an off-circle point has to fit the same allowance of eight lengths. A chord already used on the circle is called an old length. A new length from a noncentral point can reach at most two sites on the unit circle. Hence if there are \(k\) old lengths the point must reach at least \(8-2(8-k)\) sites at old lengths. Three such sites determine the point by subtracting squared distance equations. The cases where fewer old lengths suffice need a separate argument, as described in the finite-host and square-family proofs.

| Angular case | Bound or classification with exactly eight sites on the circle |
|---|---|
| Finite regular hosts of orders 8 through 32 | At most 12 sites. Ten octagonal cases and two dodecagonal cases attain twelve within this class of hosts. This covers the isolated cores and the small-order specializations in subsequent rows. [Upper bound](../eight-regular/regular-hosts.md) · [Equality coordinates](../eight-equality/finite-hosts.md) |
| Six families of powers of one rotation | For a step of order greater than sixteen or infinite, only the consecutive progression at order eighteen permits a noncentral off-circle site. It gives three nine-site configurations up to similarity. [Recurrence proof](../eight-families/progressions.md) |
| Three families containing successive antipodal pairs | The four-pair family has at most two noncentral additional sites outside the small hosts, with two real values of the absolute cosine parameter. The other cores admit none. [Exact elimination](../eight-antipodal/pins.md) |
| Four families with equilateral-triangle angles, and three with square angles | Only the union of two rotated squares can reach 13 or 14. For it, 1,512 assignments of known lengths reduce to 92 irreducible parameter factors. Exactly eight permit more than two compatible additional sites. All eight describe the same circular core up to similarity. [Polynomial proof](../eight-regular/triangles-squares.md) |
| Three families from two rotated pentagons | Outside the decagon specializations no noncentral off-circle point is possible. [Proof and verifier](../eight-inverse/pentagon-pins.md) |

In the surviving case, before similarity, the circle sites are \((\pm2,\pm1)\) and \((\pm1,\pm2)\), with independent signs. Direct rational trilateration leaves the centre and the twelve axis sites of radii one, three and five as individual candidates. Exactly four six-site additions meet the common eight-distance allowance. Each consists of \((\pm1,0),(0,\pm1)\), one site \((\pm3,0)\), and one site \((0,\pm3)\). Reflections identify the four choices. This is the grid in the theorem. The twenty five-site additions form three symmetry classes, each contained in one of these six-site additions. For thirteen sites the circle with eight sites is unique, since two distinct circles have at most two common sites and \(8+8-2>13\). [Exact compatible subsets](../eight-regular/fourteen.py)

## Consequence for Erdős #132

Call a positive distance rare if at most \(n\) unordered pairs realize it. If seventeen sites have nine or more different lengths but at most one is rare, their pairs number at least \(1+8\cdot18=145\), exceeding the available 136. A counterexample must therefore have at most eight lengths. With eight sites on a circle the theorem rules it out if a noncentral site is off the circle. Otherwise at least sixteen sites lie on the circle. A chord length has degree at most two at each circular site and hence at most one unordered edge per circular site on average. The centre can increase the count of just one length. From a single circular site there are at least eight distinct chord lengths, so several are rare.

Thus a remaining seventeen-point counterexample must have **at most seven sites on each circle** and, by the earlier result, **at most four per line**. The unrestricted seventeen-point assertion remains open. The angular inverse problem for seven sites also has a finite reduction, but its noncentral extensions have not been exhausted here. [Five-collinear classification](../five-result/seventeen.md) · [Seven-site angular catalogue](../eight-inverse/seven-classification.md) · [Erdős #132](https://www.erdosproblems.com/132)
