# All rigid six-site circular cores with seven or eight chords

Six distinct sites on a circle are **angularly rigid** if, after fixing one phase, the real linear system preserving every equality of their directed angular differences has zero-dimensional kernel. In a planar extension with at most eight distances, let \(N\) count sites outside this circle other than its centre. Sites elsewhere on the circumference do not count toward \(N\).

**Classification.** There are 58 rigid seven-chord cores and 90 rigid eight-chord cores up to translation of the angular coordinates and an automorphism of their finite cyclic group. All 90 eight-chord cores force \(N=0\). Among the seven-chord cores, 56 force \(N=0\). Each of the remaining two has exactly one possible noncentral off-circle site. On their unit circles put \(\zeta=e^{2\pi i/18}\).

| Exponents of the six sites | Unique noncentral off-circle site | Can this site and the centre both occur? |
|---|---|---|
| \(0,1,2,3,6,15\) | \(1+\zeta^3\) | Yes |
| \(0,1,2,4,8,16\) | \(\zeta+\zeta^5\) | No |

Every seven-chord core permits the centre alone as an addition. Among the 90 rigid eight-chord cores, exactly 25 permit the centre: the radius must already be an old chord. Hence the largest eight-distance set with precisely the six given rigid sites on their circle has eight sites in the first displayed class and at most seven in every other class.

## Why orders through 32 suffice

Normalize one angle to zero and lift the other five to real numbers modulo one. A directed-difference equality gives a row which is the difference of two reduced oriented edge-incidence rows, with an integer right-hand side. Choose five independent rows for a rigid core. Expanding their determinant by multilinearity gives \(2^5=32\) terms, each zero or \(\pm1\), by total unimodularity of an oriented graph incidence matrix. The determinant is nonzero and has magnitude at most 32. Cramer's rule puts all angles in the cyclic subgroup of that order. The minimal order \(m\) of the normalized phases therefore satisfies \(m\le32\). The same expansion bounds an \(r\)-row minor by \(2^r\); rank computation modulo 1009 in the verifier gives the exact rational rank.

For \(6\le m\le32\), choose five positive residues to accompany zero and retain sets whose residues together with \(m\) have gcd one. Enumerate their chord classes by least unsigned residue difference. Quotient by translation and common multiplication by a unit modulo \(m\). Translation is rotation; the unit action is an automorphism of the cyclotomic field, commutes with complex conjugation and preserves the extension problem because every eligible noncentral pin is in that same field. In the tangent calculation one representative incidence vector per directed difference suffices: setting all others equal to it generates every row. [Angular definition and difference models](../seven-next/six-angles.md)

## Counting exterior points

The split-prime argument for circular grids applies to arbitrary six-site subsets of a cyclic group. At a prime \(p\equiv1\bmod m\), a primitive \(m\)th root retains full order, so all host chords remain distinguishable. A noncentral pin sees at least four old hits (all six if there are eight old chords). Three such hits determine its coordinate and conjugate over the cyclotomic field, with determinant a unit at the prime. Distinct noncentral pins in the same eight-distance set have distinct reductions: except at the single possible fresh residue, at least four hits are unambiguously old. A reduced pin with four old hits cannot be central, and if it is circular it lifts to the very same circular site. The details, including these last two assertions, are independent of the anchor layout. [Split-prime lemma](row2-short.md)

For seven old chords, partition the sites into three disjoint pairs. Every four old hits contain both anchors of at least one pair. For eight chords, one fixed pair suffices. Assign its two old labels and intersect the corresponding two reduced circles, retaining every root in the split residue field. For each reduced pin compute its six squared labels. To impose the common palette also examine the squared labels between every pair of candidate pins. For each possible eighth label form a graph on the positions compatible with that label, joining a pair precisely when their mutual squared distance is allowed. A compatible family is a clique. The checker enumerates maximum cliques by exhaustive include/exclude recursion. A candidate eighth label suffices if it is used either against the anchors or on some pair of pins; the all-old case is tested separately.

| Old chords | Tangent dimension | Orbits with upper bound 0 | With bound 1 | With bound 2 |
|---:|---:|---:|---:|---:|
| 7 | 0 | 56 | 2 | 0 |
| 7 | 1 | 303 | 27 | 1 |
| 7 | 2 | 120 | 36 | 8 |
| 8 | 0 | 90 | 0 | 0 |
| 8 | 1 | 607 | 1 | 0 |
| 8 | 2 | 364 | 1 | 0 |

This covers all 1,616 eligible primitive cyclic classes through order 32, including the flexible ones. For each of the two rigid exceptions the finite-field candidate set consists of one position whose distances already require a fresh residue. Thus its four or more old labels are unambiguous in every putative lift, even in different extensions. They determine the unique true position. The displayed coordinates realize both exceptions: the checker evaluates every squared difference in \(\mathbb Z[t]/(t^6-t^3+1)\), with \(t=\zeta\). Adding the centre leaves eight squared lengths in the first case and raises the count to nine in the second.

From this manuscript's directory run `python -B rigid-six.py` using standard Python. The program regenerates the orbits, all ranks and both exact witnesses. It independently repeats the pin search for each orbit maximizing its table row using three assigned anchor labels and linear trilateration in place of two-circle intersection. [Checker](rigid-six.py)
