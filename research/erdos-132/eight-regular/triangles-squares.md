# Eight sites drawn from rotating triangles and squares

The seven angular families in this note have the following form. Fix a primitive \(d\)-th root of unity \(\omega\), a variable unit complex number \(z\), and put a site at \(z^a\omega^b\) for each row entry \((a,b)\) of the indicated template. A compact list gives the allowed residues \(b\) for each successive exponent \(a=0,1,\ldots\). The last column counts distinct old squared chord lengths for a parameter with no specialized coincidence.

| Family | \(d\) | Residue sets, in order of exponent | Old lengths |
|---:|---:|---|---:|
| 0 | 3 | 012, 012, 01 | 7 |
| 1 | 3 | 012, 01, 012 | 7 |
| 2 | 3 | 0, 012, 012, 0 | 8 |
| 3 | 3 | 0, 012, 012, 1 | 8 |
| 4 | 4 | 0123, 0123 | 6 |
| 5 | 4 | 02, 0123, 02 | 8 |
| 6 | 4 | 02, 0123, 13 | 8 |

These are the triangle and square branches of the separate angular classification. The calculation below is uniform in the rotation and uses complex algebraic elimination. [Angular templates](../eight-inverse/templates.py) · [Executable elimination](families.py)

**Result.** With at most eight distances and exactly eight sites on the given circle, the seven families allow at most fourteen sites. Up to similarity, only the \(4\times4\) square lattice with two adjacent corners deleted attains fourteen, and exactly three thirteen-site sets occur. The following counts are for parameters outside the finite hosts of order at most 32, which allow at most twelve sites when a noncentral off-circle site is present.

| Family | Surviving irreducible factors for a noncentral off-circle site | Simultaneously compatible additional sites, counting the centre |
|---:|---|---:|
| 0, 2, 3, 5, 6 | none | at most 1 |
| 1 | six quadratic and six cubic factors, each giving one noncentral candidate | at most 1 |
| 4 | 92 factors, eight linear factors permitting six additional sites | at most 6 on these eight factors, at most 2 otherwise |

For family 1 the residue-field computations give the tuple (factor degree, noncentral candidates, jointly compatible additional sites) equal to \((2,1,1)\) six times and \((3,1,1)\) six times. For family 4 exactly eight tuples have the value \((1,12,6)\) and the other 84 have final entry one or two. In particular these eight linear parameters are the only ones that can support either five or six additional sites.

## Three anchored distances

Let \(w=\max a\), \(K=\mathbb Q(\omega)\), \(Z=z^w\). Put \(P_i=Z v_i\), \(Q_i=Z v_i^{-1}\), where \(v_i=z^{a_i}\omega^{b_i}\), and let \(L\) be the set of old squared chord lengths times \(Z\). These are polynomials in \(K[z]\). If two formally distinct old lengths coincide, equality of a ratio or its inverse forces \(z^j\in\langle\omega\rangle\) for some \(1\le |j|\le2w\). All the sites then lie on a regular polygon of order at most \(2dw\le18\). The finite regular-host result covers these cases and every parameter with \(z^l=1\) for some \(l\le32\) divisible by \(d\). [Finite regular hosts](regular-hosts.md)

Assume the eight sites are distinct and \(k=|L|\). Each of the at most \(8-k\) new lengths from a noncentral off-circle pin reaches at most two sites, so at least \(2k-8\) sites are at old lengths. Three of the first \(11-(2k-8)\) indexed sites therefore have old hits. Choose these three sites \(i,j,h\) and any ordered triple \(a,b,c\in L\) of old hits, allowing repeated lengths. To reduce the list one may use actual symmetries preserving the template at the fixed value of \(z\). The program explicitly checks the site permutations of rotations \(v\mapsto\omega^t v\) and reflections \(v\mapsto z^w\omega^t\bar v\). It takes one triple per represented orbit and restores the entire orbit of each surviving pin.

Write the pin in coordinates \((p,\bar p)=(x/D,y/D)\). Subtraction of its three squared-distance equations yields the polynomial formulas

\[
\begin{split}
A&=Q_i-Q_j,\quad B=P_i-P_j,\quad C=Q_i-Q_h,\quad E=P_i-P_h,\\
D&=AE-BC,\qquad x=(b-a)E-(c-a)B,\qquad y=A(c-a)-C(b-a).
\end{split}
\]

For three distinct points on a real circle this determinant is nonzero. The initial equation and the scaled pin distances to all sites are

\[
 F=Z(xy+D^2)-D(xQ_i+yP_i+aD)=0,\qquad
 V_t=aD+x(Q_i-Q_t)+y(P_i-P_t).
\]

Here \(V_t/(ZD)\) is the true squared distance when \(F=0\), and the old distances have scaled representatives \(DL\). Discard identically central pins and identically circular pins.

## Palette elimination

Write \(e=8-k\). From the \(V_t\) take the formally distinct entries not identically in \(DL\). For each \(e+1\) of these entries, at least one must match an old label, or two must coincide. This is equivalent to the vanishing of the product of all their individual differences with old labels and all their pairwise differences. Requiring all these products to vanish is sufficient as well as necessary for the pin-to-core palette bound.

Take the squarefree part of \(F\) and remove factors forcing \(zDxy(xy-D^2)=0\), together with the finite regular-host roots already handled. When \(F\) is identically zero the factors of the first nontrivial palette product supply the finite starting list. The code checks that such a product exists in every retained branch. Repeated monic polynomial gcds with the palette products give all remaining possible parameters. The program performs this arithmetic over the field \(K\).

For each remaining monic irreducible factor \(q\), conjugate its coefficients in \(K\) and reverse them. If this reciprocal is not proportional to \(q\), none of its roots lies on the unit circle. Otherwise work in the exact field \(K[z]/q\). Collect distinct coordinate pairs there from all anchored triples and restored symmetries. Each complex root specifies an injective embedding of this residue field fixing the coefficient field. Thus the list bounds the number of real pins simultaneously available at that parameter. Adding the centre, enumerate subsets of these pairs and check every core and mutual squared distance in the same field. Discarding nonunit complex roots at this last step is unnecessary for the upper bound.

## Equality for the two-square family

The two squares give 7 anchor-triple representatives, hence \(7\cdot6^3=1512\) assignments. After elimination 92 irreducible conjugate-reciprocal factors remain. Eight linear factors allow six compatible additional sites, and the other 84 factors allow at most two. This yields a fourteen-site bound for this branch. It is attained at exactly **one similarity class**.

The extremizer is a \(4\times4\) square lattice with two adjacent corners deleted. Its eight noncorner boundary sites form the two squares on one circle. To see convenient coordinates, take the integer core \((\pm2,\pm1),(\pm1,\pm2)\) with independent signs, and add \((\pm1,0),(0,\pm1),(3,0),(0,3)\). The similarity \((x,y)\mapsto((x+y+3)/2,(x-y+3)/2)\) gives the lattice description. The squared lengths before rescaling are precisely \(2,4,8,10,16,18,20,26\). Normalizing the core as \(\mu_4\cup z\mu_4\), it has eight distinct presentations \(z\in\mu_4\{(4+3i)/5,(4-3i)/5\}\), by interchanging the squares and choosing their initial vertices. All eight values attain six additional sites, which accounts for every linear factor attaining the bound.

It remains to distinguish completions of this single core. Every noncentral pin hits at least four of its vertices at old squared distances. Subtracting three old-distance equations directly in rational Cartesian coordinates gives thirteen possible added sites including the centre: the twelve noncentral possibilities lie on the two coordinate axes at distances \(1,3,5\) from the origin. Among their six-site selections precisely four work. All retain \((\pm1,0),(0,\pm1)\) and add \((3s,0),(0,3t)\) for \(s,t\in\{-1,1\}\). The four sign choices are equivalent by reflections of the core. [Exact rational enumeration](fourteen.py)

The same calculation finds twenty compatible five-site selections on this core. They make three orbits under the eight symmetries of the core. Each lies inside a six-site selection. Consequently every thirteen-site set in the two-square branch is obtained by deleting one of the six added sites from a fourteen-site extremizer. For a thirteen-point set the eight-site circle is unique because two distinct circles can meet in at most two sites, so these orbits are also distinct up to similarity.
