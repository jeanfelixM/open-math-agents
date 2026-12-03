# Eight-distance sets containing an affine three-by-three grid

Let \(G=\{iu+jv:0\le i,j\le2\}\) for linearly independent planar vectors \(u,v\). Write \(A=u\cdot u\), \(B=u\cdot v\), \(C=v\cdot v\). The grid has **irrational shape** when \(A,B,C\) are not all rational multiples of one number.

**Theorem.** An irrational-shape grid with at most eight distances has exactly eight. It is either a rectangle of irrational squared aspect ratio or a rhombus of irrational angle cosine. Every point outside its nine sites introduces a ninth distance. These two families constitute the complete list of planar sets with at most eight distances containing an irrational-shape affine three-by-three grid, up to similarity.

**Application to Erdős #132.** Any seventeen-site planar set containing an affine three-by-three grid has at least two distinct positive distances that each occur on at most seventeen unordered pairs. This also covers grids with rational shape. [Problem statement](https://www.erdosproblems.com/132)

## Which grids have eight distances?

The possible squared lengths have the form \(d^2A+2deB+e^2C\) for \(-2\le d,e\le2\), with \((d,e)\ne(0,0)\). Let \(V\) be the set of twelve different coefficient triples \((d^2,2de,e^2)\). With \(A,B,C\) rationally independent, the grid already determines twelve distances. If their rational span has dimension two, all collisions \(v,w\in V\) have \(v-w\) in the same one-dimensional rational subspace. The following finite count determines all possible shapes in this case.

For each unordered pair of distinct triples, take the primitive integer vector \(r\) on their difference line, choosing the sign with first nonzero coordinate positive. There are 48 choices. For each such \(r\), count distinct cross products \(v\times r\) as \(v\) runs through \(V\). Two products agree precisely when the original triples differ by a multiple of \(r\).

| Number of surviving labels | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|
| Number of primitive directions | 2 | 4 | 4 | 38 |

The two directions giving eight are \((0,1,0)\) and \((1,0,-1)\). They say \(B=0\) or \(A=C\), respectively. Rational rank two now says \(C/A\) is irrational in the first case, or \(B/A\) is irrational in the second.

## Why an exterior point introduces a new distance

Suppose there is a rational-linear functional \(\phi\) on the rational span of \(A,B,C\) satisfying
\[
  \phi(A)=\phi(C)=1,\qquad \phi(B)=0.
\]
Both irrational families above satisfy this condition, since their unique rational relation respects these assignments. Fully rationally independent Gram coefficients also admit this functional, so the argument proves inclusion-maximality for their twelve-distance palette.

Suppose a point \(p\) distinct from every grid site has only old squared distances to the grid. Applying \(\phi\) to each of those distances gives an integer in
\[
 T=\{d^2+e^2:-2\le d,e\le2,\ (d,e)\ne(0,0)\}
   =\{1,2,4,5,8\}.
\]
None is divisible by three. Yet \(\|p-iu-jv\|^2-\|iu+jv\|^2\) is affine in \(i,j\). Its three anchor values at \((0,0),(1,0),(0,1)\) belong to the domain of \(\phi\). Applying \(\phi\) gives the nine squared-label images
\[
    i^2+j^2+si+tj+c,\qquad 0\le i,j\le2,
\]
where \(s,t,c\) are integers by the same three anchor values. Modulo three, completing the squares translates both variables and adds a constant. The sum of two squares attains every residue modulo three, using \(0^2+0^2,1^2+0^2,1^2+1^2\). Thus at least one of the nine integers is divisible by three, a contradiction. This argument applies to every real location of the proposed exterior point.

## Seventeen sites and rational shape

Every affine three-by-three grid has at least five distinct distances. To check the only additional case needed for this assertion, if two nonparallel collision directions \(r,s\) occur, the Gram triple is proportional to \(r\times s\). Enumerate these pairs among the 48 directions above, normalize the cross products to primitive vectors, and keep the positive-definite triples \(A>0,\ AC>B^2\). There are 173. Their label counts are as follows.

| Number of labels | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Number of primitive Gram triples | 3 | 2 | 16 | 24 | 36 | 92 |

The minimum occurs just for \((A,B,C)=(1,0,1),(2,1,2),(2,-1,2)\) up to scale. Zero or one collision direction leaves at least eight labels by the first count.

Suppose now that seventeen distinct sites contain the grid and have at most one distance occurring on at most seventeen pairs. The planar diameter graph has at most seventeen edges, so the diameter is such a distance. Each further distance requires at least eighteen pairs. Since \(1+8\cdot18>\binom{17}{2}\), the set has at most eight distinct distances. The five-collinear theorem allows us to assume at most four sites per line. The irrational case proved above precludes even a tenth site. [Five-collinear theorem](../five-result/seventeen.md)

In the rational case, scale so that \(A,B,C\) are rational. The grid supplies nine sites and at least five rational squared labels. Nine-site field inheritance over \(\mathbb Q\) makes every squared distance in the set rational. The theorem on commensurable squared distances now gives two distances each occurring on at most seventeen pairs. [Nine-site field inheritance](nine-slices.md) · [Seventeen sites with commensurable squared distances](../seven-global/ramification.md)

## Complete residue transversals in a planar lattice

Fix a prime \(p\), let \(W=\operatorname{span}_{\mathbb Q}\{A,2B,C\}\), and write \(\mathbb Z_{(p)}\) for the rational numbers with denominator coprime to \(p\). Suppose there is a rational-linear map \(\phi:W\to\mathbb Q\) such that the three coefficients of
\[
    q(x,y)=\phi(A)x^2+\phi(2B)xy+\phi(C)y^2
\]
belong to \(\mathbb Z_{(p)}\). Suppose the reduced form \(\bar q\) on \(\mathbb F_p^2\) vanishes only at the origin and its polar bilinear form is nondegenerate. Let \(S\subset\mathbb Z^2\) contain exactly one representative of each of the \(p^2\) residue pairs. Then the sites \(\{iu+jv:(i,j)\in S\}\) are inclusion-maximal for their own distance set. The representatives can be arbitrarily far apart.

Indeed, all old squared labels map to units of \(\mathbb Z_{(p)}\), since distinct representatives have nonzero difference modulo \(p\). If an exterior point had only old labels, subtract the squared norm of each site from its squared distance to this point. The result is a real affine function on \(S\). Choose the representatives of \((0,0),(1,0),(0,1)\) modulo \(p\). Their augmented coordinate matrix, with final column one, has determinant a unit of \(\mathbb Z_{(p)}\). Its inverse first expresses the three affine coefficients as rational combinations of elements of \(W\). Applying \(\phi\), the same inverse shows their images are in \(\mathbb Z_{(p)}\). Hence the squared labels from the new point would project modulo \(p\) to the values of \(\bar q+\ell+c\) on all of \(\mathbb F_p^2\), for a linear functional \(\ell\) and a constant \(c\).

Nondegeneracy of the polar form gives \(\ell(z)=\bar q(z+w)-\bar q(z)-\bar q(w)\) for some \(w\). The image of \(\bar q\) is the entire field. For odd \(p\), diagonalize it as \(a x^2+b y^2\), \(ab\ne0\). For any target \(t\), the two sets \(a\{x^2\}\) and \(t-b\{y^2\}\) both have \((p+1)/2\) elements and so intersect. For \(p=2\), zero is represented at zero and one is represented at every nonzero vector by anisotropy. Thus the image of \(\bar q+\ell+c\) contains zero, contradicting the unit condition.

For ordinary square-lattice squared distances \(x^2+y^2\), any prime \(p\equiv3\pmod4\) works because \(-1\) is nonsquare. The triangular-lattice form \(x^2+xy+y^2\) works at \(p=2\). For integral metrics these particular maximality conclusions also follow from the modular distance bound of Blokhuis and its generalization by Nozaki. In dimension two with \(s=p-1\) nonzero residues, the bound is \(\binom{p+1}{2}+\binom{p}{2}=p^2\). Here the rational-linear argument also covers metrics whose irrational Gram data admit a specialization and arbitrary real locations of an additional point. [Nozaki, *Bounds for sets with few distances distinct modulo a prime ideal*](https://alco.centre-mersenne.org/articles/10.5802/alco.272/)

For every odd prime \(p\), both irrational families in the first theorem admit such a specialization. For rectangles choose \(q=x^2-\nu y^2\), with \(\nu\) a nonsquare modulo \(p\). For rhombi choose \(q=x^2+2bxy+y^2\) with \(b^2-1\) nonsquare. Such \(b\) exist because \((b-z)(b+z)=1\) has \(p-1\) solutions \((b,z)\), including exactly two with \(z=0\). Thus \((p-1)/2\) values of \(b\) have \(b^2-1\) nonsquare. These assignments respect the rational relation \(B=0\) or \(A=C\), respectively. Irrational rhombi also admit the specialization \(x^2+xy+y^2\) at \(p=2\).

## Replay

Lean 4.33.1 checked the modular obstruction with arbitrary real affine coefficients and its transport under a rational-linear functional. The two theorems use only the standard axioms of Mathlib. [Lean certificate](Grid.lean)

From this manuscript's directory run `python -B affine-grid.py`. The checker reconstructs both tables from integer differences. It independently tests the extension conclusion by interpolating all \(8^3\) choices of three squared-label coefficient pairs, in the bases \((A,C)\) for rectangles and \((A,2B)\) for rhombi. Both searches return zero possible arrays. Allowing the extra symbol zero returns exactly the nine arrays realized by the original grid sites in each family. It also checks all anisotropic binary forms over \(\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7\) and every linear term. [Exact checker](affine-grid.py)
