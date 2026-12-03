# Eleven points and ten distances on an irrational affine grid

Let \(G=\{iu+jv:0\le i,j\le2\}\) for two independent vectors in the real plane. Its shape is irrational if the three numbers \(u\cdot u,u\cdot v,v\cdot v\) are not all rational multiples of one number.

**Theorem.** A planar set with at most ten distinct positive distances that contains an irrational-shape \(G\) has at most eleven points. Equality occurs precisely in the following family, up to similarity, interchanging the grid directions and reversing either grid index. Normalize \(|u|=1\), take \(u\cdot v=1/2\) and \(|v|^2=t\) for any irrational \(t>1/4\). Add the two points \(-u+2v\) and \(3u\). Each introduces the same squared length \(9\). The squared distance between them is \(8+4t\), already realized by \(2u+2v\).

![Nine dark grid points and two orange extension points, with the two segments of length three.](eleven-grid.png)

The drawing uses \(t=\sqrt2\). The theorem allows arbitrary real positions for every added point. [Figure source](eleven-grid-figure.py)

## All extensions under the ten-distance bound

Write \(q(i,j)=|iu+jv|^2\). The irrational grids with at most ten distances reduce to the following four forms. The parameter \(t\) is irrational and the form is positive definite.

| \(q(i,j)\) after scaling and grid symmetries | Distances on the nine sites | Possible individual exterior sites in grid coordinates | Maximum simultaneous sites, including the grid |
|---|---:|---|---:|
| \(i^2+t j^2\) | 8 | \((-1,1),(3,1),(1,-1),(1,3)\) | 10 |
| \(i^2+2tij+j^2\) | 8 | None | 9 |
| \(i^2+ij+t j^2\) | 9 | \((-1,2),(3,0)\) | 11 |
| \(2i^2+ij+t j^2\) | 10 | None | 9 |

For the rectangle, each horizontal extension adds squared labels \(9,9+t\) and each vertical one adds \(9t,1+9t\). Mixing orientations introduces four labels because \(t\) is irrational. Adding both horizontal sites also gives \(16\), and both vertical sites give \(16t\). For the rhombus any exterior site adds at least three new distances, and this is sharp at \((-1,1)\). These conclusions distinguish the two eight-distance families even before the number of sites reaches eleven. The first new distance for an arbitrary real exterior site in either family also has a [Lean proof](RealGrid.lean).

## Why the four families suffice

The grid has twelve formal squared-displacement triples \((i^2,2ij,j^2)\). Rational rank three for its Gram coefficients preserves all twelve. At rank two, let \(r\) be their primitive integer relation. Distinct formal labels can coincide only if their difference is a multiple of \(r\). The 48 possible difference directions give eight old labels in two cases, nine in four cases, ten in four cases and eleven in the other 38. The nine-label directions are \((0,2,\pm1),(1,\pm2,0)\), and the ten-label directions are \((0,4,\pm1),(1,\pm4,0)\). Swapping the two indices and reversing one index gives the last two forms in the table. The other two cases give the rectangle and the rhombus. [Gram coefficient count](affine-grid.md)

Every circle contains at most four of these grid sites. Indeed, five sites on one circle give five integer index pairs with no three collinear. Their five evaluation functionals on the six-dimensional space of polynomials of degree at most two are linearly independent. For each point, pair the other four up and multiply the two equations of the joining lines. The product vanishes at those four and is nonzero at the chosen point. The conic through all five is consequently unique up to scale and has an equation with rational coefficients. A Euclidean circle in grid coordinates has quadratic part \(q\), contradicting its irrational shape.

## Exhaustive test of exterior points

Call a squared distance *old* if the grid already realizes it. For any proposed point \(p\), write \(a=p\cdot u,\ b=p\cdot v,\ c=p\cdot p\). Its nine squared distances are
\[
        s_{ij}=q(i,j)-2ia-2jb+c .
\]
There are at most two new labels. Their two circles about \(p\) cover at most eight grid points, so at least one old label is seen. If the old hits include three noncollinear sites, prescribe their ordered old labels. Subtraction of \(q\) determines the affine part on the entire grid by interpolation. Otherwise at most three hits are old, since a line contains at most three grid sites. At least six sites then have one of at most two new labels, and some three share a circle about \(p\). These three are noncollinear. Setting their common value temporarily to zero determines all nine values up to one additive constant. One true old hit fixes that constant. The same two tests suffice when the budget leaves only one or zero new labels.

In each test the values obtained are \(r+s t\) with \(r,s\) rational. Equality is equality of these ordered rational pairs for every irrational \(t\). Keep the patterns within the ten-label budget. Write \(A=u\cdot u,\ B=u\cdot v,\ C=v\cdot v\). The remaining Euclidean condition is
\[
        (AC-B^2)c=Ca^2-2Bab+Ab^2 .
\]
Read \(a,b,c\) directly from \(s_{00},s_{10},s_{01}\). Substituting them leaves a polynomial in \(t\) over the rationals. A nonzero polynomial in this calculation has only rational roots. The identically zero polynomials give the sites in the table.

| Grid | Candidate arrays including grid sites when zero fits the spare budget | Arrays belonging to original sites | Further norm identities | Nonlinear irreducible factors |
|---|---:|---:|---:|---:|
| Rectangle | 51 | 9 | 4 | 0 |
| Rhombus | 23 | 9 | 0 | 0 |
| \(i^2+ij+t j^2\) | 11 | 9 | 2 | 0 |
| \(2i^2+ij+t j^2\) | 0 | 0 | 0 | 0 |

For the four rectangular sites and the two sites of the third family, direct substitution realizes every stated label count. The other candidate arrays are excluded by their norm polynomial. In particular no isolated quadratic or cubic value of the shape parameter supplies an exception.

Run the [interpolation checker](grid-extra.py) using Python and SymPy. The [independent checker](grid-extra-independent.py) uses standard-library Python. It solves for the two dot products from old-label differences and equal-new-label directions, factors its norm polynomials by exact rational division and checks the sharp examples directly.
