# Seven sites on a circle with at most eight chord lengths

**Theorem.** Every such configuration belongs, up to rotation and reflection, to one of 46 one-parameter families or is contained in a regular polygon of order at most 24. The 359 configurations with six independent angular relations, taken modulo cyclic translation and multiplication by units, cover all isolated cases. The order-24 bound for full-rank configurations is attained. Family specializations can also have full rank.

The complete list has 22 families with no torsion offsets, seven with offsets in the order-two subgroup, six each for orders three and four, and five for order five. A line in the family file beginning with $s$ and followed by seven entries $j:a$ denotes the angles $j\theta+a/s$ modulo one. Retain all values of the parameter giving seven distinct sites. In the finite-model file a line gives the generated order $M$, relation rank, and seven coordinates in $\mathbb Z/M\mathbb Z$. All unit multiples of a finite representative must be included when using it geometrically. [46 normalized families](seven-families.txt) · [Finite cyclic representatives](seven-models-7-64.txt)

## Dimension and coverage

Translate one point to angle zero. Equate all matching directed differences in the six remaining angular coordinates, as in the [eight-site classification](classification.md). The relation matrix has rank at least five. To see this, suppose the solution space for the homogeneous system had dimension at least two. Project its coordinate functionals to a plane preserving noncollinearity and all distinct vectors in their support. Write $B$ for that support, $t=|B|$, and $B_j$ for the support of the fibers on which at least $j$ of the seven angular points project. The angular difference count is at most seventeen, while the combined support must contribute at least

$$
\sum_{j\ge1}|(B_j-B)\cup(B-B_j)|.
$$

The first summand is at least $3t-3$ by the planar difference theorem, and every later nonempty summand is at least $t+|B_j|-1$ by ordered addition. If $t=7$ the first summand alone gives 18. If $t=6$ it gives at least 15 and the singleton second layer gives at least six. For $t=5$, if the two extra sites fill a single second layer its contribution is at least six, and if they occupy two layers each contributes at least five. In either case the total is at least 18.

If $t=4$ and the layer sizes are $4,3$, every difference of two support sites has at least one endpoint in $B_2$, or is zero. Thus both layers contribute all of $B-B$, producing at least 18. With layer sizes $4,2,1$ the lower bound is $9+5+4=18$. With four layers it is at least $9+4+4+4$. Finally if $t=3$ the three sites are noncollinear. A layer of size one contributes five vectors, while a layer of size two or three contributes all seven. For three layers the smallest total for seven sites is $7+7+5=19$, and four layers already contribute at least $7+3\cdot5$. These exhaust the noncollinear cases.

For six independent difference relations, expanding the determinant into directed incidence minors bounds each by $2^6=64$. Cramer's rule therefore places any full-rank configuration on a cyclic group of order at most 64. Enumerating this range yields the following nonzero counts of full-rank affine orbits.

| Generated order | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Full-rank affine orbits | 1 | 1 | 2 | 4 | 4 | 24 | 13 | 43 | 51 | 93 | 55 | 42 | 10 | 9 | 5 | 1 | 1 |

For rank five, intersect the affine solution line of the real lifted angles with their fixed ordering chamber, and cut at every extra directed-difference equality. At an endpoint either seven distinct sites gain an independent relation, giving denominator at most 24 by the full-rank computation, or two sites collide modulo one. A collision adds one simple incidence row to five differences of two incidence rows, so the endpoint denominator is at most $2^5=32$. If the two endpoints have denominator $q$ and $q'$, their denominator-weighted average provides an interior sample of order at most $q+q'\le64$. This proves that the range $7\le M\le64$ contains a sample of every rank-five family with its full equality pattern.

## Computation

The enumerator anchors a pair at $0,d$ for each positive proper divisor $d$ of $M$, adds the five remaining distinct residues, caps the number of chord classes at eight, and takes the least primitive representative up to affine cyclic symmetry. Exact rational ranks follow by elimination modulo 257 because all nonzero minors have magnitude at most 64. The one-dimensional rational nullspaces of rank-five representatives give the integer slopes, and normalization over rotations, reflections, parameter sign and parameter origin gives the 46-row list. The offset normalization and restoration of all unit multipliers are described in the [eight-site construction](classification.md#reproducible-enumeration). [Enumerator](seven-enumerate.cpp) · [Family reconstruction](seven-templates.py)

A second implementation anchors the smallest adjacent circular gap, generates the cyclically ordered subsets with that gap, and computes each model's rank from all pairs of matching directed differences modulo 1009. It checks every generated set against the expanded list and verifies that every listed orbit occurs. Both computations give 1,927 affine classes across the sample range. [Independent enumerator adapted from the eight-site checker](seven-audit.cpp)

From this manuscript’s directory, using a C++17 compiler and Python with SymPy, run

~~~sh
c++ -O2 -std=c++17 seven-enumerate.cpp -o seven-enumerate
./seven-enumerate 7 64 > seven-models-7-64.txt
python -B seven-templates.py
c++ -O2 -std=c++17 seven-audit.cpp -o seven-audit
./seven-audit seven-models-7-64.txt
~~~

The model file is ASCII text. This classification concerns circular points only.
