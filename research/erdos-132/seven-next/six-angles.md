# Six circular sites with two independent angular parameters

Measure angles in turns in $G=\mathbb R/\mathbb Z$. Given six distinct angles $T$, fix one angle at zero and preserve every equality among the directed differences in $T-T$. The resulting real homogeneous linear system for the angular velocities has dimension $d$. This definition includes an equality between a diameter displacement and its negative. Each directed displacement and its negative give one chord length. [Definition and general difference bound](../eight-inverse/deformation.md)

**Theorem.** Suppose six circular sites determine at most eight chord lengths and $d\ge2$. Then $d=2$. Up to a common rotation, their angles lie in exactly the following list of two-parameter families. Here $H=\{0,1/2\}$, and each ordered pair $(i,j)$ in the last four rows denotes the angle $ia+jb$. The last columns count directed differences including zero and positive chord lengths at a generic parameter value. Special choices can introduce additional equalities.

| Angles or index pairs | Directed differences | Chords |
|---|---:|---:|
| $H+\{0,a,b\}$ | 14 | 7 |
| $H\cup\{a,b\}\cup(a+b+H)$ | 16 | 8 |
| $\{0,1,2\}\times\{0,1\}$ | 15 | 7 |
| $(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)$ | 17 | 8 |
| $(0,0),(1,0),(0,1),(1,1),(1,2),(2,1)$ | 17 | 8 |
| $(0,0),(0,1),(1,1),(2,1),(3,1),(3,2)$ | 17 | 8 |

The $3\times2$ grid is the six-point instance of Stanchescu's classification at the planar minimum $|B-B|=3|B|-3$. We give a finite proof that also covers the next possible directed count, the angular lifts and repeated tangent positions. [Stanchescu, Theorem 14](https://www.fields.utoronto.ca/programs/scientific/07-08/harmonic_analysis/combinatorics/Stanchescu.pdf#page=32)

## Enumerating projected sites and their multiplicities

Write $E$ for the velocity space. The velocity of the $i$-th site as a function of the deformation is a linear form $v_i\in E^*$. Their differences span a space of dimension $d$, since one velocity is fixed at zero and all coordinate forms together separate the vectors of $E$. Let $B$ be the set of distinct $v_i$, and let $m_u$ be the number of sites with velocity $u$. If two directed angular differences are equal, their velocity differences are equal. Consequently the number of directed differences is at least

$$
C(B,m)=\sum_{\delta\in B-B}\ \max_{u-v=\delta}\max(m_u,m_v).
$$

Indeed, fix one site over one endpoint and vary the site over the other. The resulting directed angular differences are distinct. Different velocity differences always have disjoint sets of angular differences. The chord budget gives $C(B,m)\le |T-T|\le17$.

Here is an exhaustive enumeration of this integer bound, without a coordinate cutoff. Order the $t=|B|$ vectors by a generic real linear functional; write $b_0,\ldots,b_{t-1}$ in increasing order and translate $b_0$ to zero. A nontrivial equality of oriented differences, after rearranging, is either $b_i+b_k=2b_j$ for $i<j<k$, or $b_i+b_l=b_j+b_k$ for $i<j<k<l$. The other pairings of four ordered points violate the strict order. Thus only $\binom t3+\binom t4$ possible equations occur. The exact rational row space of all such equalities has rank at most $t-3$, since the actual affine dimension is at least two.

Enumerate the spans of every subset of at most $t-3$ of these rows, using rational elimination. For each distinct row space form its universal points: express each formal coordinate by the free coordinates in reduced row form. These formal points map linearly to the actual points. For the actual complete relation span this map preserves precisely all directed-difference equalities, by construction. Thus the bound $C$ is unchanged. For each candidate support retain distinct points, enumerate all positive weights summing to six, and compute $C$. An affine model is canonically recorded by trying all ordered noncollinear bases of three points, mapping them to $(0,0),(1,0),(0,1)$ and taking the least sorted weighted list. The checker first verifies that every surviving universal space has dimension two. Since the actual space has dimension at least two, its image is affinely isomorphic to that universal model.

| $t$ | Distinct rational relation spaces examined | Weighted models with $C\le17$ | Their capacities |
|---:|---:|---:|---|
| 3 | 1 | 1 | 14 |
| 4 | 6 | 1 | 16 |
| 5 | 89 | 0 | |
| 6 | 2,634 | 4 | 15, 17, 17, 17 |

The three-position model is a triangle of double fibers. The four-position model is a parallelogram with double fibers at opposite corners and singleton fibers at the remaining corners. The four singleton models have the index pairs in the theorem. [Exhaustive relation-space verifier](six.py)

## Recovering the actual angles

For two sets $X,Y$ of two distinct angles, $|X-Y|=2$ forces both to be cosets of $H$. Indeed the two translates of $X$ by the negatives of the points of $Y$ must be the same two-element set. The nonzero translation interchanges its two points, so is $1/2$.

For the triangle of double fibers, each of the three unoriented nonzero projected displacements contributes at least two chords, and the within-fiber differences contribute at least one. If one fiber were not an antipodal pair, both projected displacements incident with it would contribute at least three, already requiring nine chords. This proves the first row.

For the parallelogram, the projected diagonal joining the two double fibers contributes at least two directed angular values in each orientation. If it contributed three in one orientation, the signed total would increase from the capacity 16 to at least 18. Hence both double fibers are $H$-cosets. Normalize one to $H$ and call the singleton angles $a,b$. Write the opposite double fiber as $s+H$. The directed values above the side from the first fiber to $a$ include both $a+H$ and $s-b+H$. Distinct cosets here would increase the capacity beyond 17. Thus $s\in a+b+H$, giving the second row.

When $t=6$ and $C=17$, each projected vector has precisely one directed angular value. The three models can therefore be reconstructed without division in $G$. In the four-plus-two model all steps along the four-site row and the single step along the two-site row agree. In the fifth row of the table the first four indices form a parallelogram, whose fourth angle is $a+b$; the repeated steps give the remaining angles $a+2b,2a+b$. In the last row the four middle sites have one common step $a$. The vector from $(0,0)$ to $(0,1)$ equals that from $(3,1)$ to $(3,2)$ and supplies their common step $b$. These identities determine the angles exactly.

In the $3\times2$ model the seven nonzero projected vectors up to sign leave room for at most one class to split into multiple directed values. Let the horizontal step be uniform. Both rows are then progressions of three with that same step, and all values are already prescribed by the two parameters. If the horizontal class splits, both the vertical class and the diagonal class $(1,1)$ are uniform. Subtract the common vertical step from the two equal diagonal steps. This makes the two consecutive horizontal steps of the lower row equal; the upper row is a translate of it. Hence a split is impossible.

Finally the choices $a=1/31$ and $b=1/37$ realize all six rows with the stated counts and tangent dimension exactly two. A second checker directly counts their angles and verifies both the upper and lower bounds on the rank of the full velocity equations. It also checks all 36,504 assignments of cyclic offsets of orders one through twelve to the three non-anchor sites of the six models. The arguments above handle all angular offsets. [Direct lift and witness checks](lifts.py)

From this manuscript's directory, run both commands with standard-library Python.

~~~sh
python -B six.py
python -B lifts.py
~~~
