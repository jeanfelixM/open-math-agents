# Six vertices of an octagon or nonagon force two rare distances at seventeen sites

**Theorem.** Suppose seventeen planar sites contain six vertices of a regular octagon or nonagon which determine four distances. At least two distances each occur on at most seventeen unordered pairs. The proof uses the earlier nine-site field-inheritance and seven-concyclic results. An extension count by itself is insufficient in the corresponding regular-hexagon branch.

Suppose to the contrary there is at most one rare distance. The diameter graph and pair budget imply at most eight distances. We may assume at most four collinear or six concyclic points, since the known five-collinear and seven-concyclic cases already give the conclusion. Thus there are eleven additional sites off the core circumference, including its centre if present. [Five-collinear theorem](../five-result/seventeen.md) · [Seven-concyclic theorem](../seven-variable/variable-families.md)

Write $E=\mathbb Q(\zeta_m)$ and $F=E\cap\mathbb R$, where $m=8$ or $9$. Set the core radius to one and its centre to zero. At most two additional sites belong to $E$. Indeed, otherwise nine sites have all squared lengths in $F$. If the nine use at least five labels, apply nine-site field inheritance with those five. If the nine use four, use the four-distance nine-site theorem; fewer than four on nine points is impossible by Erdős and Fishburn. Either way all squared distances belong to $F$ after the same scale, hence in the present scale. Squared distances to three noncollinear core vertices then put every coordinate in $E$: in a basis $1,v$ of $E/F$ with $v$ purely imaginary, subtract their equations and solve the two linear equations over $F$. The factor $|v|^2$ belongs to $F$. But $E$ has a conjugation-invariant valuation with prime residue field $\mathbb F_2$ or $\mathbb F_3$, respectively. Indeed $\Phi_8(1+X)$ is Eisenstein at two and $\Phi_9(1+X)$ at three, so the corresponding prime is totally ramified. The binary and ternary valuation theorems rule out a counterexample. [Five-label field inheritance](../six-field/nine-slices.md) · [Four-label nine-site theorem](../six-field/nine-core.md) · [Binary valuation theorem](../five-arithmetic/dyadic.md) · [Odd-prime valuation theorem](../seven-global/ramification.md)

## Observers that see no old label

Call a noncentral off-circle site *free* if none of its six distances to the core is one of its four old chord lengths. It must see at least three, and at most four, of the additional squared lengths: any circle around the observer meets the core circle at most twice. It therefore sees a repeated value and lies on an axis through the core centre, the perpendicular bisector of two anchors. This line has a nonzero direction $v\in E$. For an anchor pair $a,b$ with $a+b\ne0$ take $v=a+b$; for an antipodal pair in the octagon take $v=ia$, since $i\in E$.

An axial observer outside $E$ is $p=s v$ with $s\in\mathbb R\setminus F$. Write $A=|v|^2\in F$ and $B_a=2\operatorname{Re}(v\bar a)\in F$. The observed squared lengths are

$$1+A s^2-B_a s.$$

Different projection levels $B_a$ give values with difference in $sF^\times$, which is disjoint from $F$. At most one distinct observed value is in $F$. Since any two free pins use at least two common values among the four additional labels, a free pin in $E$ cannot coexist with one outside it.

Two free pins outside $E$ lie on a common circle centred at zero. Write the second as $tw$ with $w\in E$ and $t\notin F$. Subtracting their two common squared labels, computed first at one pin and then at the other, gives $t=c s$ with $c\in F^\times$. Equality at one shared label gives $(|v|^2-c^2|w|^2)s\in F$. Hence $|v|^2=c^2|w|^2$, proving $|p|=|tw|$. Thus all free pins are either in $E$, so there are at most two, or all are on one common circle, so there are at most six in a counterexample. This is the only use of concentricity.

## Observers with an old hit

Two old hits determine one of the two intersections of their assigned circles. One old hit and five additional observations using four new labels force a repeated observation, hence a known axis. Intersect every pair axis with every old circle around an anchor. Together these two constructions include every noncentral observer with an old hit. Combine coordinate boxes using the rigorous algebraic-integer separation from the [six-chord](rigid-six-low.md) and [five-chord](rigid-five.md) proofs, here using base cyclotomic order $2m$ for the axis directions.

We additionally certify membership in the *smaller field* $E=\mathbb Q(\zeta_m)$ for these candidates. For the two-circle construction with base anchor $a$, other anchor $b$, squared gap $D$ and assigned old squares $R,S$, the pin has the form $z=a+(b-a)h$, where $D h^2-(R+D-S)h+R=0$. Both solutions are in $E$ if its discriminant $(R+D-S)^2-4RD$ is a square in $E$. For the axis construction, take the axis unit $u=\exp(\pi i j/m)$, an old hit $R$ to $a=\zeta_m^i$, and $z=ru$. The polynomial in the actual position is

$$z^2-(a+\bar a u^2)z+u^2(1-R)=0.$$

Its discriminant is $\zeta_m^j(\zeta_m^{2i-j}+\zeta_m^{j-2i}-2+4R)$. Replacing $j$ in the outside factor by its parity only multiplies by a nonzero square in $E$. Testing these discriminants avoids any assumption that the unit bisector direction itself is in $E$. The [checker](rigid-four.py) factors the square-root polynomial over the cyclotomic field and directly squares each proposed square root before conferring membership. A merged spatial box is marked as belonging to $E$ only when **every** contributing algebraic seed confers membership. This convention is safe also for extraneous interval seeds.

For a simultaneous set of finite observers, take the intervals of core distances that are certainly outside the old palette and form components of their union on the real line. All consistent choices use at most four components. Enumerate all unions of required sets of size at most four and all subsets of the boxes they permit, discarding a partial selection only if the pin distances already force five new labels. Include all mutual pin distances in this check. When including the centre, also test its distances to the selected pins and core. At most two additional $E$-sites are available without the centre and at most one with it.

| Host | Dihedral masks | Bound on finite noncentral observers without the centre, with at most two $E$-sites | Bound on finite observers **including** the centre, with at most two $E$-sites total |
|---|---:|---:|---:|
| Regular octagon | 4 | 4 | 2 |
| Regular nonagon, full angular rank | 6 | 2 | 2 |
| Regular nonagon, flexible mask | 1 | 3 | 2 |

The table checks every mask of four chords in these two hosts. The flexible nonagon mask is $\{0,1,3,4,6,7\}$. The bounds, combined with at most six free sites, allow at most sixteen total in the octagon and fifteen in the nonagon (fourteen for full-rank masks). Run `python -B rigid-four.py` with SymPy and the neighbouring certified arithmetic files. All finite field-membership and geometry tests are exact or outward-rounded.

## Why the regular-hexagon case needs more than a size bound

Give $\mathbb Z^2$ the triangular-lattice squared norm $i^2+ij+j^2$. Take all pairs satisfying $\max(|i|,|j|,|i+j|)\le2$, except $(0,0)$ and $(2,0)$. These seventeen sites have at most four collinear, exactly the regular six on the unit circle, and eight squared labels. Their multiplicities in increasing squared-label order are

| Squared length | 1 | 3 | 4 | 7 | 9 | 12 | 13 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Unordered pairs | 33 | 22 | 19 | 32 | 11 | 7 | 10 | 2 |

The checker verifies this histogram and every line through two of the seventeen sites. The example itself has four rare lengths.
