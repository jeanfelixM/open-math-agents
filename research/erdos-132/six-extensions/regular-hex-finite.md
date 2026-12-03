# Four finite observers of a regular hexagon force a thirteen-site maximum

Let a set determining at most eight distances contain the full regular hexagon on the unit circle. Use $E=\mathbb Q(\zeta_6)$ for its coordinate field. Suppose at most two sites outside the six anchors are in $E$. This last hypothesis holds in a hypothetical 17-site counterexample to Erdős #132 by nine-site field inheritance and the prime-three valuation. The five-label or four-label inheritance theorem applies according to the number of lengths among the nine $E$-sites, as in the [heptagon proof](rigid-hept.md).

A *finite pin* here is off the given circumference, is different from the centre, and either has two or more old hits to the anchors or has one old hit and some equal pair of anchor distances. Old means that its squared length belongs to the three old values $1,3,4$.

**Theorem.** If the set contains at least four finite pins, it is contained in the union of the regular hexagon, its centre, and a second concentric regular hexagon turned by $30^\circ$. Exactly five choices for its squared radius $R$ can occur:

$$R=2,\qquad (7\pm\sqrt{33})/2,\qquad (9\pm3\sqrt5)/2.$$

All five thirteen-site configurations determine eight lengths and satisfy the stated field bound. Thus the finite-pin branch with at least four such pins is excluded at seventeen. Configurations with at most three finite pins require a separate argument about the remaining observers.

## The finite-pin subsets

Use the two old-circle intersections and the axis–old-circle intersections, the guaranteed spatial separation and the cyclotomic-field tagging from the [four-chord proof](rigid-four.md). For $m=6$, three old labels leave five new slots. Enclosures use the base field $\mathbb Q(\zeta_{12})$ to represent all unit axis directions. The positive field-membership certifications use $E=\mathbb Q(\zeta_6)$ and explicitly verify square roots there. After spatial merging there are 156 boxes, 30 marked as $E$-valued. The [finite-subset checker](regular-hex-finite.py) enumerates allowed combinations using the anchor and mutual distances. It excludes any combination requiring three additional $E$-sites, counting the centre when present. Its bounds, counting the centre if it is selected, are

| Centre | Total number of tagged $E$-sites outside the core | Finite pins and selected centre, at most |
|---|---:|---:|
| Absent | 0 | 6 |
| Absent | 1 | 3 |
| Absent | 2 | 3 |
| Present | 1 | 7 |
| Present | 2 | 3 |

A field tag is a sufficient certificate. For using this table, it suffices that every selected genuinely tagged point belongs to $E$. All counts for the large subsets below use only the global budget of at most two tagged sites.

Let $R$ be one of the displayed five values, write $r=\sqrt R>0$, and put $p=r\exp(\pi i j/6)$ for odd $j$. Its observations of the six anchors are $1+R$, $1+R+\sqrt{3R}$ and $1+R-\sqrt{3R}$, each occurring twice. One is old. For $R=2$ the middle value is three. The two roots $(7\pm\sqrt{33})/2$ satisfy $(R-2)^2=3R$, so one extreme value is three. The two remaining roots satisfy $(R-3)^2=3R$, so one extreme value is four. Thus each of the thirty proposed ring sites is an actual two-old-circle candidate. They satisfy the previously proved unconditional separation bound for distinct algebraic candidate sites. The checker identifies their individual boxes by explicitly enclosing each displayed coordinate and requiring its hull with the candidate box to have diameter strictly below that bound. The five resulting lists of six boxes are disjoint.

The checker verifies **set equality** between the family of all surviving subsets of at least four finite boxes and the family of subsets of sizes four, five and six of these five lists. There are exactly 75 four-box subsets, 30 five-box subsets and five six-box subsets. This equality is computed with no centre required. Including a centre can only impose additional restrictions. Any actual set with at least four finite pins therefore places them all on one of the five stated rings.

## Once four pins are known

Any four of the six vertices of a regular hexagon realize all three chord lengths: a four-element subset of $\mathbb Z/6$ intersects each of its translates. The full squared-length palette is therefore forced:

$$\{1,3,4,\ 1+R,1+R+S,1+R-S,\ R,3R,4R\},\qquad S^2=3R.$$

For all five radii this set has exactly eight elements. The [independent exact palette checker](regular-hex-finite-palette.py) uses the coefficients of $1,\sqrt d$ with $d=6,33,5$, respectively, and verifies these identities by rational arithmetic. The sign of $S$ does not change the set. Every site in a putative extension has all its distances to the original hexagon in this same palette.

Write a site in triangular coordinates $(x,y)$ with squared norm $x^2+xy+y^2$. The first three anchors may be taken as $(1,0),(0,1),(-1,1)$. If the assigned squared distances to them are $L_0,L_1,L_2$, subtracting the equations gives

$$x=(L_2-L_0)/3,\qquad y=x-(L_1-L_0).$$

For each of the five spectra the checker tries all $8^3$ assignments and retains exactly the seven new sites which pass all six original distance equations. Here the anchor sites are kept separately since their self-distances are zero. The seven surviving sites are already accounted for by the six ring vertices and the centre: their core distances and the three ring chords appear above, their distances to the centre have squares $1$ or $R$, and they are pairwise distinct. An additional exact clique check returns maximum seven for each spectrum with or without the field budget. No restriction on an unspecified extra site's direction, field, or old hits enters this second stage.

Run `python -B regular-hex-finite.py` (SymPy for cyclotomic factorization), followed by `python -B regular-hex-finite-palette.py` (standard library). The [seventeen-site triangular-lattice example](rigid-four.md#why-the-regular-hexagon-case-needs-more-than-a-size-bound) illustrates why the field restriction in the first stage matters.
