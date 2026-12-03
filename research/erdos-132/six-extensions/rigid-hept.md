# Six heptagon vertices force two rare distances at seventeen sites

**Theorem.** If seventeen planar points include six vertices of a regular heptagon, at least two distinct distances each occur on at most seventeen unordered pairs.

Assume the contrary. Pair counting and the diameter graph give at most eight distances. The five-collinear and seven-concyclic results give at most four sites on every line and six on every circle. Put the heptagon on the unit circle, with vertices in $E=\mathbb Q(\zeta_7)$, and write $F=E\cap\mathbb R$. At most two additional sites can belong to $E$. Otherwise nine sites have all squared lengths in $F$. Nine sites use at least four distinct lengths. Apply nine-site field inheritance for five or more labels, or the four-distance nine-site theorem if they use four. This puts all squared distances in $F$, and subtraction of the squared-distance equations for three noncollinear heptagon vertices then puts every site in $E$. The unique prime of $E$ above seven is totally ramified with residue field $\mathbb F_7$, as $\Phi_7(1+X)$ is Eisenstein at seven. The prime-residue valuation theorem excludes this case. [Five-collinear theorem](../five-result/seventeen.md) · [Seven-concyclic theorem](../seven-variable/variable-families.md) · [Nine-site field inheritance](../six-field/nine-slices.md) · [Four-distance nine-site theorem](../six-field/nine-core.md) · [Valuation theorem](../seven-global/ramification.md)

## The observers determined by old hits

The core has three old squared distances. There are at most five additional squared distances globally. A *pin* below is off the given circumference and different from its centre. Call a pin finite in this proof if it has at least two old hits to the core, or has one old hit and an equal pair of core distances. Each such pin is an intersection of two old circles, or an intersection of an old circle with a pair-bisector axis through the centre. The [standard-library checker](rigid-hept.py) enumerates these lists and checks all choices of simultaneous pins using core and mutual distances. It uses exactly the integer separation and outward-rounded arithmetic proved for the [six-chord](rigid-six-low.md) and [five-chord](rigid-five.md) cases. The three old labels leave five new slots. There are 227 candidate boxes; at most three finite pins can coexist without the centre, and at most two sites can coexist **including** the centre when it is present. This computation uses no field-membership restrictions on the pins. It can be replayed with `python -B rigid-hept.py`.

## Shared labels of the remaining observers

Call every other pin free. An observer that sees no old label must see a repetition among its six observations and therefore lies on an axis. The heptagon has seven pair-bisector axes. One passes through the missing heptagon vertex and pairs all six core vertices: it gives three distinct projection levels. Each of the other six axes has four levels (two pairs and two singletons). At nonzero radius, the number of projected levels equals the number of observed squared distances. Thus free pins are of three types: zero old and three new observations on the one special axis; zero old and four new observations on another axis; or one old and six distinct observations, including **all five** new labels. The counts here mean distinct values.

The following comparisons concern the new values shared by two pins. All linear algebra over $F$ uses a basis $1,v$ of $E/F$ with $v$ purely imaginary. The Euclidean inner product of two $E$-vectors lies in $F$, so its matrix and the adjoint of an $F$-linear coordinate map have entries in $F$. A line through zero has an *$E$-direction* if it contains a nonzero vector of $E$. Every heptagon pair axis has an $E$-direction, the sum of the two vertices whose chord it bisects.

**Two shared values on $E$-directions.** Let $p=s v$, $q=t w$ have $E$-directions, $v,w\in E$, and let $p\notin E$, so $s\notin F$. Two distinct shared squared distances, after subtraction, give $t=c s$ with $c\in F^\times$. Equality for one of them gives $(|v|^2-c^2|w|^2)s\in F$. The coefficient must vanish, and hence $|p|=|q|$ and $q\notin E$. Explicitly, the distances to the core have the form $1+|v|^2 s^2-2\operatorname{Re}(v\bar a)s$ with $a\in E$; distinct observations have different last coefficients.

**Three shared values.** Match their distinct anchor sites as $a_0,a_1,a_2$ for $p$ and $b_0,b_1,b_2$ for $q$. Subtraction gives

$$\langle q,b_j-b_0\rangle=\langle p,a_j-a_0\rangle,\qquad j=1,2.$$

Both pairs of difference vectors are independent, since no three core sites are collinear. Consequently $q=Tp$ for an invertible linear map with matrix over $F$ in the specified basis. In particular $p\in E$ if and only if $q\in E$, and $p$ has an $E$-direction if and only if $q$ does.

**Five shared values.** Continue the three-value matching with two more distinct anchors on either side. If the pins are outside $E$ and have $E$-directions, the two-value argument already gives equal radius. Otherwise assume $p$ has no $E$-direction. The only vector in $E$ perpendicular to $p$ is zero: multiplying a nonzero $E$-vector by $v$ with $v\in E$ purely imaginary gives an $E$-direction perpendicular to it. Hence the equalities

$$\langle p,a_j-a_0-T^*(b_j-b_0)\rangle=0\quad (0\le j\le4)$$

force $a_j=T^*b_j+e$ with a common translation $e$. On the unit circle, $|T^*b+e|^2-1$ is a trigonometric polynomial of order at most two. It has five distinct zeros $b_j$. Multiplying its Laurent expression by $b^2$ gives a polynomial of degree at most four, so it vanishes on the whole circle. Applying the identity at $b$ and $-b$ gives $\langle e,T^*b\rangle=0$ for every $b$; invertibility forces $e=0$. Thus $T^*$, and hence $T$, is orthogonal. Again $|p|=|q|$.

## Counting free pins

If any free pin observes all five new values, it shares five with every other five-value pin, and at least three with every axial free pin. The three-value test propagates field membership. When the pins are outside $E$, a five-to-five comparison forces equal radii. For a five-to-axial comparison the three-value test supplies $E$-directions for both, and then the two-value test forces equal radii.

If there is no five-value pin but some free pin observes four new values, all free pins are axial. The chosen pin shares at least two values with every other free pin, since they use at least three from a common set of at most five. The two-value argument again gives either common membership in $E$ or common radius for all. If neither a five-value nor a four-value pin is present, all free pins lie on the single axis through the missing vertex.

The three alternatives give at most two free pins in $E$, at most six on one concentric circle, or at most four on the special axis. Together with the six anchors and the bound of three on the finite observers plus the optional centre, this allows at most fifteen points under the counterexample assumptions. This contradicts seventeen. The regular-hexagon example in the [four-chord note](rigid-four.md) explains why size and collinearity alone cannot address every rigid three-chord core.
