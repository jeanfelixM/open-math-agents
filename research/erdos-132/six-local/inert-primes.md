# A simultaneous restriction at two inert primes for seventeen planar sites

Let $K=\mathbb Q(\zeta_{12})=\mathbb Q(\sqrt3,i)$ and $F=\mathbb Q(\sqrt3)$. A distance is rare if at most seventeen unordered pairs realize it. Let $D$ denote the Euclidean diameter.

**Theorem.** Suppose a similarity puts seventeen distinct sites in $K$. If $D$ is their only rare length, its pairs are either a matching or the three edges of one equilateral triangle. At **both** primes above 2 and 3 a pair splits at the deepest occupied valuation level if and only if its Euclidean distance is $D$. In particular every other length $r$ satisfies

$$v_2(r^2/D^2)<0,\qquad v_3(r^2/D^2)<0.$$

This is a necessary condition on a counterexample over $K$. Configurations with such a matching or triangle at both places require further analysis to prove the two-rare-distances assertion.

## Valuations, multiplicities and four sites

The primes of $F$ above 2 and 3 have residue fields $\mathbb F_2$ and $\mathbb F_3$, since both rational primes ramify in $F$. Above 2 the reduction of $X^2+X+1$ adjoining a cube root of unity is irreducible. Above 3 the reduction of $X^2+1$ adjoining $i$ is irreducible. Thus the corresponding primes are inert in $K/F$, with residue fields of sizes 4 and 9 respectively, and their valuations are preserved by complex conjugation. For a displacement $z$, $v(z\bar z)=2v(z)$. Each length consequently has a single valuation level. For any level $h$, the equivalence classes for $v(x-y)\ge h$ split into their children for $v(x-y)>h$. Only occupied levels, where some class splits, are counted.

The largest length at the deepest level attains the diameter within each terminal parent where it occurs. There it appears on at most the number of sites in that parent, by the planar diameter theorem. Summation gives a globally rare length. Under the hypothesis it is $D$. There are at most eight labels in total, since seven nonrare labels cost at least $7\cdot18$ of the 136 pairs. Every realized copy of $D$ lies at the deepest level. Two diameter segments with disjoint endpoints cross in their interiors. In particular if a terminal parent contains a diameter triangle, no other terminal parent contains a diameter edge. [Diameter and crossing arguments](../seven-global/ternary.md)

The other real embedding of $F$ extends to the automorphism of $K$ changing the sign of $\sqrt3$ and fixing $i$. It preserves every equality and inequality of the form “two length labels are distinct,” since the squared norms are conjugated injectively. The unique rare label must therefore remain the diameter after conjugation. Hence for $r<D$ the two real conjugates of $r^2/D^2$ are both strictly between zero and one. [Conjugate diameter argument](../seven-rigidity/local-fields.md)

Four sites with exactly two distances $r<D$ and no diameter triangle have the following necessary squared ratios, listed with the number of diameter edges:

| Number of diameter edges | $D^2/r^2$ |
|---:|---|
| 1 | $3$ |
| 2 | $2$ or $2+\sqrt3$ |
| 3 | $(3+\sqrt5)/2$ |

For an elementary finite verification scale $r=1$, assign $1$ or $t$ to each of the six squared lengths, and set the planar Cayley–Menger determinant of the four sites to zero. Omit the all-equal assignments and those containing a triangle of $t$-edges. The table contains every real root $t>1$. The last entry is outside $F$; $2+\sqrt3$ becomes smaller than 1 under conjugation. If $D^2=3r^2$, precisely one diameter pair occurs and the other five edges all have length $r$. The sites are two equilateral triangles built on opposite sides of their common edge, which we call a diamond. If $D^2=2r^2$, four of the six edges have length $r$. [Quartet and partition checker](caps.py)

## The place above 2

Each terminal parent holds at most four sites. It follows that the deepest level holds at most 24 pairs (four groups of four and one singleton). It therefore uses at most two labels. Suppose it contains a nonrare length $r$. A diameter triangle in one parent would leave only $r$ in every other parent, which would then have at most three sites. In the triangle's own parent at most three of its six possible edges have length $r$. Each parent would contribute at most its number of sites towards $r$, a contradiction. Thus there is no diameter triangle in this branch.

At least one terminal parent has four sites, since groups of size at most three have at most one edge per site. In a four-site parent the two labels have the same dyadic valuation; this excludes $D^2/r^2=2$. By the table, every such parent is a diamond. Each contributes five occurrences of $r$, one more than its size. A smaller parent contributes at most its size, and a singleton or doubleton contributes strictly fewer. With only one diamond, the remaining thirteen sites cannot all lie in triples. At least one such deficit cancels the sole excess. Hence at least two distinct diamonds occur.

Choose any two. Their sixteen cross-pairs all separate at the same earlier level, because the two terminal parents are balls. Each cross-length is strictly below $D$ and differs from $r$. A tree of branching at most four with seventeen leaves has at least three occupied levels. At least one other level and the two deepest labels reserve three of the available eight labels. Thus the cross-pairs have at most five lengths.

### Two disjoint diamonds with at most five cross-lengths

Normalize the first diamond to the sites $(\pm\sqrt3,0),(0,\pm1)$ so that $r^2=4$ and $D^2=12$. This normalization uses a translation and a complex scalar in $K$: send the endpoints of its diameter to $\pm\sqrt3$. The second diamond is a translate and rotation of it. Write $(x,y)$ for its center, $c=\cos\theta$, $s=\sin\theta$, and introduce the six real unknowns

$$X=\sqrt3x,\quad Y=y,\quad U=\sqrt3(xc+ys),\quad V=-xs+yc,
\quad C=c,\quad S=\sqrt3s.$$

For $A=(\sqrt3a,b)$ in the first diamond and the rotated and translated copy of $(\sqrt3e,f)$ in the second, the squared cross-distance minus $x^2+y^2$ is the affine form

$$-2aX-2bY+2eU+2fV-2(3ae+bf)C-2(be-af)S+
3a^2+b^2+3e^2+f^2.$$

Here $(a,b),(e,f)$ each range over the four signed coordinate vectors. Process these sixteen integer affine forms successively. Equate each form to one of the previously selected representatives, or introduce a new representative if there are fewer than five. Rational elimination discards inconsistent systems. A full-rank system has a single rational solution, which is tested against all sixteen forms. All remaining terminal systems have rank five, so their solutions lie on rational affine lines. On each line impose the identities

$$3C^2+S^2=3,\quad U=XC+YS,\quad 3V=3YC-XS.$$

The exact checker finds 189,029 search states and 218 terminal lines. On each line the three polynomial restrictions have a nonzero greatest common divisor or generate the unit ideal, leaving finitely many real algebraic candidates. Retain the candidates with all cross-squares strictly between 0 and 12 and different from 4. We may take $C,S\ge0$ by reflection and the half-turn symmetry of the second diamond, and $X\ge0$ by a simultaneous half-turn. The possibilities for $(X,Y,U,V,C,S)$ are the following, with $q=\sqrt{33}/12$:

| Center and translation variables $(X,Y,U,V)$ | $(C,S)$ |
|---|---|
| $(0,0,0,0)$ | $(q-1/4,3q+1/4)$ or $(q+1/4,3q-1/4)$ |
| $(0,0,0,0)$ | $(0,\sqrt3)$ or $(1/2,3/2)$ |
| $(1/2,-1/2,-1/2,-1/2)$ | $(1/2,3/2)$ |

The first row would put $\sqrt{33}$ in $F$, since the directions of the two diameter segments are given by $K$-coordinates and $C$ lies in $F$. The last row has squared cross-distances $4/3,16/3,28/3$, whose dyadic valuations differ. This contradicts their common level. The two remaining possibilities are concentric diamonds rotated by a right angle or by sixty degrees. [Exact affine and real-root checker](diamonds.py)

### Testing all other sites in the field

The right-angle configuration consists of the eight axis points at radii $1,\sqrt3$. The sixty-degree configuration is, after rotation through thirty degrees, a rectangle with four columns at $x=\pm1/2,\pm3/2$ and two rows at $y=\pm\sqrt3/2$. This rotation also preserves $K$. Both cores use six squared lengths. Any further site in the seventeen-point set must therefore introduce at most two new squared lengths to the core, and these must come from the same two global labels across all further sites. Its distances to the core are strictly less than $D$ because it belongs to a different terminal parent.

For each core enumerate all candidates in $F^2$. If an observer sees two core sites at old lengths, intersect their two circles for every assignment of old squared radii. Otherwise at least seven core sites lie on just two circles centered at the observer, so at least four of them lie on one circle. Any triple from those four determines the observer as its circumcenter. Rational-pair arithmetic performs all computations in $F$. The square-root test for $a+b\sqrt3$ uses $(u+v\sqrt3)^2=a+b\sqrt3$, hence $u^2=(a\pm\sqrt{a^2-3b^2})/2$ when $b\ne0$.

| Relative rotation | Distinct candidates in $F^2$ | Individually admissible | Maximum using a shared palette of two additional labels |
|---|---:|---:|---:|
| Sixty degrees | 153 | 5 | 5 |
| Right angle | 129 | 13 | 8 |

Both upper bounds are smaller than the nine further sites required. This excludes every nonrare deepest label at the dyadic place. The only nonsingleton terminal parents are now pairs or equilateral diameter triangles. A triangle precludes any diameter edge in another parent. This proves the claimed description of the entire diameter graph. [Field intersections and common-palette checker](cross.py)

## The place above 3

Let $s$ be the size of the largest terminal parent, so $s\le9$. All sites in such a parent have distinct normalized residues in $\mathbb F_9$. A set similar to a subset of the triangular lattice cannot have four or more such sites: after sending two to $0,1$, all sites belong to $\mathbb Q(\sqrt{-3})$, whose residue field at 3 is $\mathbb F_3$. A regular $k$-gon with $k\in\{5,7,9\}$ cannot occur in $K$: the ratio of two consecutive directed sides would give a primitive $k$-th root of unity. The seventh and ninth cyclotomic fields have degree six. The fifth contains $\sqrt5$, which does not belong to $F$.

We use Erdős and Fishburn's complete classifications: five sites with at most two lengths form a regular pentagon; seven sites with at most three form a regular heptagon or a regular hexagon with its center; nine sites with at most four give their four listed shapes. The maximum sizes at two and three lengths are five and seven. [Erdős–Fishburn, Theorem 1 and Figure 1, pp. 116–117](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Erdos2.pdf#page=2)

- If $s=9$, the deepest level has at most $\binom92+\binom82=64$ pairs, hence at most four lengths. The nine-site parent uses all four, including $D$. The regular nonagon is excluded by the field. The first two configurations in the top row of Figure 1 lie in the triangular lattice. The remaining exceptional configuration includes an outer equilateral triangle of diameter edges and further diameter edges from its vertices to the intermediate triangle, as specified on p. 116. This contradicts the dyadic diameter-graph conclusion.
- If $s=8$, there must be at least four labels, costing at least 55 pairs. The only partition of seventeen with parts at most eight and that many pairs is $(8,8,1)$, yielding 56. Both eight-site parents need four labels, and together they leave at most two occurrences of $D$, so each has exactly one. Delete an endpoint of that pair in either parent. Its remaining seven sites have at most three lengths. Both classified shapes were excluded by the cyclotomic or residue test.
- If $s=7$, at most 45 terminal pairs give at most three labels. The same seven-site classification excludes the parent.
- If $s=6$, a six-site parent needs three labels. At least 37 terminal pairs are required, and the only possible partition is $(6,6,5)$, with 40 pairs. Each of the two six-site parents and the five-site parent needs three labels, since the only two-distance five-site set is the excluded regular pentagon. Each parent contains $D$, and all three together have at most four occurrences of $D$. One six-site parent has just one. Delete one endpoint and obtain a forbidden two-distance pentagon.
- If $s=5$, there are at most 31 pairs, hence at most two lengths, again excluding five sites.
- If $s=4$, at most two lengths occur. Suppose a second, nonrare length $r$ occurs. A diameter triangle would force at most seventeen $r$-pairs as in the dyadic proof. Otherwise use the quartet table. A diamond would give $D^2/r^2=3$ despite the common triadic valuation. The only surviving four-site type has four $r$-edges. Smaller parents contribute at most as many $r$-edges as sites. Thus $r$ is rare.
- For $s\le3$, every distance at the terminal level occurs at most seventeen times by summing the same bound over parents.

This proves the simultaneous conclusion. In particular, if at the triadic place every parent at every level had at most three occupied children, the existing ternary partition proof would exclude the remaining configuration: it uses the three-child cap, the midpoint obstruction in odd residue characteristic and the terminal diameter graph, all of which hold here. Any surviving example must therefore also have a nonterminal parent with at least four occupied triadic children. [Ternary partition proof](../seven-global/ternary.md)

The two places have different local behavior before the global hypotheses are imposed. For example $T=\{0,1,\zeta_6\}$ reduces bijectively to $\mathbb F_3$ at the triadic place, so $T+iT$ occupies all nine residue classes. Its three rows and three columns are equilateral triangles of side one, supplying eighteen unit pairs. Adjoining $3^{-1},\ldots,3^{-8}$ gives seventeen sites with all those pairs at the deepest level. This explains the need for the unique rare label and the additional diameter argument.

From this manuscript's directory, run the three exact checks. The first two commands use SymPy for polynomial determinants and roots; the last uses standard-library Python.

~~~sh
python -B caps.py
python -B diamonds.py
python -B cross.py
~~~
