# Seventeen points at a place with residue field of order three

**Theorem.** Suppose a similarity puts seventeen distinct planar sites in a conjugation-stable subfield of $\mathbb C$ with a discrete conjugation-invariant valuation. If its residue field is $\mathbb F_3$, there are at least two distances each occurring on at most seventeen unordered pairs. Conjugation induces the identity on the prime residue field. This includes every seventeen-site subset of $\mathbb Q(\sqrt{-3})$.

The [residue-graph argument](ramification.md) gives a ternary hierarchy. Every positive distance has a single level. In a hypothetical counterexample, the unique rare length $D$ is the Euclidean diameter by the planar diameter theorem. Every other length has at least eighteen pairs. There are at most eight distinct lengths, since there are 136 unordered pairs. The deepest occupied level consists entirely of $D$-edges, since every label there has degree at most two. Each earlier occupied level must have some parent containing all three residue children, since otherwise its own maximum supplies a second rare length.

Each nontrivial deepest parent is a diameter pair or a diameter equilateral triangle. If there is a triangle, there are no other nontrivial deepest parents. Indeed, any two diameter segments with disjoint endpoints must cross. Their four endpoints are extreme points of their hull, since the direction of a diameter is uniquely maximized at its associated endpoint. If the segments were opposite sides of the resulting quadrilateral, its two diagonals would have strictly larger total length, by splitting at their intersection and applying the triangle inequality. Another disjoint diameter segment would thus cross all three sides of the triangle in their interiors, which a line cannot do. Hence a partition just before the deepest split consists either of singletons and pairs, or of singletons and one triple.

## Necessary conditions for an earlier level

Consider a parent partitioned into child groups of sizes $s_1,\ldots,s_b$, with $1\le b\le3$. Its total number of edges at this level is $E=\sum_{i<j}s_i s_j$. For any fixed distance, the bipartite graph between two children contains no $K_{2,2}$. Indeed, if two sites in each child have all four cross-lengths equal, the perpendicular bisectors of the two segments contain the opposite segments. Their midpoints coincide. But division by two preserves the residue neighborhood of a child, so the two midpoints must lie in different children.

For positive integers $a,b$ let $Z(a,b)$ be the following upper bound on the number of edges of a $K_{2,2}$-free bipartite graph. For $e$ edges and $k$ vertices on one side write $e=kq+t$, $0\le t<k$, and put $P(e,k)=(k-t)\binom q2+t\binom{q+1}2$. This is the least possible sum of the binomial coefficients of the degrees on that side. Two vertices on the opposite side have at most one common neighbor. Thus $Z(a,b)$ is the largest $e\le ab$ satisfying $P(e,a)\le\binom b2$ and $P(e,b)\le\binom a2$. In particular the parent supplies at most $U=\sum_{i<j}Z(s_i,s_j)$ edges of any one length.

Every active parent needs at least $\lceil E/U\rceil$ labels. Two labels are additionally necessary when two children both have at least two sites, by the midpoint argument. They are also necessary if there are three occupied children and one has at least three sites: take three points in that child and one in each other child. The three cannot all lie on both same-radius circles about the other two.

Sum $E,U$ over the parents, obtaining $E_{\rm all},U_{\rm all}$, and let $b_0$ be the greatest parent lower bound above. For an earlier occupied level the integer number $h$ of distinct labels must satisfy

$$
 U_{\rm all}\ge18,\qquad
 \max\bigl(b_0,\lceil E_{\rm all}/U_{\rm all}\rceil\bigr)\le h\le\lfloor E_{\rm all}/18\rfloor .
$$

These are only necessary restrictions. The enumeration retains every hierarchy satisfying them.

## Enumerating the partitions of seventeen

Begin with the single block of size 17. To generate a possible earlier level replace each block of size $s$ by *every* nondecreasing partition of $s$ into one, two or three positive sizes. At least one parent must split three ways. Keep every allowed $h$ in the interval above, with total label count over all earlier levels at most seven. Sort all child sizes together for the next step. This forgets parent identities but preserves all possible next refinements. When two different groupings yield the same list of child sizes the program takes the union of their possible label counts. The block count strictly increases at each step. Finish by requiring one of the deepest partitions described above and adding its single diameter label.

The exact counts of surviving pairs consisting of a partition sequence and total number of labels are four with six labels, twelve with seven and six with eight. All have four occupied levels. In every surviving case the second level uses exactly two lengths and the third uses exactly one. The largest initial children have size nine, eleven or twelve. More importantly, in *every* possible grouping at the second step consistent with the surviving parent and child sizes, one parent has two children of size four. The program checks this last assertion by enumerating the groupings again, even without requiring their earlier numerical admissibility. [Complete integer verifier](eisenstein.py)

## Why two four-point children cannot fit

Each such four-point child splits at the third level. The surviving deepest blocks have size at most two. Thus the split is $2+1+1$ or $2+2$. The latter cannot have all four cross-pairs at one length by the midpoint obstruction. In the $2+1+1$ split the two singleton points are at a common distance $r$ from each other and from both members of the doubleton. Their two radius-$r$ circles meet in exactly those two members. The resulting four points are the union of two equilateral triangles on opposite sides of their common edge.

Only three points outside this four-site shape can see it at at most two distances. After a similarity its vertices are $(\pm\sqrt3,0)$ and $(0,\pm1)$. Subtract $x^2+y^2$ from the four squared distances of an observer $(x,y)$ to obtain $3\pm2\sqrt3x$ and $1\pm2y$. If both coordinates are nonzero, each pair has two values. For their union to have size two the two pairs would have to agree, contradicting their different sums. On the vertical axis the only possibilities are $y=0,\pm1$. On the horizontal axis they are $x=0,\pm1/\sqrt3$. The points $(0,\pm1)$ are original vertices, leaving three possible external observers.

The two four-site children are distinct and in one parent at the second split. Every distance between them belongs to that two-label level. All four sites of the second child would have to be among the three external observers of the first. This contradiction proves the theorem.

From this manuscript’s directory, run the following command using standard-library Python.

~~~sh
python -B eisenstein.py
~~~
