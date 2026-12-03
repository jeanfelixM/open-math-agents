# A sharp bound for sixteen one-parameter circle families

Take the six circular sites of a one-parameter family with seven chord lengths, in which the torsion coordinate is trivial or antipodal. If a planar set has at most eight distinct distances and exactly those six points on the circumference, its total size is at most **nine**. The bound is attained even when the generating phase has infinite order.

The [angular catalogue](width.md) gives sixteen such families, ten of torsion order one and six of order two. Generated cyclic groups of order at most 32 were [checked separately](rigid-six.md). They permit at most two noncentral off-circle sites and hence at most nine sites in total, allowing the centre. We prove the bound here for every other phase.

## A nine-point example

Put \(t=(1+i\sqrt{15})/4\). Take the six unit sites \(\{\pm t^{-1},1,\pm t,-t^2\}\) and add
\[
             (3-i\sqrt{15})/8,\quad (-3+i\sqrt{15})/8,\quad 3/2 .
\]
Their eight squared distances are \(1/4,5/8,3/2,17/8,5/2,27/8,15/4,4\). Only \(17/8\) is new. These values follow by subtracting rational coefficient pairs in the basis \(1,i\sqrt{15}\). Since \(t+t^{-1}=1/2\) is a rational noninteger, \(t\) is not a root of unity.

## Exact fiber calculation

Write \(s=t+t^{-1}\in(-2,2)\) and \(v=4-s^2\). A rotation and, if necessary, a reflection put each anchor at \((P_j/2,\sqrt v\,Q_j/2)\). The polynomials \(P_j,Q_j\) are the signed real cosine and sine recurrences evaluated at \(s\). In particular \(P\) starts with \(2,s\) and \(Q\) with \(0,1\), both with recurrence \(f_{j+1}=sf_j-f_{j-1}\). The sign records the antipodal torsion coordinate.

A noncentral off-circle site has an old length to at least four of the six anchors, since at most two can realize the one new length. The verifier selects triples covering all four-subsets and tries all \(7^3\) old squared-label assignments at each triple. Subtracting the three squared-distance equations leaves two linear equations for Cartesian coordinates \((x,y/\sqrt v)\). For anchors \(i,j,h\) with prescribed squared labels \(a,b,c\), put
\[
\begin{aligned}
 A&=P_i-P_j,&B&=Q_i-Q_j,& C&=P_i-P_h,&E&=Q_i-Q_h,\\
 D&=AE-BC,& X&=(b-a)E-(c-a)B,&Y&=A(c-a)-C(b-a).
\end{aligned}
\]
Then \(x=X/D,\ y=Y/D\), and \(N=Da+P_iX+Q_iY\) satisfies \(N/D=1+x^2+y^2/v\). This gives the polynomial norm test \(v(X^2-(N-D)D)+Y^2=0\). The six squared distances times \(D\) are \(N-P_jX-Q_jY\). Any two values outside the old palette must be equal. For each pair require the product of their mutual difference and all fourteen differences from old labels to vanish.

The [checker](trace-seven.py) takes rational polynomial gcds against these constraints, using the [one-variable elimination routine](../seven-variable/variable.py). It removes determinant zeros, central and circular positions, and \(t^m=1\) for multiples \(m\le32\) of the torsion order. These last cases generate precisely the small cyclic hosts considered separately. Every surviving irreducible factor is tested for a real root in \((-2,2)\); all coordinate and squared-distance equalities can then be checked in its quotient field. Gcd and divisibility cover every valid specialization because three distinct real circle sites always have nonzero trilateration determinant. No template in this group admits a generically valid noncentral off-circle position.

In the quotient field, merge identical coordinate pairs across triples. Include the centre, then test each candidate subset against both its anchor distances and its mutual distances. The test only allows one new squared label globally. At phases with no surviving factor the centre already gives the generic maximum of one additional site.

| Torsion order | Template numbers in the filtered catalogue, starting at zero | Largest compatible number of additional sites, including the centre |
|---|---|---|
| 1 | 0 through 9 | 1, 1, 1, 1, 1, 1, 1, 1, 1, 2 |
| 2 | 10 through 15 | 2, 2, 3, 2, 1, 2 |

Run the program with Python and SymPy. Passing template indices restricts the replay; \(\texttt{12 --witness}\) prints all the trace factors where the nine-point maximum is possible and a triple of compatible scaled coordinates for each. The largest figure in the table is achieved by the example above.
