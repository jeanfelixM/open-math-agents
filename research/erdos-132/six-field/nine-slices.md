# Nine-site field inheritance with five squared lengths in the field

**Theorem.** Let $X$ be a planar set of at least fifteen distinct sites, with at most eight distinct positive distances and at most four sites on any line. Fix a subfield $F\subset\mathbb R$ and a common scale. Suppose that nine sites have all their squared distances in $F$, and that at least five distinct squared distances of the **whole set** lie in $F$. Then every squared distance of $X$ lies in $F$.

In particular, at seventeen sites this covers every nine-site subset which already determines at least five distinct distances, by taking $F$ to be the field of its squared-distance ratios and setting one of its distances to one. The argument also covers a nine-site subset determining just four distances whenever its field contains a fifth squared length of $X$ in the same normalization.

## What each outsider sees

Choose any two of the nine sites as the unit baseline, rescaling squared distances by a member of $F^\times$. The nine are noncollinear. The usual coordinate argument puts them in $E=F+i\eta F$, where $0\ne\eta\in\mathbb R$ and $\eta^2\in F$. Indeed subtracting the squared distances to the two anchors puts each abscissa in $F$, and polarizing the remaining squares puts every product of two ordinates in $F$. Any nonzero ordinate can be used as $\eta$. The complex field $E$ has all squared norms in $F$. Set $C=X\cap E$. If $|C|\ge10$, the ten-site field-inheritance theorem already gives the result. Hence assume $|C|=9$ and take $y\in X\setminus E$. [Ten-site theorem](ten-sites.md)

For any one squared length, at most two sites of $C$ have that squared distance to $y$. Otherwise three distinct points on the same positive-radius circle are noncollinear. Subtracting their squared-distance equations solves a nonsingular linear system over $F$ for the abscissa of $y$ and for $\eta$ times its ordinate, which would give $y\in E$. The same subtraction shows that all sites of $C$ at an $F$-valued squared distance to $y$ are collinear: any noncollinear triple among them would again give $y\in E$.

There are at most three global squared labels outside $F$. Thus at least three core sites have $F$-valued squared distance to $y$, and at most four do. They lie on a uniquely specified line $L$. Every core site on $L$ has squared distance in $F$ to $y$. To see this, translate and divide by the displacement between two of these sites, preserving $E$ and multiplying all squared labels by the same element of $F^\times$. Now $L$ is the real axis. Its core sites have abscissae in $F$, and the two anchor equations put the abscissa $x$ of $y=x+ih$ and $h^2$ in $F$.

If $|C\cap L|=3$, the other six sites use all three non-$F$ squared labels, twice each. If $|C\cap L|=4$, the other five sites also use all three, with multiplicities $2,2,1$. Denote the fixed set of three non-$F$ labels by $T$. When comparing outsiders supported on the same $L$, use the same anchors and the same scaling for all of them.

## Each line supports at most one outsider

A core site outside $L$ has coordinates $(u,\eta b)$ with $u,b\in F$ and $b\ne0$. Let $w=\eta h+F$ in the $F$-vector space $\mathbb R/F$. It is nonzero, since $x\in F$ and $\eta h\in F$ would give $y\in E$. The squared distance to this core site, modulo $F$, is $-2bw$. Thus two core sites giving the same label must be on the same line parallel to $L$. Each pair of sites with the same label has mean abscissa $x$.

For each occupied parallel line of height $\eta b$ other than $L$, let $m_b$ be its number of core sites. When $|C\cap L|=3$, all $m_b$ are even. When $|C\cap L|=4$, exactly one $m_b$ is odd, and the five sites have slice sizes $(4,1)$, $(3,2)$ or $(2,2,1)$. In both cases an even slice exists, and every site on it is paired. Hence its mean abscissa fixes $x$ independently of the outsider.

Form a three-element multiset $B$ of nonzero elements of $F$ by including $b$ with multiplicity $\lceil m_b/2\rceil$. This counts the distinct labels used in that slice: every label there occurs twice, except for the single once-used label in the odd slice if one exists. Distinct slices have distinct label residues. Thus the multiset of the three elements $t+F$ for $t\in T$ equals $-2wB$, with multiplicity.

For a second outsider of height $h'$ supported on $L$, set $w'=\eta h'+F$. The identity $w'B=wB$ implies $w'=cw$ for some $c\in F^\times$ and $cB=B$. A nonzero real scalar permuting a finite multiset of nonzero reals is $1$ or $-1$. Negation cannot preserve a three-element multiset of nonzero reals, since its elements would come in opposite pairs with equal multiplicity. Therefore $w'=w$. Both $(\eta h)^2$ and $(\eta h')^2$ belong to $F$. If $\eta h'-\eta h\in F$ were nonzero, division of the difference of these squares would put their sum in $F$ too, contradicting $w\ne0$. This gives $h'=h$ and proves uniqueness.

## Counting parallel pairs

For each direction which supports an outsider, $C$ has just one parallel slice of odd size. In the case of three core sites on $L$, that odd slice is $L$. In the four-site case, it is the slice containing the unpaired site. The following table exhausts the partitions of nine with these constraints and with at most four sites per line. The final column is the sum of the binomial coefficients $\binom{s}{2}$ for the slice sizes $s$.

| Slice sizes | Possible supporting lines in the direction | Core pairs of this direction |
|---|---:|---:|
| $4,4,1$ | 2 | 12 |
| $4,3,2$ | 2 | 10 |
| $4,2,2,1$ | 1 | 8 |
| $3,2,2,2$ | 1 | 6 |

Each possible supporting line uses a budget of at least five unordered pairs, with the budget counted per direction. The total is $\binom92=36$. Consequently there are at most seven supporting lines, already proving the seventeen-site result by elementary counting.

For the stated threshold of fifteen sites, suppose six distinct supporting lines exist. A direction of either of the first two types covers all of $C$ with three parallel lines. Any transversal then holds at most three core sites, so at most one direction can be of either of those types. Nine noncollinear real planar sites determine at least eight distinct directions by Ungar's theorem. [Ungar, *2N Noncollinear Points Determine at Least 2N Directions*](https://doi.org/10.1016/0097-3165(82)90045-0)

If the six lines have six different directions, the table uses at least $6\cdot6=36$ pairs, leaving none for the two further directions. If two of the six lines are parallel, exactly five directions occur. The shared direction uses at least ten pairs and the other four use at least six each. Three further directions require at least three more pairs, exceeding 36. These alternatives exclude six supporting lines. Thus $X\setminus E$ can have at most five sites when $|C|=9$, whereas a set of order at least fifteen requires six. This completes the proof.
