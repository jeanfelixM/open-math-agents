# Five collinear sites with five distances

**Theorem.** A planar set of at least 17 sites and at most eight distances cannot contain five collinear sites that themselves determine exactly five distances. Combined with the separate classification for four old distances, this covers every five-site line core with at most five lengths. The same short progression enumeration below gives the unique four-distance core directly. [Five-term progression classification](five-term.md)

Write $A$ for the five coordinates. When there are five positive lengths, $|A-A|=11=3|A|-4$. The $3k-4$ theorem applied to $A,-A$ puts $A$ in an arithmetic progression of at most $11-5+1=7$ terms. Its passage from integer to real coordinates by a finite additive model is detailed in the six-collinear note. Up to similarity and reflection the only possibilities are $(0,1,2,3,5),(0,1,2,4,5),(0,2,3,4,6)$. All three are obtained by going through five-element subsets containing zero of $\{0,\ldots,6\}$, discarding common factors and identifying reflections. The same enumeration for four lengths gives $(0,1,2,3,4)$. If the core's line contained a sixth site, the earlier theorem would already cap a noncollinear set at twelve. A collinear 17-site set itself has at least 16 distances. [Grynkiewicz, Theorem A](https://arxiv.org/abs/1911.12858) · [Real-coordinate reduction and six-site theorem](../dec-finite/line-classification.md)

Let $O$ denote the five old squared lengths. At most three new squared labels can occur between a new site $(x,y)$ and the five old ones. If any observation is old, two old observations determine $x,y^2$ by subtraction. If exactly one is old then the other four observations must include a repetition, so $x$ is one of the finitely many anchor-pair midpoints. The one known old observation determines $y^2$. Enumerate both possibilities with $y^2>0$. If all added sites are of this kind, enumerate the unions of their new-label sets of size at most three. The number of signed sites compatible with any one such union is an upper bound even without enforcing the mutual distances of those sites.

If some site observes no old length, the abscissa $b$ again is a midpoint. Five distinct line sites cannot all lie on fewer than three circles about the observer, because each circle meets a line at most twice. Thus exactly three new labels occur, and their full list is $t+j^2-2bj$ over $j\in A$, discarding repetitions, with $t=x^2+y^2$. Adding $O$ gives the entire eight-value spectrum. For any candidate observer and two anchor positions $a,c$, choose its two proposed squared observations $u,v$ from this affine list. Its squared observation at another site $j$ must equal

$$\frac{(c-j)(u-a^2)+(j-a)(v-c^2)}{c-a}+j^2.$$

If this affine polynomial in $t$ is not identically one of the eight labels, matching it gives finitely many rational parameter values. Intersect the permissible root sets for all remaining anchors; include every such exception. Away from the finite exceptions the checker bounds the signed pin count by twice the number of ordered endpoint-observation choices that work by polynomial identities. Universally zero heights are discarded. At each exceptional parameter test all pairs $u,v$ at the first two anchors and all three remaining distances explicitly. At no point does the number of available added sites reach twelve.

| Core | Finite old-observing unsigned pin candidates | Moving-palette midpoint choices | Distinct positive exceptional palettes | Maximum signed sites in a finite case |
|---|---:|---:|---:|---:|
| $0,1,2,3,5$ | 164 | 2 | 13 | 10 |
| $0,1,2,4,5$ | 161 | 2 | 11 | 10 |
| $0,2,3,4,6$ | 173 | 1 | 2 | 8 |

The same program checks three further six-distance cores: $0,1,2,3,6$, $0,1,2,4,6$ and $0,2,3,4,7$. At this budget a zero-old-hit site is impossible. The largest numbers of compatible signed added sites are $4,4,2$, respectively. These three computations make no claim about other six-distance cores. Reproduce the table with `python -B fixed_five.py`. [Exact fixed-core certificate](fixed_five.py)
