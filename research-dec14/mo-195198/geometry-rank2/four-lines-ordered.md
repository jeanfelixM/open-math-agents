# Four bad lines with strictly ordered absolute coordinates

This completes the other parameter range of [the four-line argument](four-lines.md), assuming the spectral and plane results stated there. There is no assumption on multiplicities, primitivity or torsion beyond (N).

**Theorem.** Under (N), if eventual fairness holds and the walk is asymmetric, the rank is two and at least **six** lines are bad.

The plane notes give rank two and at least four bad lines, in distinct conjugate pairs. Suppose there are exactly four bad lines. Normalize the two eigencoordinates of conjugation so one pair of shortest marks has absolute coordinates $(1,1)$. The preceding four-line argument rules out incomparable pairs of absolute coordinates, including equality of one coordinate. Thus choose the smaller pair for this normalization, and interchange the coordinates if necessary, so the two signed pairs are
$$
 t=(1,1),\quad v=(1,-1),\quad T=(a,b),\quad V=(a,-b),\qquad a>b>1.
$$
Here and throughout a sign change of an entire vector does not change its line. The first coordinate may now be either the ordinary cost or the coordinate negated by conjugation. Exactly one coordinate axis is allowed to carry a root, since the kernel of ordinary cost is forbidden. When discussing lengths on corresponding rays we may use the symmetry of the **signed** set of root vectors under either coordinate reflection. This holds because it includes a vector and its negative and is closed under conjugation. Signed here means that either stable orientation can be chosen. The original root set need not be invariant under inversion.

## Two forms of the shift argument

We use the first-row argument of [the preceding note](four-lines.md) on any nonzero row of transverse height strictly less than twice the minimum positive height. Two details will be important.

1. When there is no positive on-axis length below $2$ other than the mark at length $1$, any node whose distance from an extreme of such a row is strictly between $0$ and $2$ also has a partner exactly $2$ farther in from that extreme. Indeed, orient the axis from the chosen extreme toward the node, and put the extreme at coordinate zero. At $x$ with $0<x<2$ the $L$ lists agree, since every extra squared factor costs at least $2$ along the axis. At $x+2<4$ the only possible longer discrepant term starts with that $L$ and uses the one $H$ at the mark. Its top degree coefficient is nonzero, forcing the node at $x+2$. This formulation does not require the row to have width exactly two.
2. Let a cost on the plane be nonzero on every root, with the orientations making all costs positive. Write $M$ for the set of globally cheapest nodes, $D$ for the cheapest marks, and $m,d_0$ for the two costs. Whenever
   $$
   s+2u,\qquad s\in M,\quad u\in D,
   $$
   has a unique decomposition from $M\times D$, its **direction** must occur. Indeed below $2d_0$ the $L$ lists coincide and below $d_0$ the $H$ lists coincide. These matches identify distinct actual nodes at each of the vectors used in $M,D$ by (N). At total cost $m+2d_0$, a discrepant $L$ followed by a squared factor costs at least $2d_0+2m$. A path of at least two squared factors involving a discrepant $H$ costs at least that much as well. A longer discrepancy starting with a matched $L$ can therefore only consist of the displayed factors. Its nonzero leading jet contribution requires a singleton $L$ at the actual product or a singleton $H$ whose squared frequency is that product. Both lie on the displayed direction.

## Geometry

For a good line of positive slope $p$, the tie requirement reduces to $|1-p|=|b-ap|$. Thus the only possible off-axis good lines are those through
$$
 g=T+t,\quad f=T-t,\quad \bar g=V+v,\quad \bar f=V-v.
$$
Here a bar on a vector denotes coordinate reflection in the first axis, which may coincide with conjugation up to an overall sign. Put
$$
 A=(a+b)/2,\quad B=(a-b)/2,\quad C=A/(ab),\quad E=B/(ab).
$$
Then $A=B+b$, $a=2B+b$, $C+E=1/b<1$, $C-E=1/a>0$ and $0<E<1/2$. Let $r,s,w,u$ be the shortest positive lengths on $t,T,g,f$ respectively in the displayed units, initially allowing infinity for an absent good line. Thus $r,s\le1$.

In the basis $(T,-V)$ a row of positive second coordinate $j$ has first coordinate $(j/E)Q$ on a line of scaled parameter $Q$. The possibilities are

| Line | $t$ | $g$ | $f$ | $V$ | $v$ | $\bar g$ | $\bar f$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $Q$ | $C$ | $C+1$ | $C-1$ | $0$ | $E^2/C$ | $E^2/(C+1)$ | $E^2/(C-1)$ |
| first $j/E$ | $r$ | $w$ | $u$ | $s/E$ | $r C/E$ | $w(C+1)/E$ | $u(1-C)/E$ |

The axes have parameters $\pm E$. These formulas follow, for instance, from $t=C T-E V$. The full parameter range is $[C-1,C+1]$ since $E<C$ and $E<1-C$. The first positive row has height at most $E$, and needs a pair separated by $2$ in first coordinate. Its height must therefore be exactly $E$, with both extreme directions present. This yields
$$
 r=w=u=1. \tag{1}
$$

### The axis parallel to the first coordinate is absent

If the first coordinate is the one negated by conjugation, this is the forbidden axis. Otherwise take a shortest stable node on this axis of vector $(2z,0)$ and denote the actual node by $h$. Its value is negative real. In fact (N) implies reality since the conjugate has the same vector, and strict convexity excludes a positive nonunit real root or its inverse.

For the cost given by the second coordinate, the cheapest marks are $t,-v$. Their separation along the first coordinate is $2$. The good-line width inequality of [the report](report.md) gives $2z\le4$. Perturb the cost to $y-\epsilon x$. Then the cheapest node has vector $(-2z,0)$ and the cheapest mark is $t$. By item 2 the direction $(2-2z,2)$ occurs. All possible nonzero slopes in absolute value are at most $1$, so $z\ge2$.

At equality let $\tau$ be the actual node at $t$. Since $h$ is real negative and its log-modulus is four times that of $\tau$, the actual forced frequency is
$$
 \tau^2/h=-1/\overline\tau^{2}.
$$
Its vector is $-2v$. In this orientation the only stable node at $-v$ is $1/\overline\tau$, so a singleton $H$ cannot produce that frequency. Nor can there be a node with that negative frequency. To see the latter, keep $-v$ oriented this way but choose a cost close to the one vanishing on its line. The doubled-mark argument forces a node at $1/\overline\tau^{2}$. Any other frequency at the same vector must have equal local $L$ lists since at this cost only the singleton $H$ at the mark can balance a singleton $L$ discrepancy. A second such node would therefore be present in both stable lists, violating (N) on the side containing $1/\overline\tau^{2}$. This proves the asserted absence.

Let $H=t-v=(0,2)$ and let $z$ now denote the shortest length on this remaining axis, with $z=+\infty$ when absent. In the $(T,-V)$ table its parameter is $E$ and first $j/E$ is $za/B$, since $H=(T-V)/b$.

In the basis $(t,v)$ a row of positive height $j$ has first coordinate $(j/B)P$ on a line of parameter $P$. The complete table now is

| Line | $v$ | $T$ | $g$ | $f$ | $V$ | $\bar g$ | $\bar f$ | $H$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $P$ | $0$ | $A$ | $A+1$ | $A-1$ | $B^2/A$ | $B^2/(A+1)$ | $B^2/(A-1)$ | $-B$ |
| first $j$ | $1$ | $sB$ | $B$ | $B$ | $sA$ | $A+1$ | $A-1$ | $z$ |

Use (1) and $A-1>B$ here. The first positive height in this table is $h=\min(1,sB,z)$.

For reference, the cost given by the second coordinate $y$ is now nonzero on every root. The cheapest marks have coordinates $(\pm1,1)$, and the candidates for globally cheapest nodes, grouped by the first coordinate, are exactly
$$
 (\pm1,1),\quad (\pm sa,sb),\quad (\pm(a-1),b-1),\quad (0,2z). \tag{2}
$$
The last candidate is omitted when absent. The positive values of $|x/y|$ permitted by the direction list are exactly
$$
 1,\quad \frac{a+1}{b+1},\quad \frac{a}{b},\quad \frac{a-1}{b-1},
 \tag{3}
$$
in increasing order. In (2), a proposed mixed sum starting with first coordinate $X$ and adding $2$ can have a second decomposition only if the global minimum also has first coordinate $X+4$. For subtraction of $2$ the alternate first coordinate is $X-4$.

## Case 1. No shorter node on $T$

Suppose $s=1$. The $(t,v)$ table forces $B\le1$, since otherwise the only options in the minimum row are $v,H$ with separation at most $1$. Also $z\ge B$ since a lower $H$ would stand alone. Thus $h=B$.

We show that $t$ has no lengths in $(1,2)$. In the $(T,-V)$ table, any row of height $j=\lambda E$ with $1<\lambda<2$ requires a parameter difference $2/\lambda\in(1,2)$. The lines $V,v,\bar g$ are unavailable there, by $1/E>2$, $A/B>2$ and $(C+1)/E>2$. Among $C-1,C,C+1,E,E^2/(C-1)$ the only differences in $(1,2)$ are those of $C+1$ from $E$ or $E^2/(C-1)$. Indeed $E<C$ and $E^2/(1-C)<1-C$. The first difference gives $\lambda=2a/(a+1)<a$, but $H$ starts at $za/B\ge a$. The other gives $\lambda=2(ab-A)/(ab-1)$, which is less than the first possible value $(ab-A)/B$ on $\bar f$ since $ab-1-2B=(a+1)(b-1)>0$. Thus the row is empty, proving the gap on $t$.

At height $B$ in the $(t,v)$ table, $g$ is the right extreme and $T$ is one unit to its left. By item 1 there must be a point three units to the left of $g$. Among the available directions, $v$ could give it only if $B=1$ and $A=2$, contrary to $b>1$. The remaining option is $H$ with $z=B$ and $a=2$.

In (2) the two smallest types are now $f$ of cost $b-1$ and $H$ of cost $2-b$, both below $1$. If $f$ minimizes, adding $(-2,2)$ to $(1,b-1)$ yields $(-1,b+1)$ uniquely, contradicting (3). If $H$ minimizes, adding $(2,2)$ yields $(2,2+2z)$ uniquely, also contradicting (3). These statements include a tie.

## Case 2. A shorter node on $T$

Suppose $s<1$. Then $g,f$ and the three reflected directions $V,\bar g,\bar f$ cannot be in the first row in the $(t,v)$ table. The choice $v,H$ is too close. Thus the required separation must involve $T$.

* For $v,T$ one needs $sB=1$ and $A/B=2$. This gives $a=3b$, $s=1/b$, $z\ge1$.
* For $H,T$ one needs $z=sB$ and $sa=2$. This gives $a>2$, $s=2/a$, $z=1-b/a$.

In the first alternative the candidates (2) start with $(\pm1,1),(\pm3,1)$ and $(\pm(3b-1),b-1)$. When $1<b<2$ the last type alone minimizes. Its mixed sum $(3b-3,b+1)$ is unique and violates (3). When $b\ge2$, the sum $(5,3)$ from $(3,1)$ is unique, including at the tie $b=2$, and $5/3$ lies strictly between $1$ and $(3b+1)/(b+1)$. This contradicts (3).

In the second alternative the candidates (2) are
$$
 (\pm1,1),\quad (\pm2,2b/a),\quad
 (\pm(a-1),b-1),\quad (0,2-2b/a). \tag{4}
$$
The last type cannot minimize. Indeed it would require $a\le2b$, and its sum with $(2,2)$ would violate (3) unless the minimum included first coordinate $4$. This would require $a=5$ and $b\le2$, contradictory to $a\le2b$.

The first type cannot minimize either, since the second and last costs sum to $2$ and the last does not minimize. If the second minimizes, adding $(2,2)$ to $(2,2b/a)$ gives a direction strictly between the $t$ and $T$ directions. It is not $g$, since $sT+2t$ is parallel to $T+t$ only if $s=2$. Thus the minimum would have to contain first coordinate $6$, so $a=7$ and $b\le2$.

Otherwise the third type is alone at the minimum and $b<2$. The sum $(a-3,b+1)$ must obey (3) unless $a=3$, when there is a second decomposition. For $a>2$ and $a\ne3$, the positive value $|a-3|/(b+1)$ is smaller than $(a+1)/(b+1)$, so only $a=b+4$ is possible.

We dispose of these residual possibilities.

* If $a=7$ with $b\le2$, or if $a=b+4$ with $b<2$, then $a>3b$, $h=1-b/a>1/2$ and $B\ge2$. The row at height $1$ of the $(t,v)$ table contains $v$. The only available parameters after division by $B$ are $0,-1,A/B$, because $sA=1+b/a>1$ and the other first heights exceed $1$. Since $1<A/B<2$, these parameters do not contain a difference $2$, a contradiction.
* Suppose $a=3$, $1<b<3/2$. Again $h>1/2$. At height $1$, $v$ is present and the available parameters after division by $B$ are $0,-1,A/B,(A+1)/B,(A-1)/B$. Here $A/B>2$, $1<(A-1)/B<2$, and $1<1/B<4/3$. Thus no difference is $2$.
* Suppose $a=3$, $3/2\le b<2$. In the $(T,-V)$ table only $t,g,f$ can occur at heights strictly between $E$ and $2E$. In fact $s/E=2b/B>2$, $C/E=A/B\ge3$, $(1-C)/E=(ab-A)/B\ge3$, and $H$ starts at $2E$. Among $t,g,f$ there is no parameter difference strictly between $1$ and $2$, so those rows are empty. This gives the length gap on $t$ used in item 1. In the $(t,v)$ table, the row at $B$ lies below $2h$ since $h=2B/3$. The only eligible parameters are $A+1,A,A-1,-B$. The point $T$ is one unit left of the extreme $g$. Its forced partner three units left of $g$ is absent, since the gap from $g$ to $H$ is $a+1=4$.

This exhausts the two alternatives and proves the theorem.
