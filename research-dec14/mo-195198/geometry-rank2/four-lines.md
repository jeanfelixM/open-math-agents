# Four bad lines with oppositely ordered coordinates

Use the hypotheses and notation of [the geometric report](report.md). In rank two conjugation is a reflection. For each conjugate pair of bad lines choose the representative shortest mark with positive coordinates in the two eigendirections, the first measured by ordinary stable cost and the second changed in sign by conjugation. No bad line is fixed, and both coordinates are nonzero. Assume precisely two such pairs. The following proposition has no integrality or simplicity hypothesis.

**Proposition.** The shortest marks cannot be $(1,\pm1),(a,\pm b)$ with $a\ge1\ge b>0$ and $a>b$ after rescaling the two coordinates. Equivalently, if there are exactly four bad lines, one pair must have both absolute coordinates strictly larger than the other.

## Ingredients

Call the smallest positive height relative to a bad mark $R$ by the name $h$, measuring along $R$ in units of its shortest mark. Every nonempty row of height $j$ with $0<j<2h$ contains a pair separated by $2R$, including one such pair from either extreme. Indeed every squared factor in the spectral expansion contributing to this row must lie on $R$, as explained at the end of [the report](report.md). Order the row by the coordinate along $R$ and orient $R$ to the right by a small perturbation. The first possible $H$ discrepancy on $R$ is at its shortest mark and is nonzero. At the leftmost node all $L$ lists match. At its translate by $2R$ only the one mixed discrepancy can accompany an unequal singleton. Its highest coefficient is nonzero. Reverse the perturbation for the rightmost node.

We also need a consequence for a row of width exactly $2R$. Suppose there are no nodes of positive length less than $2$ on $R$ other than the mark itself at length $1$. Then this row cannot have a node strictly between its extremes. In fact orient to the right, and let the left endpoint have coordinate zero. An interior node of coordinate $x$ with $0<x<2$ has equal $L$ lists, since any squared factor would already add at least $2$. At coordinate $x+2<4$ the only possible longer path with a discrepancy has its first node at $x$ and its sole $H$ factor at the mark. Again its leading coefficient is nonzero, but the row has no node beyond $2$.

## Coordinates and permissible slopes

Write
$$
 t=(1,1),\quad v=(1,-1),\quad T=(a,b),\quad V=(a,-b),\qquad
 A=(a+b)/2,\quad B=(a-b)/2.
$$
Thus $A=B+b$, $a=2B+b$, $T=A t+B v$ and $V=B t+A v$. For a positive direction of slope $p$, the only possible minimizing marks up to sign are $t,T$, since their reflected partners have strictly larger absolute cost $|y-px|$. A good direction needs a tie by the plane notes. Solving $|1-p|=|b-ap|$ under the present assumptions leaves only $p=(1+b)/(1+a)$ for $p>0$. Hence the only possible good lines are those through
$$
 g=t+T,\qquad \bar g=v+V,\qquad H=t+v.
$$
For each of $t,T,g,H$ write $r,s,w,z$ respectively for the ratio of the shortest vector on that ray to the indicated vector, taking $+\infty$ for an absent line. The conjugate ratios agree. We have $0<r,s\le1$.

Use the basis $(t,v)$ and consider positive height $y$. Each ray meets a row in a point with first coordinate $yq$, for a fixed slope parameter $q$. The following table gives all possibilities up to sign.

| Line | $v$ | $T$ | $V$ | $g$ | $\bar g$ | $H$ |
|---|---:|---:|---:|---:|---:|---:|
| $q$ | $0$ | $A/B$ | $B/A$ | $(A+1)/B$ | $B/(A+1)$ | $1$ |
| first height | $r$ | $sB$ | $sA$ | $wB$ | $w(A+1)$ | $z$ |

Use also the basis $(T,-V)$, and set $E=B/(ab)$. The analogous table is

| Line | $V$ | $t$ | $v$ | $g$ | $\bar g$ | $H$ |
|---|---:|---:|---:|---:|---:|---:|
| $q$ | $0$ | $A/B$ | $B/A$ | $(A+ab)/B$ | $B/(A+ab)$ | $-1$ |
| first height | $s$ | $rE$ | $rA/(ab)$ | $wE$ | $w(A+ab)/(ab)$ | $z/a$ |

For example $t=(A T-B V)/(ab)$ and $H=(T+V)/a$. Denote the two minimum positive heights by $h,h'$ respectively. In either table a conjugate of larger first height is ineligible for the minimum. The second table gives
$$
 \frac{2B}{a(1+b)}\le h'\le\min(1,rE,wE),
 \tag{1}
$$
using the maximum possible width $h'(1+(A+ab)/B)$.

## The interior range $b<1$

Here $h\le\min(1,B)$. Of the eligible directions $v,T,g,H$, only $v,g$ can form the required pair in the first table. Indeed the three differences among $T,g,H$ are $1/B,b/B,(1+b)/B$, all too small when multiplied by $h$. The difference between $v,H$ is $1$. Finally $hA/B<2$, since for $B\le1$ it is at most $B+b$ and for $B\ge1$ it is at most $1+b/B$. Consequently
$$
 h=r=\frac{2B}{A+1},\qquad w=\frac{2}{A+1}\le s\le1,\qquad A\ge1.
 \tag{2}
$$
Substituting in (1) gives $B\ge b(b+1)$ and $b A\le1$. In particular $h>1/2$. Otherwise $3B\le b+1$, hence $b\le1/3$ by the first inequality and $B\ge1-b\ge2/3$ by $A\ge1$, absurd.

The row of height $1$ in the first table contains $v$ at its left extreme. There must be a point with $q=2$. This gives $B=b$ or $B=b+1$. The first contradicts $B\ge b(b+1)$, so $B=b+1$, $A=2b+1$, $a=3b+2$ and $b\le1/2$. Now $r=1$, $w=1/B$. In the second table $t$ cannot belong to the minimum row since $w<r$. The pair needed there has to involve $g$, since $V,H$ alone have parameter difference $1$. Thus
$$
 h'=w E=1/(ab).
$$
The pair $g,V$ requires $A+ab=2B ab$, which reduces to $ab=1$ or $b=1/3$. The pair $g,H$ requires $A+B+ab=2B ab$, which reduces to $bA=1$ or $b=1/2$.

* If $b=1/3$, then $a=3$, $A=5/3$, $B=4/3$. The first table has a row at $4/3<2h$ since it contains $T$. A shift requires a difference $3/2$ among $0,5/4,4/5,2,1/2,1$. Only $2$ and $1/2$ work. But the first height of $\bar g$ is $w(A+1)=2$, a contradiction.
* If $b=1/2$, then $a=7/2$, $A=2$, $B=3/2$ and $h'=4/7$. The second table has a row at $1<2h'$ since it contains the mark on $V$. That row requires a difference $2$ among $0,4/3,3/4,5/2,2/5,-1$, which is impossible.

## The boundary $b=1$

Here $A=B+1$ and $a=2B+1$. The lower bound (1) is $E$, so $h'=E$, $r=1$ and the extreme directions $g,H$ both occur at this first height. Hence $w=1$, $z=B$, and $t$ lies strictly between them. The row has width exactly $2$.

In the first table $h=\min(1,sB)$. If $B>1$, both $g,H$ have first height $B>1$, so only $v,T$ are available, with parameter difference $1+1/B<2$. Thus $B\le1$. If $s<1$, then $T$ alone attains $h$, impossible. So $s=1$, $h=B$.

A vector of length $\lambda\in(1,2)$ on $T$ would give a row of height $j=\lambda B\in(B,2B)$ in the first table. Neither $V$ nor $\bar g$ can occur there, since their first heights are $B+1$ and $B+2$. The remaining parameter values are $0,1,1+1/B,1+2/B$. A difference $2/j$ must lie strictly between $1/B$ and $2/B$. The only possibility is $1+1/B$ between $v,T$ for $B<1$. This requires $j=2B/(1+B)<1$, whereas the first height of $v$ is $r=1$. Thus there are no such lengths on $T$. Since $s=1$, the width-two consequence at the start applies in the second table. It contradicts the interior point on $t$, completing the proof.
