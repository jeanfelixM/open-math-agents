# Exact circumference for all real single-interval packings

For $h\ge2$, let $K_h$ be the smallest real $K>0$ for which some real $t$ makes the arcs $[rt,rt+r)\bmod K$, $1\le r\le h$, pairwise disjoint. The optimum is attained with integer $K$ and $t$. Explicitly,

$$
K_h=\begin{cases}
(3h^2+1)/4 & h\text{ odd},\\
3 & h=2,\\
30 & h=6,\\
3m^2+1 & h=2m,\ m\text{ even},\\
3m^2+4 & h=2m,\ m\ge5\text{ odd}.
\end{cases}
$$

For integer parameters these constants already occur in Scott Schubr's earlier determination of the least cyclic group order supporting a three-element $B_{h-1}$ set. The result here proves precisely why arbitrary real placements give the same optimum. Combined with the preceding infinite-set construction it determines the best upper-density guarantee obtainable by its arc-separation step. The [infinite-set proof](packed-sidon-blocks.md) gives endpoint $K_h^{-1/h}$ for $h\ge3$. The [earlier discrete theorem](https://research.luminaryoddities.org/least-cyclic-groups-three-four-element-bh-sets/v/1) and the [Wang–Yang extension theorem](https://arxiv.org/html/2611.01871v2#S1.Thmtheorem1) treat the two underlying questions separately.

## 1. Reduction to two inequalities per Farey interval

Write $\theta=t/K\bmod 1$ and $w=1/K$. For a difference $d$ between two positive summand counts, the strongest restriction comes from the two counts $h$ and $h-d$: their arc lengths dominate those of all pairs with the same $d$. Disjointness is therefore equivalent to

$$
(h-d)w\le\{d\theta\}\le1-hw,\qquad 1\le d<h. \tag{1}
$$

Here $\{x\}$ denotes the fractional part. The inequalities include their endpoints because the arcs are half-open. No admissible $\theta$ has denominator at most $h-1$.

Place $\theta$ in its interval $(a/u,b/v)$ between consecutive fractions in the Farey sequence of order $h-1$. Thus $bu-av=1$, $u,v<h$, and $u+v\ge h$. For any $x$ in this interval the smallest positive remainder $dx-\lfloor dx\rfloor$ over $1\le d<h$ is $ux-a$. The smallest remainder $\lceil dx\rceil-dx$ is $b-vx$. To see this, write the integer pair $(d,\lfloor dx\rfloor)$ in the unimodular basis $(u,a),(v,b)$. Its coefficients cannot both be positive since $u+v\ge h$. They cannot both be nonpositive since $d>0$. The linear functional $(d,j)\mapsto dx-j$ is positive on the left basis vector and negative on the right, and positive on $(d,\lfloor dx\rfloor)$. Consequently the first coefficient is at least one and the second is nonpositive, proving the first assertion. Interchanging left and right proves the second.

Under (1), adding $dw$ to $\{d\theta\}$ gives a number in $[hw,1-(h-d)w]$. Thus $\theta+w$ lies in the same Farey interval and $\{d(\theta+w)\}\ge hw$ for every $d$. Applying the preceding remainder bounds at $\theta+w$ and at $\theta$ reduces (1) to

$$
u(\theta+w)-a\ge hw,\qquad b-v\theta\ge hw. \tag{2}
$$

Conversely, (2) forces $\theta>a/u$ and $\theta+w<b/v$ since $u,v<h$. All floors are stable between those points, and the same minimum-remainder argument recovers (1).

The allowed interval for $\theta$ in (2) is

$$
\frac au+\frac{h-u}{u}w
\ \le\ \theta\ \le\
\frac bv-\frac hv w .
$$

Its endpoints coincide at the maximum $w$. The exact minimum circumference within this Farey interval and a corresponding shift are therefore

$$
K=h(u+v)-uv,\qquad t=ah+(h-u)b.
$$

Both are integers. The formula for $t$ uses $av+1=bu$. Every coprime pair $1\le u,v<h$ with $u+v\ge h$ occurs as the denominators of such an interval: select $0\le a<u$ and $1\le b\le v$ solving $bu-av=1$. Any fraction strictly between the two needs denominator at least $u+v$, by the same unimodular basis argument.

## 2. Minimizing over the denominators

Let $s=u+v$. For fixed $s$ the lower bound is $hs-\lfloor s^2/4\rfloor$, which increases for $h\le s\le2h-2$. When $h$ is odd, $s=h$ with consecutive $u,v$ achieves $(3h^2+1)/4$.

Take $h=2m\ge4$. For $s=2m$, write $(u,v)=(m-\delta,m+\delta)$ after ordering the pair. Then $K=3m^2+\delta^2$. If $m$ is even the smallest feasible $\delta$ is 1, since $m-1$ and $m+1$ are odd and differ by 2. If $m$ is odd and $m\ge3$, the smallest feasible $\delta$ is 2. In that case $m-2,m+2$ are odd and differ by 4, whereas $m-1,m+1$ are both even. The choice $\delta=0$ fails coprimality for $m>1$.

For $s\ge2m+1$, the lower bound is $3m^2+m$. Equality holds at the consecutive denominators $m,m+1$. Comparing the two cases gives the displayed formula, including $K_6=30$ instead of the $31$ from $s=6$. Finally $h=2$ has the sole Farey interval $(0,1)$, yielding $K=3$.

## 3. Relation to the earlier discrete result

For integer $K,t$, consider the three labeled marks $0,-t,1$ modulo $K$. Their lattice of modular relations is $\{(d,y):y-dt\equiv0\bmod K\}$. The three differences of multiplicities in an equal-length comparison are $(-d-y,d,y)$. Their positive entries add to $\max(|d|,|y|,|d+y|)$. They therefore come from two distinct labeled $(h-1)$-element multisets precisely when this maximum lies between 1 and $h-1$: pad each side with the same number of zero summands. Thus the absence of a lattice vector in the open hexagon means that the three marks are distinct and form a $B_{h-1}$ set. Schubr treated arbitrary three marks in a cyclic group, including those without a difference equal to 1 after normalization. His article is dated 26 November and its public edition 27 November 2026. Its constants agree with the entire table above. [Schubr's manuscript and source package](https://research.luminaryoddities.org/least-cyclic-groups-three-four-element-bh-sets/v/1)

## 4. Independent computation

The [exact LP checker](check_even_packing.py) works directly with all the inequalities in (1). In each feasible-parameter cell it fixes $j_d=\lfloor d\theta\rfloor$ and eliminates $\theta$ between *every* lower bound and *every* upper bound. With indices $d,e$, this requires

$$
K\ \ge\ \frac{hd+(h-d)e}{d(j_e+1)-ej_d}.
$$

The maximum of these quantities is the exact minimum within the cell. The checker verifies a witness directly at the global minimum. Across $2\le h\le40$ it examined 6,489 cells and 6,030,931 exact rational inequalities. It reproduced every value of the theorem.
