# Fishburn's regular-polygon threshold for all sufficiently large orders

For $n\ge7$, let $f(n)$ be the largest integer $f$ such that every strictly convex $n$-gon with at most $\lfloor n/2\rfloor+f$ distinct positive intervertex distances has all its vertices among the vertices of some regular polygon. Similarities and the order of the containing polygon are unrestricted. Fishburn conjectured in 1995 that $f$ is unbounded, and gave the four upper bounds below using two concentric regular polygons. We prove that all four upper bounds are attained for every sufficiently large $n$. The threshold for small orders is a separate question. [Fishburn, Proposition 1 and Section 6, pp. 66 and 92–93](https://doi.org/10.1016/0925-7721(94)00020-V)

**Theorem.** For sufficiently large $n$, put $N_0=\lceil n/2\rceil$. The minimum number of distances among strictly convex $n$-gons whose vertices do not belong to any regular polygon is

$$
             d_*(n)=N_0+\lfloor N_0/2\rfloor-1 .             \tag{1}
$$

Consequently $f(n)=d_*(n)-\lfloor n/2\rfloor-1$. In particular $f(n)=n/4+O(1)$.

| $n$ | $d_*(n)$ | $f(n)$ |
|---|---:|---:|
| $4l$ | $3l-1$ | $l-2$ |
| $4l+1$ | $3l$ | $l-1$ |
| $4l+2$ | $3l$ | $l-2$ |
| $4l+3$ | $3l+2$ | $l$ |

## What the inverse theorem supplies

Let $X$ be the set of vertices, and $D$ its number of distances. The companion inverse theorem supplies the following input for $D\le n$ and all sufficiently large $n$. All sites except possibly one centre $o$ lie on $q\le Q$ concentric positive-radius circles around $o$, with $Q$ absolute. Moreover, at most $J$ distance labels occur on two different unordered pairs of positive radii, where $J$ is absolute. The latter follows from the bounded-rank circle theorem once a circle of size comparable to $n$ is known. Its small-cardinality exceptions have bounded $D$ and hence bounded $n$ in this application. All constants in the proof below are independent of $n$ and of the polygon. [Inverse theorem](../sharp/extremal.md) · [Bounded-rank proof and mixed radius-pair palettes](../continue-finite/large-circle.md)

We will construct a polygon showing $d_*(n)\le 3n/4+O(1)$, with the exact upper bound (1). For the lower bound we may therefore restrict to polygons with $D\le3n/4+O(1)$, where the implicit constant is fixed, for example $2$. This also ensures $D\le n$. For each positive radius let $n_i$ be its number of sites, and put $M=\max_i n_i$. For every occupied within-circle type, its distance palette has at least $(n_i-1)/2$ elements: pin one vertex and each positive chord length reaches at most two other sites on the circle. From a pin on any other positive radius the same two-neighbour bound gives at least $M/2$ labels to the largest circle. Include all $q$ within-circle types and all $q-1$ such cross types. The sum of their palette cardinalities overcounts at most $O(1)$, since only $J$ labels belong to multiple types, and there are at most $2Q-1$ types in this sum. Thus

$$
 D\ \ge\ {n-1-q+(q-1)M\over2}-O(1)
   \ \ge\ \left(1-{1\over 2q}\right)n-O(1),                 \tag{2}
$$

where $M\ge(n-1)/q$. In particular $q\ge3$ is impossible for sufficiently large $n$.

## One occupied radius

For sets assumed from the outset to lie on a circle, Momihara and Shinohara gave a sharp regular-polygon completion theorem using Kneser's addition theorem. The elementary small-difference bound below is sufficient here. The inverse theorem in the preceding section is what permits an arbitrary strict polygon as input. [Momihara and Shinohara, *Distance Sets on Circles* (2017)](https://doi.org/10.4169/amer.math.monthly.124.3.241)

We use a small-difference lemma on the circle group, in additive angle notation. For a finite nonempty angle set $T$ of cardinality $m$, put $G=T-T$. If $|G|<3m/2$ then $G$ is a subgroup. Indeed, for each $u=a-b\in G$, both $a-T$ and $b-T$ are in $G$, so their intersection has more than $m/2$ elements. This says that more than $m/2$ elements $z\in T$ satisfy $z-u\in T$. For $u,v\in G$, apply this assertion to $u$ and $-v$. Some $z\in T$ has both $z-u,z+v\in T$, giving $u+v\in G$. The finite symmetric set $G$ contains zero and is closed under addition, as claimed. Every finite subgroup of the circle is cyclic, and $T$ is contained in one of its cosets.

If $q=1$ and $o\notin X$, take $T$ to be the angles of the $n$ sites. Each positive chord length accounts for at most two nonzero differences, so $|T-T|\le2D+1$. If $X$ is outside every regular polygon then $|T-T|\ge3n/2$, and hence

$$
                           D\ge\left\lceil 3n/4-1/2\right\rceil.  \tag{3}
$$

For $n=4l,4l+1,4l+2,4l+3$ respectively, (3) reads $3l,3l+1,3l+1,3l+2$. Each value is at least the candidate in (1). If $q=1$ and $o\in X$, strict extremality of the centre places the other $n-1$ sites in an open semicircle: use a linear functional uniquely minimized at $o$. From the first of their angularly ordered vertices, chord length increases strictly with angular separation. This gives $D\ge n-2$, sufficient for large $n$.

## Two occupied radii

Write $m_1,m_2$ for the group sizes. By (2), $3n/4+O(1)\ge (n+M)/2-O(1)$, so $m_i=n/2+O(1)$ for both groups. The three palettes (two within types and one cross type) then each have at least $n/4-O(1)$ labels. Their sum is at most $D+O(1)$ by the mixed-palette input, so each has at most $n/4+O(1)$.

Let $T_i$ be the angle set of group $i$. The within palettes give

$$
                   m_i\le|T_i-T_i|\le n/2+O(1)=m_i+O(1).
$$

For large $n$ the small-difference lemma shows that $H_i=T_i-T_i$ is cyclic and $T_i$ misses only $O(1)$ sites of a coset of $H_i$. Write $N_i=|H_i|$. The cross palette bounds $|T_1-T_2|\le n/2+O(1)$, since a distance gives the cosine of the angle difference and has at most two inverse images. Each angular difference has at most $|H_1\cap H_2|=\gcd(N_1,N_2)$ representations between the two cosets. Hence

$$
 \gcd(N_1,N_2)\ge {m_1m_2\over |T_1-T_2|}\ge n/2-O(1).
$$

Both orders $N_i=n/2+O(1)$ are multiples of this gcd, and thus equal it for sufficiently large $n$. Write $N=N_1=N_2$ and $H=H_1=H_2$. The set $T_1-T_2$ is the entire difference coset $\alpha+H$. For each difference in that coset the two full cosets give exactly $N$ representations and only $O(1)$ are lost to deletions. If $\alpha+H$ and $-\alpha+H$ were disjoint, cosine would be injective on $\alpha+H$, and the cross palette would have $N=n/2+O(1)$ elements, a contradiction. Thus $2\alpha\in H$.

The centre $o$ is in the interior of the convex hull of each individual group: any coset of $N$ equally spaced directions with at most a fixed number of holes has maximum angular gap $O(1/N)<\pi$. Thus $o\notin X$ by strict convexity. If $\alpha\in H$, the two nearly full angular cosets agree. At a shared direction, the inner site belongs to the open segment from $o$ to the outer site, violating strict convexity. Hence the cosets are offset by exactly half the angular spacing modulo $H$. After a rotation and scaling the polygon therefore consists of subsets of two *alternating* concentric regular $N$-gons, of radii $1$ and $x<1$, with $O(1)$ omitted sites in total.

Put $\theta=\pi/N$. For some surviving inner site, both adjacent outer directions at angular distances $\pm\theta$ survive, since at most $O(1)$ of the $N$ choices can be spoiled. The segment between these two outer sites crosses the inner ray at radius $\cos\theta$. Since $o$ is interior to the outer hull and the inner site is strictly extreme, we have

$$
                             \cos\theta<x<1 .                 \tag{4}
$$

All three palettes of the two complete regular rings remain present. Every specified within-ring angular difference or cross-ring angular difference has $N$ ordered representatives in the complete rings; deletion of $O(1)$ sites destroys only $O(1)$ representatives per difference. Positive within-ring chords involve distinct endpoints. In particular $n\le2N$, so $N\ge N_0$.

## Counting the three complete palettes

Write $l=\lfloor N/2\rfloor$. The two within-ring lists are

$$
 O_j=2\sin(j\theta),\qquad I_j=xO_j,\qquad 1\le j\le l .
$$

The cross list is

$$
 M_j=\sqrt{1+x^2-2x\cos((2j+1)\theta)},
 \qquad 0\le j\le\lfloor(N-1)/2\rfloor .
$$

Each list is strictly increasing. Set $O_0=0$. We prove $O_j<M_j<I_{j+1}$ everywhere that $j+1\le l$, except for the comparison with $I_l$ at $j=l-1$ when $N$ is even.

Put $c=\cos\theta$ and $\psi=(2j+1)\theta$. For $x>c\ge\cos\psi$ the function $M_j(x)$ is strictly increasing. At $x=c$ the inner site at the intermediate angle is the midpoint of the two outer vertices with angular separations $2j\theta$ and $2(j+1)\theta$ from the outer pin. By the squared-distance midpoint identity,

$$
 M_j(c)^2={O_j^2+O_{j+1}^2\over2}-\sin^2\theta,\qquad
 M_j(c)^2-O_j^2=2\sin\psi\sin\theta-\sin^2\theta.
$$

For $j+1\le l$ one has $\theta\le\psi\le\pi-\theta$, so the last difference is positive. For the other comparison, $M_j(x)/x=\sqrt{1+x^{-2}-2x^{-1}\cos\psi}$ increases as $1/x$ increases through $[1,1/c]$. We have

$$
 c^2 O_{j+1}^2-M_j(c)^2
 =2\sin\psi\sin\theta+\sin^2\theta(1-O_{j+1}^2).
$$

If $2\theta\le\psi\le\pi-2\theta$, this is at least $\sin^2\theta(4\cos\theta-3)>0$ for large $N$. The remaining lower endpoint $j=0$ has $O_1=2\sin\theta\le1$ for large $N$, which also makes the difference positive. This proves $M_j<I_{j+1}$ in all asserted cases.

For even $N$, the terminal $M_{l-1}$ satisfies $O_{l-1}<M_{l-1}<O_l=2$, the upper bound following from $x<1$ and $\psi<\pi$. Moreover $O_{l-1}=2\cos\theta<2x=I_l<O_l$. Thus the only possible common value in the three lists is $M_{l-1}=I_l$. For odd $N$, the terminal value is $M_l=1+x>I_l=2x\cos(\theta/2)$. The preceding inequalities place all other values except $O_l$ at or below $I_l$, so only $M_l=O_l$ can give a coincidence. Consequently at least

$$
    2\lfloor N/2\rfloor+\lceil N/2\rceil-1
      =N+\lfloor N/2\rfloor-1
      \ \ge\ N_0+\lfloor N_0/2\rfloor-1
$$

distinct lengths occur. Together with the one-radius case, this proves the lower bound.

## Attainment

Fishburn's alternating-ring construction attains the upper bounds; the following choices give the required coincidence directly. Take $N=N_0$. For even $N$, choose

$$
                 x={\cos\theta+\sqrt{\cos^2\theta+3}\over3}.
$$

It solves $3x^2-2x\cos\theta-1=0$, equivalently $M_{l-1}=I_l$. For odd $N$, choose $x=2\cos(\theta/2)-1$, giving $M_l=O_l$. Both choices satisfy (4). In the odd case this follows from $2u-1-(2u^2-1)=2u(1-u)>0$ for $u=\cos(\theta/2)$. In the even case the displayed quadratic is negative at $x=\cos\theta$ and positive at $x=1$.

The two complete alternating rings are in strictly convex position. At every inner site its own radial functional exceeds that at each outer site because $x>\cos\theta$; at every outer site its own radial functional is uniquely maximized there as well. If $n=2N-1$, delete one vertex; the remaining vertices stay strictly extreme and every positive label survives, by the ordered representation count above. Each ring contains at least three surviving vertices for large $N$. Any circle containing the outer sites must be the outer circle itself, which contains no inner site. Hence these polygons do not lie among the vertices of a regular polygon. The preceding list count proves (1), including its rounding in every residue class. Fishburn's conjecture about unboundedness and the eventual value of $f(n)$ follow with the weak inequality in its definition accounted for by subtracting one.

## Equality outside a regular polygon

For sufficiently large orders, the attained alternating-ring examples are the only minimizers of \(d_*(n)\), up to similarity and the choice of which ring loses one vertex at odd orders. For the one-circle case (3) already exceeds (1), except possibly when \(n=4l+3\). In that residue, equality would give \(L=|T-T|\le6l+5\). Write \(H\) for the stabilizer of \(T-T\) and \(u\) for the number of \(H\)-cosets meeting \(T\). The stabilizer is finite and Kneser's theorem gives \(L\ge(2u-1)|H|\ge(2-1/u)n\). If \(u\ge3\), this exceeds \(6l+5\). If \(u=2\), then \(|H|\ge2l+2\) and \(L\ge6l+6\). Thus \(u=1\) and the polygon lies in a regular host. This application of Kneser to angles is also available in the circle classification. [Momihara–Shinohara, *Distance Sets on Circles*](https://doi.org/10.4169/amer.math.monthly.124.3.241)

The two-ring lower bound \(N+\lfloor N/2\rfloor-1\) strictly increases with \(N\). Equality forces \(N=N_0\) and the single terminal coincidence proved above, fixing \(x\) uniquely. There are exactly \(2N_0-n\) missing sites. When this is one, deleting an inner or an outer vertex gives inequivalent configurations. A circle different from the two original circles can contain at most four sites. Thus the two populous circles and their radius order are intrinsic to the configuration.

## The next distance level at odd orders

If $n=2l+1$ is sufficiently large, a strictly convex $n$-gon with exactly $l+1$ distances is a regular $(n+1)$-gon with one vertex removed or a regular $(n+2)$-gon with two vertices removed. Indeed, (1) puts the set on a regular host. Its angle set $T$ has $|T-T|\le2(l+1)+1<3n/2$, so its differences fill a cyclic group of order $N$. Its number of lengths is exactly $\lfloor N/2\rfloor=l+1$, giving $N=n+1$ or $n+2$. Conversely each listed subset occupies more than half its host group, hence realizes every group difference. This gives the sufficiently large odd-order case of the Erdős–Fishburn conjecture arising from their classification of 9-gons. [Erdős–Fishburn, *Convex nonagons with five intervertex distances*](https://doi.org/10.1007/BF00147368)

[Lean checks of the radius equations and the internal gap inequality](../sharp/Fishburn.lean) · [Independent pair-distance computation](../sharp/rings.py)
