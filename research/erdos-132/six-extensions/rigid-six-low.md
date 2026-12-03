# Six chords on a regular-polygon core give a sharp twelve-site bound

**Theorem.** Suppose a finite planar set with at most eight distances has exactly six points on a circle. Suppose these six are vertices of a regular polygon of order at most 32 and determine exactly six distances. Then the entire set has at most **twelve** points, and twelve is attained. The six points need not be angularly rigid. The order hypothesis is explicit.

Normalize the circle to radius one and identify its vertices with powers of $\zeta=\exp(2\pi i/m)$. Rotating one occupied vertex to $1$ and passing to the generated subgroup makes $m$ the conductor. The [exact standard-library checker](rigid-six-low.py) enumerates all masks containing exponent zero whose exponents together with $m$ have gcd one. It retains masks with exactly six unsigned cyclic gaps and takes one representative under dihedral symmetry. There are 822 representatives. The counts for $m=12,13,\ldots,32$ in order are

$$43,70,28,28,26,32,21,36,32,33,30,44,32,40,36,45,48,56,30,60,52.$$

No smaller conductor contributes. All counts concern these six-chord masks alone.

## Enumerating observers

Call a squared chord in the core *old*. An off-circle, noncentral observer sees any individual distance at most twice, by circle intersection. Only two new distances are available, so at least two distinct anchors have old distances to the observer. For each of the 15 pairs of anchors $a,b$ try all 36 assignments of old squared lengths $A,B$. Put $g=b-a$, $D=|g|^2$, $U=A+D-B$. The two circle intersections, when real, are

$$p=a+g\left(t\pm i\sqrt{A/D-t^2}\right),\qquad t=U/(2D).$$

The pair of assigned anchors is unrestricted. In particular two hits suffice even if they have the same old value. An on-circle solution of the first old-distance equation has to be one of the two regular-polygon vertices at that chord from $a$. These and the centre are removed from the noncentral list by the separation test below, before any possible centre is counted separately.

## Exact separation of possible positions

For every candidate $p$, the number $2Dp=2Da+g(U\pm\sqrt{U^2-4AD})$ is an algebraic integer in a quadratic extension of $K=\mathbb Q(\zeta)$ or in $K$ itself. Under every embedding, $a,b$ remain roots of unity and $A,B,D$ remain real squared chords in $[0,4]$. Hence $|g|\le2$, $|U|\le8$ and $|U^2-4AD|\le64$. In particular every conjugate of $2Dp$ has absolute value at most 40.

For a second candidate $p'$ with denominator $D'$, the algebraic integer $N=2DD'(p-p')$ has degree at most $4\varphi(m)$ and all conjugates have absolute value at most $320$. If $N\ne0$, its nonzero integral norm has absolute value at least one, so

$$|p-p'|\ge [32\cdot320^{4\varphi(m)-1}]^{-1}.$$

The same estimate holds against any polygon vertex or the centre by taking $D'=1$ and $|2D'p'|\le2$. Thus a coordinate-box hull whose diameter is strictly smaller than this lower bound contains at most one true candidate. This avoids assumptions about approximate radical equality or numerical conditioning at a tangency.

## Interval and palette checks

With $d=32\cdot320^{4\varphi(m)-1}$ the checker uses dyadic scale $S=2^{2\,\mathrm{bitlength}(d)+160}$. All endpoints are integers in units of $1/S$. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ supplies the initial angle. The arctangent series and the sine and cosine series have decreasing positive alternating terms in their respective arguments. The code rounds every elementary operation outwards and, on reaching an omitted term bounded by one grid unit, encloses the remainder by one such unit in either direction. Complex multiplication then encloses all polygon vertices. The square-root endpoints use integer square roots and outward rounding. A squared radicand with negative upper endpoint is impossible; a negative lower endpoint is truncated to zero. A tested denominator must have positive lower endpoint.

Each pin box is tested against its six anchor distances. A squared-distance interval is certainly new only when disjoint from all six old intervals. Assign all certainly-new intervals in a test to the connected components of their union on the real line. Equal true values land in the same component, so the component count is a lower bound for the number of new values. The code can reject a box requiring three. It combines boxes only when twice their hull's largest coordinate width is strictly below $\lfloor S/d\rfloor$ grid units. It then **recomputes** observations from the whole hull, which also handles extraneous interval candidates conservatively. An initially unmerged box is required to meet the same diameter test.

For simultaneous observers, compute the interval components across all the surviving boxes. Each box requires a set of at most two components. A possible ensemble's union of requirements has size at most two. It is the union of at most two of the observed sets, including the case of one set or the empty requirement. Enumerating all of these unions bounds the number of simultaneous off-circle noncentral points by six. For each such union the verifier tests every subset of its boxes which could improve the maximum and adds intervals for all pair distances. It separately tests inclusion of the centre by adding its squared distance one to the anchors and its distances to the pins. Component counting is repeated after adjoining these intervals. Different sites use distinct boxes since no hull can contain two sites. Consequently every actual configuration occurs in a tested subset or is already below the current bound.

The maximum number of *additional* sites, with the centre allowed, is at most six at $m=12$, at most two at $m=18$, and at most three at $m=24,30$. At all remaining orders in the table the first palette test gives at most one noncentral site, hence at most two additional sites. Run `python -B rigid-six-low.py` to replay the masks, enclosures, subset tests and exact attainment check. No floating-point decisions enter this program.

## Attainment

Take regular dodecagon exponents $0,1,2,4,5,6$. Adjoin the centre and

$$\left(\pm\tfrac12,\tfrac{\sqrt3-2}{2}\right),\qquad
\left(\pm\tfrac{\sqrt3-1}{2},\tfrac{\sqrt3+1}{2}\right),\qquad (0,\sqrt3).$$

Exactly six sites are on the chosen circle. The complete squared-distance histogram, calculated in $\mathbb Q(\sqrt3)$, is

| Squared distance | $1$ | $2-\sqrt3$ | $4-\sqrt3$ | $2$ | $3$ | $2+\sqrt3$ | $4$ | $4-2\sqrt3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Unordered pairs | 18 | 12 | 12 | 6 | 6 | 6 | 3 | 3 |

The core determines six of these labels and the twelve sites determine eight. The checker verifies all 66 pairs by integer coefficient arithmetic.
