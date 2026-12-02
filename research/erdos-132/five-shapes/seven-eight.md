# Five collinear sites with seven or eight lengths

**Theorem.** Suppose a planar point set determines at most eight distinct positive distances, and five of its collinear sites determine seven or eight distinct distances. At most eight sites of the set lie off their line. If exactly five sites are on the line, the entire set has at most thirteen sites.

In particular, these five-site patterns cannot occur in a 17-point counterexample to the finite part of Erdős #132. Such a counterexample has at most eight distances by pair counting, and at most five collinear sites by the preceding six-site classification. [Earlier six-site classification](../dec-finite/line-classification.md) · [Problem 132](https://www.erdosproblems.com/132)

## Real line shapes

Use the four successive positive gaps as coordinates. The ten distances are their ten interval sums. To cover the solutions with at most $k$ distinct distances, reduce the ten forms modulo a rational row-reduced basis of equality constraints. If there are $k+1$ distinct reduced forms, take the first $k+1$ and branch on every possible pair equality. An equation whose coefficients have one weak sign and are not all zero contradicts positivity. Otherwise add the equation and reduce again. Each added equation lowers dimension. Once at most $k$ formal sums remain, record the subspace. This elementary pigeonhole algorithm covers every real placement, including intersections of branches. [Branch implementation](../dec-finite/core_spaces.py)

For exactly seven distances this procedure has 17 terminal subspaces of dimension two with seven generic distances, together with isolated shapes after scaling. For exactly eight distances, 21 relevant subspaces have dimension two and five have dimension three. A terminal subspace with fewer than $k$ formal distances cannot achieve $k$ by specialization. In a dimension-two space the free gaps are two positive numbers. Fix the first to 1, let the second be $t>0$, and clear constant denominators. Each position and old length is linear in $t$. On shapes with exactly $k$ lengths no two distinct formal old lengths coincide.

## The one-parameter certificate

Represent a potential off-line point by $(x,h)$, where $h=y^2>0$. Each such position accounts for at most two sites. A new distance can hit at most two anchors. With seven old lengths there is room for only one new distance, so any pin must hit at least three anchors at old lengths. With eight it must hit all five. Choose two of its old hits, at anchors $a,b$, with lengths $u,v$. These choices determine $x$ and $h$ uniquely:

$$
2(b-a)x=u^2-v^2+b^2-a^2,\qquad h=u^2-(x-a)^2.
$$

The squared length to any other anchor $z$ has numerator

$$
N_z=(b-a)\{u^2+(z-a)(z-b)\}+(z-a)(v^2-u^2)
$$

over denominator $b-a$. It matches an old length $d$ precisely when $N_z=(b-a)d^2$. Two other sites have the same distance from the pin precisely when their numerators agree. For eight old lengths, all three remaining sites must match old lengths. For seven, either at least two of the three match, or at least one matches and the other two are equidistant. This exhausts the possibilities. Globally flat triangles with sides $b-a,u,v$ can be discarded. The resulting equality conditions are polynomials of degree at most three in $t$.

For each fixed pair of old hits, identity polynomials impose no restriction. Disjunction takes the union of possible irreducible factors, and conjunction takes their intersection, since an algebraic $t$ has just one minimal polynomial. An irrational value satisfying no nonzero polynomial is covered only by identities. Cubic and lower polynomials are factored by the rational-root test. Factors of one weak sign have no positive root. A factor colliding two old lengths is impossible on the exact-$k$ branch.

No seed is generically eligible on any of the 38 families. At a nonlinear irreducible factor, the largest numbers of distinct witnesses from the two chosen anchors are 12 in the seven-length case and zero in the eight-length case. Each eligible position is witnessed at least three times for seven lengths and ten times for eight. This gives at most four positions (eight plane sites) for all irrational specializations. For rational factors, substitute the parameter, discard non-increasing shapes, and normalize by similarity and reflection. Together with the isolated branches this leaves 42 and 12 rational shapes respectively. Direct rational enumeration of $(x,h)$ at every two-old-hit choice shows at most two off-line sites for seven and none for eight. The seven-length count fixes one common new squared label across the pins. [Polynomial conditions](one_parameter.py) · [Exact verifier](shape_certificate.py)

## The two-parameter certificate for eight lengths

Each of the five dimension-three subspaces has a four-site reflected subset. This can also be seen from its sole independent equality. If an equality compares two distances using four distinct endpoints, the endpoints are reflected in pairs about one midpoint. If it only states that three endpoints form a progression, it induces just one equality among the ten formal distances, leaving nine labels. Thus dimension three with eight labels forces the four-point reflection. Normalize its four members to $0,1,t,t+1$ with $t>1$. Write $w$ for the fifth site, with no restriction on its order. The eight old squared lengths are the squares of

$$
1,\ t-1,\ t,\ t+1,\ w,\ w-1,\ w-t,\ w-t-1.
$$

Require these squares to be distinct and nonzero. Here **every** pin hits both 0 and 1 at old lengths. Fix the squared lengths $U,V$ at these two sites. Its horizontal coordinate has $2x=1+U-V$, and $4h=4U-(1+U-V)^2$. For each of the three remaining anchors $z=t,t+1,w$, some old squared length $d$ must satisfy

$$
P_{z,d}(t,w)=U+z^2-z(1+U-V)-d=0.
$$

The verifier works in $\mathbb Q[t,w]$. For each of the three rows it takes the union of all irreducible factors of the eight polynomials $P_{z,d}$. A zero polynomial allows the whole row. It removes factors forcing $h=0$, a zero length, or a collision among the old squares. From the 64 possible ordered choices $(U,V)$, 56 retain a possibility; each has three restrictive rows. No seed has an irreducible factor common to all three rows.

To project to $t$, choose one factor per row. Two different factors depending on $w$ have nonzero resultant in $w$, and a simultaneous zero must annihilate this resultant, including any degree-dropping specialization. A factor depending on $t$ alone restricts $t$ directly. Identical factors impose no extra condition on this pair. Intersect the possible irreducible $t$-factors from all three pairs, unioning over all row choices. The sign of coefficients after $t\mapsto t+1$ discards factors without a root above one. The verifier retains 45 possible $t$-factors. Only $t-2$, $t-3$, and $t^2-t-1$ support six or more choices $(U,V)$. All other factors allow at most four, giving at most eight off-line sites.

At $t=2$ the old labels collide. At $t=3$ and $t=(1+\sqrt5)/2$, repeat the test directly over $\mathbb Q[w]$ or $\mathbb Q(\sqrt5)[w]$. For a seed, the gcd of the three row products contains every admissible $w$. Again discard factors forcing flatness or repeated/zero old labels. Nothing survives at $3$. At the positive golden-ratio root two irreducible quadratics in $w$ survive, each admitting only one ordered seed. Distinct signs of the pin's ordinate have already been allowed. This completes the eight-length case. [Bivariate resultant and specialized gcd certificate](reflected.py)

## Replay

From this manuscript’s directory, run the following commands. The first uses Python's standard library and helpers in the neighbouring six-site certificate. The second uses SymPy.

~~~powershell
python -B shape_certificate.py
python -B reflected.py
~~~

The proof uses the root factors as necessary conditions. Nonreal conjugates and negative heights can increase the provisional counts, so the resulting upper bounds apply uniformly to real point configurations. No assertion of sharpness for the thirteen-site bound is needed.
