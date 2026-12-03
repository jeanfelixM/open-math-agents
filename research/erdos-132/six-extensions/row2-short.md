# Prime-power circular grids admit at most one noncentral exterior site

Let \(z,w\) be roots of unity generating a group of order \(m\). Consider the six sites \(z^i w^j\) for \(0\le i\le2\) and \(0\le j\le1\). Suppose these sites are distinct and determine seven different positive chord lengths. In any planar extension determining at most eight distances, let \(N\) count the sites off the unit circle other than its centre.

**Theorem.** If \(m\) is a prime power, then \(N\le1\), without an upper bound on the prime or its exponent. If \(m\le512\) is arbitrary, then \(N\le4\). Consequently a set with exactly the six prescribed sites on the circle has at most eight points in the prime-power case, and at most eleven for arbitrary \(m\le512\).

Write \(P\) for the product of primes up to 67 and let \(L=m/\gcd(m,P)\). For arbitrary \(m\) with \(L>132\), we also have \(N\le3\), strengthened to \(N\le1\) if \(6\nmid m\). The argument leaves mixed orders with \(m>512,\ L\le132\) and phases of infinite order for the broader six-site problem. [Six-family classification and pin equations](six-extensions.md)

## Exact reduction modulo a split prime

Write \(\zeta=e^{2\pi i/m}\), \(z=\zeta^a,w=\zeta^b\), with \(\gcd(a,b,m)=1\). There is at most one squared label \(\delta\) outside the seven old chord labels. A noncentral pin sees any label at most twice among the six anchors, by intersection of two circles. Hence it sees at least four old hits. Subtract the squared-distance equations at three distinct old anchors \(A,B,C\). The resulting linear system determines \(x,\bar x\) for its coordinate \(x\) in \(K=\mathbb Q(\zeta)\); its determinant up to sign is \((A-B)(B-C)(C-A)/(ABC)\).

Take a prime \(p\equiv1\bmod m\) and send \(\zeta\) to an element of order \(m\) in \(\mathbb F_p\). The six phases stay distinct, so each such trilateration denominator is a unit at the chosen prime. We may reduce every pin's coordinate pair modulo this prime. All the old labels also stay distinct and nonzero: \(2-u-u^{-1}=2-v-v^{-1}\) implies \(v=u\) or \(u^{-1}\), valid over both fields. Write the reduced coordinates as \(X,Y\); their formal squared distance to \((s,s^{-1})\) is \((X-s)(Y-s^{-1})\).

Three facts keep this necessary finite-field test valid in the presence of accidental residue equalities.

1. A noncentral pin cannot reduce to \((0,0)\), since it sees at least two different old labels and all six distances from the reduced centre equal one.
2. An off-circle noncentral pin cannot reduce to \(XY=1\). Indeed, one old hit would make \(X/s\) satisfy the same chord equation as a power of the chosen reduced primitive root, so \(X\) would lift to a specific \(m\)-th root \(q\). At every old hit of the pin, the actual squared chord from \(q\) to that anchor equals its prescribed true old label: reduction distinguishes **all** host chord labels. Three such anchors force the pin to equal \(q\).
3. Distinct noncentral pins in the same eight-distance set have distinct reductions. If \(\delta\) occurs, it is integral at the chosen prime, because all coordinates are. For a common noncentral reduction, at most two of the six anchor values can equal the residue of \(\delta\). Indeed, after multiplication by \(s\) the equation for \(s\) has degree at most two, and cannot be identically zero unless \(X=Y=0\). At the other four or more anchors both pins must have the same true old labels, giving identical coordinates. If no new label occurs, three anchors already suffice.

The matching \((z^i,z^iw)\), \(0\le i\le2\), contains a pair of old hits for every eligible pin. The three pairs are rotations of \(1,w\). Enumerate the \(7^2\) ordered old-label assignments \(f,g\) at the latter pair. Put \(X=1+u,\ Y=1+v,\ d=1-w,\ e=1-w^{-1}\), with \(w\) now in \(\mathbb F_p\). Then \(uv=f,\ eu+dv=h=g-f-de\), and
\[
     eu^2-hu+df=0 .
\]
There are at most two solutions. Rotate the resulting coordinates by the three powers of \(z\), retaining noncentral off-circle reductions with at most one new label among all six anchor distances. Points with no fresh residue count toward every choice of \(\delta\); those with one fresh residue count only toward its bucket. The maximum bucket size plus the first count bounds \(N\). This only tests distances to the anchors, so it remains an upper bound when further pin-to-pin constraints are imposed.

For enumeration one may apply any automorphism of \(K\) simultaneously to the phases and pins. These automorphisms commute with complex conjugation, so equalities, inequalities of labels, and the noncentral off-circle condition persist. Replacing \(w\) with \(w^{-1}\) merely rotates the six-site set. Thus one may take \(a\) to be its gcd with \(m\) and run through representatives of \(b\) under multiplication by signs and units fixing \(a\). Units modulo any divisor of \(m\) lift to units modulo \(m\), giving the stated normalization for \(a\).

| Orders tested | Orbit representatives | Bounds \(N=0,1,2,3,4\) returned by the sieve (counts) |
|---|---:|---|
| All \(6\le m\le512\) | 95,722 | 92,344; 3,158; 215; 4; 1 |
| All 126 prime powers in the finite test below | 25,551 | 25,282; 269; 0; 0; 0 |

These are counts of upper bounds. In particular a positive bound does not certify an extension.

## Why large prime powers need no enumeration

For each proposed pin choose a trilateration record from the [row-2 construction](projection.py). Its coordinates are rational functions of \(z,w\) regular at the specified phase pair. Its norm equation must vanish. Each mandatory palette product must also vanish; choose one vanishing equality in each such product. Identically zero equations impose no constraint. The support of every remaining polynomial in these individual equations has at most 67 monomials. Among all their supports, the set \(U\) of differences between exponents within a common support has 317 vectors and satisfies
\[
             \max_{r,s\in U}|\det(r,s)|=132 .
\]
The checker obtains both numbers from the actual row-2 equations, without expanding products of disjunctions.

Evaluate each chosen vanishing polynomial at \((\zeta^a,\zeta^b)\) and partition its terms into minimal vanishing subsums. Mann's theorem on rational relations between roots of unity shows that the ratio of any two monomial values in one subsum has order dividing the squarefree product of primes up to the number of terms. Therefore for their exponent difference \(r\) we have \(ar_1+br_2=0\bmod L\). [H. B. Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210)

Since \(\gcd(a,b,L)=1\), the map \(\mathbb Z^2\to\mathbb Z/L\) given by \((a,b)\) is surjective. Its kernel has index \(L\). Thus \(L\) divides any determinant of two exponent differences taken from these subsums, including differences from different pin records. If \(L>132\), all the differences have rational rank at most one. Choose a nonzero integer vector \((h,k)\) perpendicular to them. On the curve
\[
          (z t^h,w t^k),\qquad |t|=1 ,
\]
each subsum changes by just a common monomial factor and still vanishes. All chosen polynomial constraints therefore persist. The pin positions from the chosen records stay distinct, noncentral and off-circle on a neighborhood of \(t=1\), by their explicit rational formulas and the nonvanishing denominators. Each pin retains at most one new squared label against the anchors. This conclusion needs no persistence of distances between different pins.

The [generic pin count](supplement.md) gives at most three geometrically distinct such pins on any irreducible row-2 component, so \(N\le3\) when \(L>132\). For two different pins the [component catalogue](catalog-2.txt) must contain a rational irreducible component with at least two different seeds supporting this same curve. Exactly seven of its 112 polynomials have two or more seeds. Five of them are
\[
 w^2-w+1,\quad z^2-z+1,\quad z^2-zw+w^2,\quad
 z^2w^2-zw+1,\quad z^4-z^2+1 .
\]
The first four require a host phase of order six and the fifth a phase of order twelve. The other two polynomials are
\[
 z^2w+z^2+zw-z-w-1,\qquad z^2w+z^2-zw+z-w-1.
\]
Their exponent supports are noncollinear. A rational irreducible Laurent polynomial vanishing on a translate of a one-dimensional subtorus by roots of unity has collinear support: its absolute factor for that curve is a binomial in one primitive Laurent monomial, and all rational conjugates use the same monomial. Their product, up to a monomial unit, is the rational irreducible polynomial. Thus neither remaining component can contain our curve. If \(6\nmid m\), none of the seven is possible, proving \(N\le1\).

For \(m=p^e\), \(L=m\) when \(p>67\) and \(L=m/p\) otherwise. All prime powers with \(L\le132\) occur either below 513 or in the following list:
\[
529,\ 625,\ 841,\ 961,\ 1331,\ 1369,\ 1681,\ 1849,\ 2209,\ 2809,\
3481,\ 3721,\ 4489.
\]
The modular test gave \(N\le1\) throughout these finite ranges. This proves the theorem.

For the rare-distance question alone, the earlier ramified-prime argument already covers prime-power hosts once trilateration puts all sites in the cyclotomic field. The present bound restricts the cardinality of every eight-distance extension with the stipulated circle intersection, independently of multiplicities. [Ramified-prime criterion](../seven-rigidity/local-fields.md)

## Reproduction

From this manuscript's directory run `python -B row2-short.py 512` and `python -B row2-short.py powers` using standard Python. The commands verify the two histogram rows above. Run `python -B row2-short.py support` with SymPy to verify the exponent bounds and the seven multi-seed entries of the component catalogue. The underlying catalogue and its distinct-pin audit have their own replay in the [reproduction manifest](reproduction.md). [Checker](row2-short.py)
