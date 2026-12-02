# Eight sites with antipodal pairs in successive directions

On the unit circle let \(v=e^{i\theta}\). Consider the following three eight-point cores: the four pairs \(\{\pm1,\pm v,\pm v^2,\pm v^3\}\), or the three pairs \(\{\pm v,\pm v^2,\pm v^3\}\) together with \(1\) and one chosen sign of \(v^4\). Assume \(v\) has infinite order or order greater than 16. Lower orders lie on a regular polygon of order at most 32 after including the antipodes.

With at most eight distances in the entire set, neither of the three-pair cores admits a noncentral off-circle site. The four-pair core admits one only when
\[
            |2\cos\theta|=1/2\quad\text{or}\quad 3/2.
\]
In each case there are two possible noncentral sites. They are negatives of one another and can occur together. The centre cannot join either. Thus if exactly eight sites lie on the circle, this branch has at most ten sites when a noncentral site lies off it.

## Exact elimination

Write \(s=v+v^{-1}\), \(C_0=2,\ C_1=s,\ C_{j+2}=sC_{j+1}-C_j\). The old squared distances are \(4\) and \(2\pm C_j\) for \(1\le j\le3\), with one additional value \(2\mp C_4\) in the three-pair case. Under the order hypothesis they are distinct: a collision of chord lengths equates two signed phase ratios up to inversion and forces \(v^a=\pm1\) with \(1\le a\le8\). For a pin \(p\), define
\[
 B=2(1+|p|^2),\qquad X_j=2(pv^{-j}+\overline p v^j).
\]
Twice the squared distance to \(\epsilon v^j\) is \(B-\epsilon X_j\). The sequence \(X_j\) satisfies the same recurrence as \(C_j\). At two adjacent indices its values obey
\[
 X_j^2+X_{j+1}^2-sX_jX_{j+1}=2(4-s^2)(B-2).
\]
This follows by resolving \(p\) into real and imaginary coordinates in the two directions. Conversely those two projections uniquely determine \(p\) for fixed \(v\) with \(|s|<2\).

For the three-pair cores all pin distances must be old. For four pairs, at most one length can be new and at most two of the eight sites can realize it with the pin: two distinct circles meet in at most two points. Choose a full pair with both hits old and an adjacent index with at least one signed old hit. Such a choice always exists: if the missed sites occupy different pairs, each pair has an old hit; if they occupy the same pair, the other three full pairs include adjacent ones. In either case choose the anchor from the script's finite list.

Let \(d,h\) be the old squared distances to \(v^j,-v^j\) and \(u\) the old hit to the signed adjacent site \(\epsilon v^k\). Then \(B=d+h,\ X_j=h-d,\ X_k=\epsilon(B-2u)\). These are polynomials in \(s\) with rational coefficients. Substitute them in the displayed norm identity. When the resulting polynomial is nonzero, its irreducible factors contain all possible parameters. For each factor \(f\), compare the complete list of twice-squared distances in the field \(\mathbb Q[s]/(f)\). Remove parameters of order at most 16 and the cases \(B=2,4\) for the centre and circumference.

When the norm identity holds identically, first test the number of new labels over \(\mathbb Q(s)\). If that count exceeds the allowance, it can decrease under specialization only when two distinct polynomials from the combined old and pin lists become equal. The checker enumerates every such difference factor. Hence it tests transcendental parameters and all real algebraic specializations. The only other surviving real roots, \(s=\pm3\), fall outside the cosine range. [Exact checker](pins.py)

For the two positive admissible values one possible \((B,X_0,X_1)\) is respectively \((11/4,9/4,3/2)\) and \((9/4,5/4,1/2)\); negate both projections for the second site. Their additional squared lengths are \(17/8\) and \(11/8\) respectively. The squared separation of opposite pins is an old length in both cases. Adding the centre would increase the distinct-length count to ten. Changing \(v\) to \(-v\) preserves the four antipodal pairs, so this also realizes the negative values of \(s\).

No ninth site can be added to the main circle in these cases. Here \(v\) has infinite order, since \(v+v^{-1}\) for a root of unity is an algebraic integer and the two displayed rational values are not integers. A new circular site must realize at least one old chord to the eight original sites: a single new distance can meet at most two of them. The old chord ratios give the site the form \(\pm v^k\). If \(k\notin\{0,1,2,3\}\), choose \(j\) in this set with \(|k-j|\ge4\). The distances to \(\pm v^j\) now yield two genuinely different new values \(2\pm C_{|k-j|}\) by infinite order. This would exceed the palette. Thus the ten-site maximum in this branch has exactly two similarity classes, distinguished by the ratio of squared pin radius to squared core radius, \(3/8\) or \(1/8\). Run `python -B pins.py` from this directory.
