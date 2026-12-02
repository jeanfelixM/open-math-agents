# Eight circular sites in a short angular progression

Let \(v\) lie on the complex unit circle, with multiplicative order greater than 16 or infinite. Consider any one of the following exponent sets \(I\).

- Eight consecutive integers.
- Eight of nine consecutive integers.
- \(\{0,2,3,4,5,6,7,9\}\).

**Theorem.** Suppose a planar set contains \(\{v^j:j\in I\}\), determines at most eight distinct distances, and has a noncentral point off the unit circle. Up to similarity it is one of exactly three sets, all with nine sites. They consist of \(1,v,\ldots,v^7\) and \(v^3+v^4\), where \(v=\exp(2\pi i h/18)\) for \(h=1,5,7\). The proof includes points in every direction from the centre.

## Squared distances along the progression

Put \(s=v+v^{-1}\), \(C_j=v^j+v^{-j}\), and \(\ell_j=2-C_j\). The recursion \(C_0=2,C_1=s,C_{j+2}=sC_{j+1}-C_j\) gives each squared chord as an integer polynomial. Distinct indices \(i,j>0\) give equal chords only if \(v^{i-j}=1\) or \(v^{i+j}=1\). The old chords therefore have indices \(1,\ldots,7\) for the consecutive core, \(1,\ldots,8\) for an interior hole in nine, and \(1,\ldots,7,9\) for the final core.

For any point \(P=(x,y)\), put \(A=1+|P|^2\) and \(d_j=|P-v^j|^2\). The complex expression \(d_j=A-\overline P v^j-Pv^{-j}\) gives

\[
 d_{j+3}=d_j+(1+s)(d_{j+2}-d_{j+1}),\qquad
 (2-s)A=d_2-sd_1+d_0 .
\]

Conversely, three assigned values at \(0,1,2\) fix the entire sequence. They must satisfy

\[
(4-s^2)(A-d_0)^2+
  \bigl(2(A-d_1)-s(A-d_0)\bigr)^2
 =4(4-s^2)(A-1).
\]

Indeed \(A-d_0=2x\), and the second squared expression is \(16(\operatorname{Im}v)^2y^2\). These equations recover a unique real point, when it exists, since \(\operatorname{Im}v\ne0\). Rotating the core permits the origin of the index to be moved to any selected run of three anchors.

In the two eight-label cases every pin-to-anchor distance must be old. Use three consecutive anchors and enumerate the \(8^3\) assignments of old labels. For an interior hole \(h\) in \(0,\ldots,8\), reversal allows \(1\le h\le4\), so anchors \(5,6,7\) always work. For the last core use \(2,3,4\).

In the seven-label case a pin may introduce one new value. The circle centered at \(P\ne0\) with that squared radius meets the unit circle in at most two sites. Mark the one or two outside-label anchors. If all hits are old, mark any one anchor and leave its hit unrestricted. Up to reversal, every marking leaves three consecutive old hits, with the single exception \(\{2,5\}\). In this exception take \(d_0,d_1,d_3\) as old hits and compute \(d_2=d_1+(d_3-d_0)/(1+s)\). Here \(s=-1\) would give \(v\) order three. For every double marking require the two marked distances to agree.

## The polynomial certificate

For each assignment [the verifier](recurrence.py) computes every required \(d_j\) by the displayed recursion and clears the denominators in the norm equation. It works in \(\mathbb Q[s]\). It discards assignments identically giving \(A=1,2\), the centre or a circular point. For the other assignments it replaces the norm polynomial by its squarefree part and intersects its zero set with each of the old-hit conditions

\[
                     \prod_{\ell\ {\rm old}}(d_j-\ell)=0 .
\]

Intersection takes a polynomial gcd after clearing denominators. A zero polynomial imposes no condition. The check handles identically zero norm equations by starting with the first nonzero remaining condition. It removes factors of the denominators, of the forbidden equations \(A=1,2\), and of \(\prod_{j=1}^{16}(C_j-2)\). The last product vanishes at a unit-circle step precisely when it has order at most 16. Thus all algebraic and transcendental real parameters under the hypotheses are covered.

| Core | Generic off-circle pin assignments | Surviving exceptional assignments |
|---|---:|---|
| Eight consecutive | 0 | One, with marks \(\{2,5\}\), old labels \((\ell_7,\ell_5,\ell_3)\) at \(0,1,3\), and \(s^3-3s-1=0\) |
| One interior hole in nine | 0 | None for each of the four hole positions |
| Positions \(0,2,3,4,5,6,7,9\) | 0 | None |

The exceptional equation says that \(v^3+v^{-3}=1\), so \(v^3\) has order six and \(v\) has order eighteen. For each such \(v\), the exact reconstruction is \(P=v^3+v^4\). Writing \(\beta=5-s^2\), its squared distances to the eight sites are

\[
      \ell_7,\ell_5,\beta,\ell_3,\ell_3,\beta,\ell_5,\ell_7 .
\]

The verifier checks these identities, the distinctness of \(\beta\) from all old labels, and \(|P|^2=\ell_8=2+s\) directly in the eighteenth cyclotomic field. Neither \(\ell_8\) nor \(\ell_9=4\) belongs to the eight-label palette. Thus the centre cannot join. Every additional circular point would have to hit at least one old length, since it can be at squared distance \(\beta\) from at most two anchors. It would then be another eighteenth root \(v^j\), \(8\le j\le17\). Each such index is eight or nine steps from an anchor, again impossible.

The eight-site circle is unique in a nine-site set, because two circles meet in at most two points. Its normalization leaves just circle isometries, and the eighteenth roots containing a given anchor on this circle form a unique regular eighteen-gon. After reflection the primitive steps have \(h=1,5,7\). The lexicographically least sorted anchor indices under the dihedral symmetries of this polygon are respectively \((0,1,2,3,4,5,6,7)\), \((0,1,3,6,8,11,13,16)\), and \((0,1,4,5,8,11,12,15)\). This yields the three distinct similarity classes in the theorem.

To reproduce the elimination and the exact exceptional configurations, run Python on recurrence.py from this directory.
