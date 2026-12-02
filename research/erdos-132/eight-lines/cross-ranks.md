# Which distances are guaranteed to be rare on two lines?

Partition \(n\) distinct Euclidean planar sites into two nonempty sets \(A,B\), each on a different straight line. List the *distinct* distances between \(A\) and \(B\) from largest to smallest. All multiplicities below count unordered pairs in the **entire** configuration, including pairs on either individual line.

* If the lines are parallel, each of the largest \(\lfloor n/4\rfloor\) cross-distances occurs on at most \(n\) pairs. The fraction \(1/4\) is sharp: for every \(n=4q\) with \(q\ge2\), the cross-distance of rank \(q+1\) can occur on \(n+2\) pairs.
* At an arbitrary angle, each of the largest \(\lfloor(n+1)/8\rfloor\) cross-distances occurs on at most \(n\) pairs, also allowing a site at the intersection. In each statement there are enough distinct cross-distances: a site in the smaller row has at least \(\lceil\max(|A|,|B|)/2\rceil\) distances to the other row.

In particular, for every \(n\ge5\), a set of \(n\) points covered by two straight lines determines **at least two distinct distances** each occurring on at most \(n\) unordered pairs. Two guaranteed ranks suffice from fifteen sites onward. The smaller orders follow by classifying distances along the longer row and using the six-site theorem of Erdős and Fishburn. [Small-order proof and exact computations](audit.md)

The earlier two-parallel-line theorem bounds the *number* of rare distances by \(n-\exp(O(\log n/\log\log n))\) for large \(n\). [Earlier counting theorem](../dec-rows/rows.md) · [Erdős #132](https://www.erdosproblems.com/132)

## The largest distances on any number of lines

There is a shorter bound when we order **all** the positive distances. If \(X\) is covered by \(q\) arbitrary straight lines, the \(k\)-th largest distinct distance in \(X\) has at most
\[
                         (2q^2-q)k
\]
unordered realizations. Thus each of the top \(\lfloor\eta n/(2q^2-q)\rfloor\) distances has multiplicity at most \(\eta n\), for \(0<\eta\le1\). Enough labels occur: the largest of the \(q\) rows alone gives at least \(\lceil n/q\rceil-1\) different distances, which suffices for \(q\ge2,\ n\ge2\) whenever the integer guarantee is positive. For \(q=1\) use the smaller of the stated count and the number of attained lengths.

Assign each site to exactly one line that contains it. For each pair of rows, every site incident to the label on either row must be among its first \(k\) or last \(k\) sites. In fact distance to a fixed partner strictly increases in at least one of the two directions along the line. Moving through \(k\) sites in that direction would give \(k\) different larger distances. Each of the at most \(2k\) eligible sites on one row has at most two partners on the other, giving at most \(4k\) edges per pair of rows. In a single row, the initial endpoints of edges of this length have distinct coordinates. Pair the smallest initial endpoint with all the other terminal endpoints to obtain one fewer distinct strictly larger distances than there are edges. At most \(k\) such edges occur. Summing \(qk+4k\binom q2\) proves the bound, including intersections of supporting lines. The cross-rank results below guarantee lengths that may be outranked by many distances internal to the rows.

## A sharp quarter on parallel lines

Take the cross-distance of rank \(k\). Write \(h>0\) for the separation of the lines, \(t\ge0\) for the corresponding horizontal separation, and \(r=\sqrt{t^2+h^2}>t\). Horizontal coordinates identify \(A,B\) with real sets. There are exactly \(L=k-1\) larger distinct absolute cross-differences. Let \(e\) count the cross-pairs at horizontal separation \(t\).

On each individual line, edges of length \(r\) form disjoint chains with step \(r\), including isolated vertices. Let \(c_A,c_B\) denote their numbers and \(c=c_A+c_B\). There are exactly \(n-c\) within-row pairs at the chosen length. Thus \(r\) is rare precisely when \(e\le c\).

Among pairs with signed difference \(t\), matching endpoints increase in the same order. Fix the smaller coordinate in the first such matched pair on the left side of the equation. Pairing it with the other endpoints on the right gives as many distinct larger differences as there are remaining matches. Thus there are at most \(k\) matches for each sign, including the analogous argument at \(-t\) by reversing roles. Consequently \(e\le2k\).

If a row, say \(B\), has horizontal span at most \(t\), then \(c_B=|B|\). At most \(2|B|\) cross-edges occur. Each of the intervals containing \(B-t\) and \(B+t\) has length at most \(t<r\), so each chain in \(A\) meets each interval at most once. Accounting for the two possible signs gives \(e\le2c_A\), also for \(t=0\). Hence \(e\le2\min(c_A,|B|)\le c\).

Assume now that both spans exceed \(t\). If the two closed coordinate intervals are not strictly nested at both ends, either one row has a site weakly to the left of the entire other row, and that other row has a site weakly to its right, or the same holds after interchanging or reversing the rows. Viewed from an exterior endpoint, all points of the other row at horizontal separation at most \(t\) lie in one interval of length \(t\), contributing at most one per chain. The farther sites have distinct gaps and number at most \(L\). Applying this observation in both directions gives \(n\le c+2L\). This argument applies whenever the left and right ends of the two intervals are ordered in the same direction, including ties.

In the remaining case one coordinate interval strictly contains the other. Choose \(x\) so both \(x\) and \(x+t\) lie strictly inside the shorter interval. Use tails below \(x\) and above \(x+t\) on each row. Differences from the lower \(A\)-tail to the upper \(B\)-tail all exceed \(t\), and their number of distinct values is at least the sum of those two tail sizes minus one: walk through the upper coordinates with the highest lower coordinate fixed, then through the remaining lower coordinates in decreasing order with the highest upper coordinate fixed. The same holds with the rows exchanged. Each estimate is at most \(L\). Adding gives a total of at most \(2L+2\) tail sites. The middle interval has length \(t<r\), so contributes at most \(c\) sites. Thus always \(n\le c+2L+2=c+2k\). If \(e>c\) we have \(c\le2k-1\), so \(n\le4k-1\). This proves the claimed rank threshold.

For sharpness take \(A=B=\{0,1,\dots,2q-1\}\) on parallel lines of vertical separation \(\sqrt{2q-1}\), \(q\ge2\). The horizontal separation \(q-1\) gives length \(q\) and has cross rank \(q+1\). There are \(2(q+1)\) cross-pairs and \(2q\) within-row pairs of that length, totaling \(4q+2=n+2\).

## Two lines at any angle

Keep the chain counts at the actual cross-distance \(r\), so rarity is still \(e\le c\). If one row consists of a single site, either the set is collinear or \(e\le2\le c\). Suppose both rows contain at least two sites.

For a fixed point of \(A\), distance along the line of \(B\) strictly increases in at least one direction starting at any chosen \(B\)-site. Thus every \(B\)-endpoint at rank \(k\) is among the first or last \(k\) sites of \(B\); otherwise there would be at least \(k\) distinct larger cross-distances. Each such endpoint has at most two partners in \(A\). Hence \(e\le4k\), and also \(e\le2\min(|A|,|B|)\).

Suppose \(n\ge8k-1\) and \(e>c\), and put \(a=|A|\ge b=|B|\). Then \(a\ge4k\). Choose a site of \(A\) off the line of \(B\) that has at least \(k-1\) sites of \(A\) strictly to either side. Such a choice exists since at most one site is at the line intersection. Every \(B\)-site is at distance at most \(r\) from this selected site. Otherwise the distance already exceeds \(r\), and increasing in one direction on the \(A\)-line gives another \(k-1\) larger values, impossible. The disk of radius \(r\) cuts on the \(B\)-line an interval of length strictly less than \(2r\). Each \(r\)-chain meets this interval at most twice. Hence \(b\le2c_B\).

If \(b\ge2k\), use the same argument with an interior \(B\)-site off the \(A\)-line. There are at least two choices having \(k-1\) neighbors on either side. We get \(a\le2c_A\), whence \(n\le2c\le2(e-1)\le8k-2\), a contradiction.

If \(2\le b<2k\), choose a \(B\)-site off the \(A\)-line with at least \(j=\lfloor(b-2)/2\rfloor\) sites on each side. Of the \(k-1\) larger distinct distances at most \(k-1-j\) occur between this site and \(A\): if any occur, extend a largest such pair in an increasing direction along the \(B\)-line to obtain \(j\) still larger values. Every larger value meets the \(A\)-line at most twice. It follows that \(a\le2c_A+2(k-1-j)\). If \(e>c\), then \(c\le2b-1\), so
\[
 n\le 4b-2+2(k-1-j)\le3b+2k-1\le8k-4,
\]
again impossible. This proves the second assertion. The exact numerical test checks both intersection assignments in intersecting-line examples. [Checker](check.py)
