# A Hankel obstruction at a tied cut

This extends the sign-counting argument in [the spectral notes](../walkinverse_spectral.md) to some root-of-unity coincidences, with arbitrary multiplicities. Use its notation. Thus the nonunit characteristic roots form a multiset of size \(m+\ell\), the numbers of roots in and outside the unit circle being \(m=a-1\) and \(\ell=b-1\). A generic weight on the multiplicative group of the roots is nonzero at every root, and gives equal weights only to roots whose quotient is a root of unity.

**Sign theorem.** Suppose for every two distinct nonunit roots whose quotient is a root of unity, this quotient has odd order. Then eventual fairness implies \(a=b\), and on each line in the real vector space of the multiplicative group modulo torsion, the two open half-lines have equal counts with multiplicity. For the shortest nonzero vectors on any such line, *every* root must occur with its exact reciprocal and with the same multiplicity.

In fact the following local test suffices to rule out an unbalanced direction. Suppose a generic weight has more than \(m\) negative roots. Order all roots by increasing weight. Let \(T\) be the entire tied layer containing the root in position \(m+1\). Write \(A,T,B\) for the three multisets of roots before, in and after this layer and also for their monic root polynomials. Set
\[
 d=|T|,\qquad p=m+1-|A|,\qquad q=d-p.
\]
Here \(1\le p\le d\). For this weight to occur in an eventually fair walk, it is necessary that two products of \(q\) roots of \(T\), respecting multiplicities within each product, be negatives of each other. In particular \(q>0\). Equivalently the same test can count products of \(p\) roots, by taking complements. If \(p=1\) or \(q=1\), the whole layer must be invariant under negation, with multiplicity. If \(p=1\), every root in the layer must also be a square in the full multiplicative group. The reflected test applies to excess positive roots.

## The leading determinant

The spectral notes give the identically vanishing determinant with a constant column, equal to one except in its last entry which is zero. At each nonunit root \(z\) of multiplicity \(e\) its other columns are the jets of orders zero through \(e-1\) of
\[
 z^{-n-i}\ (1\le i\le m),\qquad
 z^{n+j}\ (0\le j<\ell),\qquad
 \frac{z^{-n}+z^n-2}{z-1}.
\]
Each frequency has identically zero polynomial coefficient. The largest possible weight uses the negative power in the final row, the constant column on the right, and the \(m+1\) smallest weights with negative exponents. This assignment of counts follows by sorting, since the weight in position \(m+1\) is strictly negative. The columns in \(T\) can split between the two sides. Take only the indicated term of the final row, set the constant column to zero on the left, and set the entries on \(A\) to zero on the right and those on \(B\) to zero on the left. The resulting determinant is exactly the part of largest possible weight. It must vanish for every integer \(n\).

Use one right row to eliminate the constant column. On each root jet multiply by \(z^{n+m}(z-1)\), an invertible operation in its Taylor algebra. The left rows span all polynomials of degree at most \(m\), since before the multiplication their functions are \(z^{-n-i}\) and \(z^{-n}/(z-1)\). The remaining right rows span \(z^{2n+m}(z-1)^2\) times the polynomials of degree less than \(\ell-1\). Eliminate the forced columns in \(A,B\) by restricting to polynomials divisible by \(A,B\), respectively. The eliminated blocks have full rank by Hermite interpolation. Divide the remaining jets by \(A\). Thus the following list in \(R=\mathbb C[z]/(T)\) is dependent for every integer \(n\),
\[
 1,\ldots,z^{p-1},\quad
 f z^{2n},\ldots, f z^{2n+q-1},\qquad
 f=z^m(z-1)^2 B/A .
\]
The element \(f\) is a unit of \(R\). If \(q=0\) this is already impossible.

For \(g\in R\) let \(\Lambda(g)\) be the coefficient of \(z^{d-1}\) in its unique representative of degree less than \(d\). The pairing \(\Lambda(gh)\) is nondegenerate by the anti-triangular matrix in the monomial basis. The \(q\) independent linear forms \(\Lambda(z^i\cdot)\), \(0\le i<q\), annihilate the first \(p\) monomials. Consequently, with
\[
 c_k=\Lambda(fz^k),\qquad
 D_j(k)=\det(c_{k+r+s})_{0\le r,s<j},
\]
we have \(D_q(2n)=0\) for all integers \(n\).

## Aliasing and the minimal recurrence

The sequence \(D_q(k)\) is a sum of exponentials times polynomials whose frequencies are among products of \(q\) roots of \(T\), counted with multiplicity. Indeed, the matrix in its definition consists of pairings with the \(k\)-th power of multiplication by \(z\) on \(R\). Taking its \(q\)-th exterior power gives the claim, even with repeated roots. If no two possible frequencies are negatives of one another, squaring their values does not identify any two distinct frequencies. Independence of polynomial exponentials applied to the even subsequence gives \(D_q(k)=0\) for every integer \(k\).

This is impossible. The exact minimal recurrence polynomial of \(c\) is \(T\). A recurrence \(H\) would imply \(\Lambda(fz^k H)=0\) for every \(k\), so \(H=0\) in \(R\) by nondegeneracy and invertibility of \(f\). Suppose \(j\le d\) is the smallest positive order with \(D_j\) identically zero. The order one case would give \(c=0\). Otherwise the Desnanot–Jacobi identity gives
\[
 D_{j-1}(k)D_{j-1}(k+2)=D_{j-1}(k+1)^2 .
\]
Since this sequence is not identically zero, none of its terms is zero. On each window beginning at \(k\) there is a unique monic recurrence of order \(j-1\) fitting the first \(j-1\) consecutive equations. Vanishing of \(D_j(k)\) makes it fit the next equation too. Consecutive windows therefore give the same recurrence by uniqueness. This contradicts the minimal degree \(d\).

The local test follows. Odd-order internal quotients imply that a quotient of two such products can never be \(-1\). Reflecting the walk deals with excess positive roots. Thus every generic weight is balanced, and negating it gives \(m=\ell\). Crossing the hyperplane of forms vanishing on a given line, away from the other hyperplanes, shows equality of the two counts on that line. In rank one the same conclusion is \(m=\ell\). A small generic perturbation of a form vanishing on just that line makes the shortest vectors on it the least absolute weights. The balanced leading-node argument of Section 3 of the spectral notes now gives the claimed exact reciprocal matches.

## Endpoint cuts

When \(q=1\), the determinant condition is \(\Lambda(fz^{2n})=0\) for all \(n\). For \(p=1\), dividing the whole list by \(fz^{2n}\) gives \(\Lambda(f^{-1}z^{-2n})=0\). Each is the vanishing even subsequence of a sequence with exact minimal recurrence \(T\). In its exponential-polynomial expansion, a root of order \(e\) therefore has coefficient polynomial of degree exactly \(e-1\). The only possible cancellation on even indices is between opposite roots with equal multiplicity. This proves negation invariance of \(T\). More precisely, \(T\) must be even and \(f(-z)=f(z)\) in \(R\). Indeed the vanishing of the even-index moments annihilates the entire even subspace under the pairing. That subspace is its own annihilator because it has dimension \(d/2\) and \(\Lambda\) kills even polynomials. For \(p=1\) one first obtains evenness of \(f^{-1}\), which is equivalent.

For \(p=1\) suppose a tied root \(t\) has nontrivial image in \(\Gamma/\Gamma^2\), where \(\Gamma\) is generated by all the nonunit roots. In the full determinant, modulo squares the frequency of every term without a neutral exponent equals the product of all nonunit roots. A term with the neutral exponent at \(t\) differs from this class by the class of \(t\). Isolate the latter kind of term by its frequency class. Its largest possible weight uses the constant column on the right, the roots of \(A\) on the left and the neutral exponent at one of the eligible tied roots. To check strictness, the left positions carry exponent \(-1\), then comes the single neutral exponent, then the right positions of exponent \(+1\). There are exactly \(m\) roots of \(A\), with strictly smaller weights than the tied roots. Putting the constant column on the left would decrease the number of negative-exponent roots by one and strictly lower the weight. The tied root used as neutral exponent is determined by the actual frequency, since the remaining assignment is fixed. Each such coefficient has a nonzero leading term. In a cluster of multiplicity \(e\), the neutral row and the other \(e-1\) right jets split via the two distinct exponents \(0,1\), giving a nonzero term of degree \(e-1\) by the confluent Vandermonde calculation of Section 2 of the spectral notes. The left rows and remaining right rows are ordinary Hermite evaluation bases, and the neutral entry is \(-2/(t-1)\ne0\). This contradiction proves the square condition.

## The positions of other square classes in an endpoint cut

Keep \(p=1\), and let \(w\) denote the common weight of the tied roots. Thus \(w<0\), \(|A|=m\), and every tied root is a square in \(\Gamma\). In every nonidentity square class represented by at least one root, select the roots nearest to \(w\) in weight. At least one of the selected roots must be in \(A\). More precisely, for each selected root \(b\) in \(B\) there must be a selected root \(a\) in \(A\) and a tied root \(t\) such that
\[
 ab=t^2.                                                       \tag{1}
\]
If \(T\) has only two distinct roots, say \(t,-t\), then (1) is a bijection between the selected roots on the two sides. In this case their multiplicities obey
\[
 e_b=e_a+e_t-1.                                                \tag{2}
\]

To prove these statements isolate the center contribution of the chosen square class, as above. Write \(W\) for the largest possible weight in the original determinant. For a neutral root \(s\) outside the tied layer, the greatest weight attainable is
\[
 W+w-|\lambda[s]-w|.
\]
For \(s\in A\) the left rows take the rest of \(A\) and one tied root. For \(s\in B\) they take exactly \(A\). The constant column is on the right in either case. The indicated assignments follow by sorting the remaining weights. Thus the leading terms of the chosen class are exactly those with a selected neutral root. Relative to the common factor \(\prod_{z\in B\cup T}z/\prod_{z\in A}z\), the frequencies are \(a/t^2\) in the first case and \(1/b\) in the second. For a given \(b\), the leading coefficient has degree \(e_b-1\) and is nonzero by the same Hermite calculation as for a tied neutral root, with no remaining split. Thus a term from the first case must cancel it, proving (1).

For completeness consider a selected \(a\in A\) when \(T\) consists of the two opposite roots with equal multiplicity \(e_t\). The highest power from splitting the neutral row at \(a\) is \(n^{e_a-1}\), leaving the usual jets of orders zero through \(e_a-2\) at that root on the left. After this operation, the left basis on the tied layer is derived from \(z^{-n-i}\), without the former last row. Multiplication by \(z^{n+m}(z-1)\) and elimination of the forced columns therefore give a left factor \((z-1)A(z)/(z-a)\) and a right factor \(z^{2n+m}(z-1)^2 B(z)\). In the endpoint argument \(f\) is replaced by
\[
 f_a=f(z)\frac{z-a}{z-1}.
\]
All omitted jet changes and eliminations have nonzero determinants that are constant after powers of the nodes are extracted. In particular the top contribution still to be found is proportional, up to exponential factors, to
\[
 \Lambda\left(z^{-2n} f^{-1}\frac{z-1}{z-a}\right).
\]
Only the odd part matters. It is \(z\) times the unit \((a-1)f^{-1}/(z^2-a^2)\) multiplied by \(z^{-2n}\). Since \(T=(z^2-t^2)^{e_t}\), substitute \(y=z^2\). The functional on the remaining expression is the top coefficient modulo \((y-t^2)^{e_t}\). Its value on \(y^{-n}\) times a unit is an exponential times a polynomial of degree precisely \(e_t-1\), by Taylor expansion at \(t^2\). Lower powers from the neutral split cannot offset this highest degree, since no split of the tied layer contributes more than \(e_t-1\) additional powers when one jet goes left. Thus the coefficient at the single relative frequency \(a/t^2\) has degree \(e_a+e_t-2\). Distinct selected roots in \(A\) give distinct such frequencies, so each needs its unique counterpart in \(B\). Equality of polynomial degrees proves (2).
