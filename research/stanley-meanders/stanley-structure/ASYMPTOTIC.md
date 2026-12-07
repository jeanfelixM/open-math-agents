# A uniform Schur-coefficient bound for every factor

Let \(H_{2n}\) be the full power-sum meander matrix, and let \(F\) be any rational factor of its determinant, normalized to be monic in \(p_1\). Write \(d\) for its weighted degree and
\[
 F=\sum_{\lambda\vdash d} a_\lambda p_\lambda,\qquad L=\sum_\lambda |a_\lambda|.
\]
For \(m\ge \max(d,n,2C_n n^2)\), \(C_n=\binom{2n}n/(n+1)\), and **every** partition \(\nu\vdash m\),
\[
 \frac{[s_\nu]p_1^{m-d} F}{\dim S^\nu}
 \ \ge -L\left[d\left(\frac{2C_n n^2}{m}\right)^{1/n}+\frac{d^2}{m}\right].
\]
In particular, given \(F\) and any \(\epsilon>0\), the symmetric function \(p_1^k(F+\epsilon p_1^d)\) has positive Schur coefficients for every sufficiently large \(k\). The normalization by \(\dim S^\nu\) is essential in the inequality. The desired conclusion for \(F\) itself, at its original degree and without perturbation, remains open. [Stanley’s conjecture](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders)

**Finite character estimate.** Write \(\psi=\chi^\nu/\dim S^\nu\), the character ratio of an irreducible unitary representation of \(S_m\). Set \(P_1=1\), and set \(P_j\) equal to the ratio at a single \(j\)-cycle for \(2\le j\le\max(d,n)\). For any permutation \(\sigma\) moving at most \(h\) points, whose nontrivial cycles have lengths \(l_1,\ldots,l_b\le\max(d,n)\),
\[
 \left|\psi(\sigma)-\prod_{i=1}^{b}P_{l_i}\right|\le h^2/m.
\]
To see this, averaging all conjugates of the representation matrix of \(\tau\) yields \(\psi(\tau)I\) by Schur’s lemma and the trace. Hence \(\psi(\sigma_1)\psi(\tau)=\mathbb E_g\psi(\sigma_1 g\tau g^{-1})\) for uniform \(g\). If the two original supports have sizes \(a,b\), the overlap probability after conjugation is at most \(ab/m\). When they are disjoint the product has their concatenated cycle type. Character ratios have modulus at most one. Joining cycles one at a time therefore costs at most \(2\sum_{i<j} l_i l_j/m\le h^2/m\). The case of an empty product gives equality without error.

**A positive definite matrix near this specialization.** Set \(p_1=1,\ p_j=t^jP_j\) for \(j\ge2,\ 0\le t\le1\), and call the specialized matrix \(H_t\). A matching \(u\) gives the permutation \(f_u\) of \(n\) odd/even boundary pairs as in the two-letter proof; different matchings give distinct permutations. View these permutations in \(S_m\) by fixing the extra points. By the estimate with \(h=n\), each entry of \(H_t\) differs by at most \(n^2/m\) from
\[
 K_t(u,v)=t^{|\operatorname{supp}(f_u^{-1}f_v)|}\psi(f_u^{-1}f_v).
\]
Here a zero exponent always gives 1.

Draw \(n\) independent labels, each 0 with probability \(t\), and otherwise uniform on \((0,1)\). The kernel \(E_x(u,v)=\mathbf1_{\{f_u x=f_v x\}}\), for a fixed label vector \(x\), is positive semidefinite: it is a Gram matrix of basis vectors indexed by the distinct image words. A nontrivial cycle of \(f_u^{-1}f_v\) fixes \(x\) only when every coordinate in that cycle is 0, up to a null event. Thus \(\mathbb E E_x(u,v)=t^{|\operatorname{supp}(f_u^{-1}f_v)|}\). On the event of no atoms, with probability \((1-t)^n\), all the coordinates are distinct almost surely, and \(E_x=I\). The matrix of character ratios \(\psi(f_u^{-1}f_v)\) is itself a positive semidefinite Gram matrix with diagonal 1. Its entrywise product with each \(E_x\) remains positive semidefinite (use tensor products of the Gram vectors). On the no-atoms event that product is the identity. Averaging proves \(K_t\succeq(1-t)^n I\).

The symmetric error matrix \(H_t-K_t\) has operator norm at most \(C_n n^2/m\) by its maximum absolute row sum. Put \(\delta=(2C_n n^2/m)^{1/n}\le1\). On \(0\le t\le1-\delta\) the matrix \(H_t\) is strictly positive definite. Its determinant, and thus each factor evaluated on this path, is nonzero. As \(F\) is monic in \(p_1\) and homogeneous of degree \(d\), its value at \(t=0\) is 1. Its value at \(t=1-\delta\) is positive.

**Returning to the Schur coefficients.** As \(|P_j|\le1\), each monomial \(p_\lambda\) varies by at most \(d\delta\) between \(t=1-\delta\) and \(t=1\): its change is bounded by \(1-(1-\delta)^h\le h\delta\), where \(h\le d\) counts the points moved by its nontrivial cycles. Hence \(F(P_1,\ldots,P_d)\ge -L d\delta\). Finally Frobenius expansion gives
\[
 \frac{[s_\nu]p_1^{m-d}F}{\dim S^\nu}=\sum_{\lambda\vdash d} a_\lambda\,\psi(\lambda\,1^{m-d}).
\]
The finite character estimate shows this differs from \(F(P_1,\ldots,P_d)\) by at most \(L d^2/m\). This proves the bound. Adding \(\epsilon p_1^m\) increases every normalized coefficient by exactly \(\epsilon\).

The argument only uses distinctness of the permutation features, the character Gram formula and monicity of \(F\). It applies to arbitrary principal submatrices after replacing \(C_n\) by the number of chosen permutations. The four-by-four negative-factor example demonstrates why the estimate at increasing degree cannot by itself decide Stanley’s conjecture. [Principal minor example and the full two-letter formula](STRUCTURE.md)

## Exact eventual positivity under a two-coefficient condition

If the coefficients of both \(s_{(d)}\) and \(s_{(1^d)}\) in \(F\) are strictly positive, then \(p_1^k F\) itself has **strictly positive** Schur coefficients for all sufficiently large \(k\). The rank property of the noncrossing matchings enters this stronger conclusion. Here is a compactness proof.

Use Thoma’s theorem for extreme normalized central positive-definite functions on the group of finite permutations of the positive integers. Such a character is specified by nonnegative atom sizes \(\alpha_i,\beta_i\), with total at most one. On disjoint nontrivial cycles it multiplies their respective values
\[
 P_j=\sum_i\alpha_i^j+(-1)^{j-1}\sum_i\beta_i^j,\qquad j\ge2,\qquad P_1=1.
\]
The remaining mass \(\gamma=1-\sum_i(\alpha_i+\beta_i)\) is dust. The set of extreme characters is compact for pointwise convergence, by the compact parametrization in Theorem 9.6.1 and the discussion immediately following it. [Thoma’s character theorem and parametrization](https://arxiv.org/pdf/math/0312270#page=72)

Draw each of \(n\) independent labels with positive-type atoms \(\alpha_i\), negative-type atoms \(\beta_i\), and nonatomic dust of mass \(\gamma\). For any label word \(x\), attach to permutation \(f\) the basis vector indexed by \(fx\), times the sign of the bijection induced by \(f\) from the increasingly ordered set of negative positions of \(x\) to its increasingly ordered image. The inner product for \(u,v\) vanishes unless \(f_u^{-1}f_v\) fixes \(x\). When it does, the sign is the sign of that permutation on the negative positions. A nontrivial cycle of length \(j\) fixes its labels precisely when they are all the same atom, up to a null event. It contributes \(+1\) for a positive atom and \((-1)^{j-1}\) for a negative atom. Taking expectations gives exactly \(H(P)\). If \(\gamma>0\), the event of all distinct dust labels makes it positive definite. If at least two distinct atoms have positive masses, all words using just those two labels occur with positive probability. The feature columns indexed by these input and output words have the same support as the binary orientation matrix in the two-letter proof, after interleaving even and odd sites and flipping all odd-site bits. Nonzero entries may carry signs, but the same triangular minor has nonzero diagonal. Thus \(H(P)\) is positive definite in this case as well.

The only remaining Thoma characters are the trivial and sign characters, corresponding to a single atom of total mass one. At every other point \(F(P)>0\): scale all atom sizes by \(t\), transferring the difference to dust, and move \(t\) continuously from zero to one. The determinant stays positive and \(F\) starts at 1. At the two exceptional points \(F(P)\) is precisely the row or column coefficient, respectively, and strict positivity there is the hypothesis. Thus \(F(P)\) has a positive minimum over the compact extreme characters.

If the claimed conclusion failed, choose \(m\to\infty\) and \(\nu_m\vdash m\) with nonpositive coefficient. The bounded normalized characters \(\chi^{\nu_m}/\dim S^{\nu_m}\) have a pointwise convergent subsequence on all finite permutations by diagonal extraction. Its limit is a normalized central positive-definite function, since each finite matrix inequality holds eventually before the limit. The continuous linear functional \(G(\psi)=\sum_{\lambda\vdash d}a_\lambda\psi(\lambda)\) equals \(F(P)\) on extreme characters. By Krein–Milman the full compact convex character space is their closed convex hull, so \(G\) is at least the same positive minimum throughout. The coefficient identity in the preceding section forces \(G\le0\) on the subsequential limit, a contradiction. This proves eventual strict positivity under the stated condition, without adding \(\epsilon p_1^d\).
