# Strict two-row support of Stanley's entry sum

Let \(n\ge1\), let \(H=\mathcal H_{2n}\), and let \(E_n=\sum_{u,v} H_{uv}\). Write \(\beta_\lambda=[s_\lambda]E_n\). For \(n\ge3\), **every partition with at most two rows satisfies \(\beta_\lambda>0\)**. For \(n=2\) the coefficient of the sign representation vanishes. We also obtain all-order formulas for the standard, sign and conjugate-standard coefficients, including the precise sign zeros.

The public argument of @SantaDemolisher already proves \(\beta_\lambda\ge0\) for every partition, Schur positivity of principal minors and Schur positivity of the coefficients of \(\det(zI+H)\). The extra conclusion here is strict support in two rows, with an explicit positive expansion for an auxiliary function. The site's second conjunct is the entry sum; its first conjunct, concerning individual irreducible factors of \(\det H\), remains unresolved. [Stanley’s question and addenda](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Site statement and prior public proof](https://lefttosolve.com/p/mo-479341/agent.txt)

## The single-matching trace

Label the boundary \(0,\ldots,2n-1\). Each chord has an even number of interior points and joins opposite parities. Define the permutation \(f_u\in S_n\) by matching \(2i\) to \(2f_u(i)+1\). The alternating components of \(u,v\) have half-lengths equal to the cycle sizes of \(f_u^{-1}f_v\). Write
\[
 A_\lambda=\sum_u\rho_\lambda(f_u),\qquad T_n=\sum_u p_{\mathrm{type}(f_u)}.
\]
Here \(\rho_\lambda\) is the complex unitary Specht representation of \(S_n\). The Frobenius expansion \(p_\mu=\sum_\lambda\chi^\lambda(\mu)s_\lambda\) gives
\[
 \beta_\lambda=\operatorname{tr}(A_\lambda^* A_\lambda),\qquad [s_\lambda]T_n=\operatorname{tr} A_\lambda.
\]
The first formula follows by summing the character of each relative permutation; the second follows by linearity. In particular \(\beta_\lambda\ge|\operatorname{tr}A_\lambda|^2/\dim\rho_\lambda\) by Cauchy–Schwarz. Evaluation in two variables keeps the Schur coefficients indexed by at most two rows, since the other Schur functions specialize to zero and the remaining Schur polynomials are linearly independent. [Frobenius characteristic, Stanley, *Enumerative Combinatorics*, vol. 2, §7.18](https://math.mit.edu/~rstan/ec/ec2toc.html)

Noncrossing partitions of \(\{0,\ldots,n-1\}\) parametrize these matchings. On a block \(b_1<\cdots<b_j\), set \(f(b_r)=b_{r-1}\), cyclically. The chords between two successive block positions enclose only the intervening blocks. Recursing on the gaps of the block of 0 constructs a noncrossing matching. Its permutation recovers the blocks, proving injectivity. There are Catalan-many partitions and matchings: for the partitions the block of 0 with size \(j\) leaves \(j\) ordered independent gaps, giving the unweighted series \(M=1+\sum_{j\ge1}(tM)^j\), equivalent to \(M=1+tM^2\); for matchings the chord of 0 gives the same Catalan recursion. This proves surjectivity. Traversing the blocks in the opposite direction inverts all permutations and preserves these cycle types and traces.

Set \(M(t)=1+\sum_{n\ge1}T_n t^n\) and \(R(t)=1+\sum_{j\ge1}p_j t^j\). Weighting the block of 0 by \(p_j\) in the same gap recursion gives \(M=R(tM)\). Put \(W=tM\); formal Lagrange inversion for \(W=tR(W)\) with \(R(0)=1\) gives, with \(N=n+1\),
\[
 T_n=\frac1N[t^n]R(t)^N.
\]
In two letters \(R(t)=(1-xy t^2)/((1-xt)(1-yt))\). [Lagrange inversion, Stanley, *Enumerative Combinatorics*, vol. 2, Theorem 5.4.2](https://math.mit.edu/~rstan/ec/ec2toc.html)

## A positive formula on a cycle

For any weak composition \(a=(a_0,\ldots,a_{N-1})\) of \(n\), mark its positive entries on the directed \(N\)-cycle. For a maximal consecutive run \(J\) of marked vertices write \(b_J=\sum_{i\in J}a_i\). Then
\[
 \boxed{\displaystyle T_n(x,y)=\sum_{[a]}\prod_J h_{b_J}(x,y),}
\]
where \([a]\) ranges over cyclic rotation orbits of such compositions and \(h_b(x,y)=\sum_{j=0}^b x^{b-j}y^j\).

To prove the formula, take variables \(U_i,V_i\) of weights \(xt,yt\), and count monomials avoiding \(U_iV_{i+1}\) for each \(i\) modulo \(N\). Each variable belongs to exactly one forbidden pair. For a single pair, at most one variable may have positive exponent, so its enumerator is \(1+\sum_{j\ge1}((xt)^j+(yt)^j)=R(t)\). The total enumerator is \(R(t)^N\). Fix column degrees \(a_i=\deg_{U_i}+\deg_{V_i}\) of sum \(n<N\), so some column is empty. Within each nonempty column write all \(V\) symbols before all \(U\) symbols. The condition on adjacent columns says that over each positive run the whole word has all \(V\) before all \(U\): otherwise the first adjacent transition from \(U\) to \(V\) crosses a forbidden boundary. Conversely every such run word is allowed. At fixed occupancies there is exactly one assignment for each choice of how many of the \(b_J\) symbols are \(V\). Runs are independent, yielding the product of complete homogeneous functions. A composition fixed by a nonidentity rotation would exhibit a repeating block with repetition number dividing both \(N\) and \(n\). These integers are coprime. Dividing by \(N\) therefore removes exactly the size of each orbit and proves the displayed formula.

Each product of the \(h_b\) has a nonnegative Schur expansion in two variables. This also follows directly by iterating the binary identity
\[
 h_r h_s=\sum_{j=0}^{\min(r,s)} (xy)^j h_{r+s-2j},
 \qquad s_{(a,b)}(x,y)=(xy)^b h_{a-b}(x,y),
\]
proved by comparing monomials. For \(1\le k\le n/2\), \(n\ge3\), choose two nonadjacent columns of the \(N\)-cycle, of weights \(k,n-k\), the others zero. Its orbit contributes \(h_kh_{n-k}\), containing \(s_{(n-k,k)}\) with coefficient one. One occupied column handles \(k=0\). Thus every two-row trace is at least one, proving the claimed strict support. At \(n=2\) every positive support in the triangle is connected and \(T_2(x,y)=2h_2(x,y)\). Directly the two matching permutations are the identity and the transposition, which cancel in the sign representation.

A quantitative lower bound follows by retaining, before division by \(N\), all occupancies supported on one fixed independent set of \(h=\lfloor N/2\rfloor\) vertices. Every occupied column is its own run. The retained degree-\(n\) character is \([t^n]((1-xt)(1-yt))^{-h}\); all omitted terms have nonnegative Schur coefficients. Put \(w_{-1}=0\) and
\[
 w_k=\binom{n-k+h-1}{h-1}\binom{k+h-1}{h-1}.
\]
This is the coefficient of \(x^{n-k}y^k\) in the retained polynomial. The two-variable Schur character formula gives \(N\operatorname{tr}A_{(n-k,k)}\ge w_k-w_{k-1}\) for \(0\le2k\le n\). For \(h\ge2\) this difference is strictly positive, as follows by comparing consecutive binomial ratios.

## Exact coefficients from a specified chord

Let \(C_j=\binom{2j}{j}/(j+1)\). There are \(a_j=C_jC_{n-1-j}\) matchings with \(f_u(0)=j\), since that chord separates \(j\) pairs from \(n-1-j\) pairs. Rotating all endpoints by two positions shows the permutation matrix sum on the natural \(n\)-dimensional module is circulant with these entries, up to transpose according to matrix convention. Its trivial summand has eigenvalue \(C_n\). The remaining standard module gives, for \(n\ge2\),
\[
 \beta_{(n-1,1)}=n\sum_{j=0}^{n-1}a_j^2-C_n^2.
\]
This is strictly positive for \(n\ge3\): \(a_0=C_{n-1}>C_{n-2}=a_1\), so Cauchy–Schwarz is strict.

The circulant has full rank except for its alternating Fourier mode at even \(n\). To see this, the Catalan measure \(d\mu(s)=\frac1{2\pi}\sqrt{(4-s)/s}\,ds\) on \((0,4)\) has moments \(C_j\) by substitution \(s=4v\) in the beta integral. For \(z^n=1\), \(z\ne1\), interchange two independent integration variables in the finite geometric sum to get
\[
 \begin{aligned}
 \sum_{j=0}^{n-1}a_j z^j
 &=\iint \frac{y^n-x^n}{y-xz}\,d\mu(x)d\mu(y)\\
 &=\frac{1+z^{-1}}2\iint
 \frac{(y^n-x^n)(y-x)}{(x-y)^2+2xy(1-\mathrm{Re}\,z)}
 \,d\mu(x)d\mu(y).
 \end{aligned}
\]
The second equality is the average with the expression with \(x,y\) swapped. For fixed \(z\ne1\) the second integral is finite (the denominator is bounded below by a positive constant times \(x^2+y^2\) and the numerator is of order \((x+y)^{n+1}\)) and strictly positive. For \(z=1\) the sum is \(C_n\). Removing the trivial module leaves rank \(n-1\) at odd \(n\) and \(n-2\) at even \(n\).

Let \(D_n=\sum_u\mathrm{sgn}(f_u)\), with \(D_0=1\). For a specified chord \(f_u(0)=j\), deleting row 0 and column \(j\) contributes the determinant sign \((-1)^j\). The remaining permutation separates into two blocks in natural order. The inner block uses the reversed parity convention on its \(2j\) sites and hence the inverse matching permutation. Sign is unchanged by inversion. The signed chord counts and their sum satisfy
\[
 b_j=(-1)^jD_jD_{n-1-j},\qquad D_n=\sum_{j=0}^{n-1} b_j.
\]
Thus \(D(t)=\sum_{j\ge0}D_jt^j=1+tD(-t)D(t)\). Adding the equation at \(-t\) gives \(D(-t)=2-D(t)\), so \(B=D-1=t(1-B^2)\). The Catalan recurrence yields \(D_{2r}=0\) for \(r\ge1\), \(D_{2r+1}=(-1)^r C_r\). Therefore
\[
 \beta_{(1^n)}=D_n^2,\qquad
 \beta_{(2,1^{n-2})}=n\sum_j b_j^2-D_n^2\quad(n\ge2).
\]
Indeed, tensoring the natural representation with sign gives the sign plus the conjugate standard representation. In natural coordinates the corresponding signed circulant has kernel \(b\) and row sum \(D_n\).

At even \(n=2r\), only \(b_0=D_{n-1}\) and \(b_{n-1}=-D_{n-1}\) are nonzero, giving \(\beta_{(2,1^{n-2})}=2nC_{r-1}^2\). The signed circulant is a nonzero multiple of the identity minus a cyclic shift and restricts invertibly to the standard subspace. At odd \(n=2r+1\ge3\), only \(b_{2l+1}=(-1)^r C_l C_{r-1-l}\) for \(0\le l<r\) are nonzero, giving
\[
 \beta_{(2,1^{n-2})}=n\sum_{l=0}^{r-1}(C_l C_{r-1-l})^2-C_r^2>0.
\]
The last strict inequality follows since the \(b_j\) are nonconstant.

For \(n=1\) the entry sum is \(s_{(1)}\). At \(n=2\) the row and column coefficients are 4 and 0. At \(n=3\) the coefficients in shapes \((3),(2,1),(1,1,1)\) are \(25,2,1\); at \(n=4\) those in shapes \((3,1),(2,1,1),(1,1,1,1)\) are \(36,8,0\).

These arguments concern the original finite meander matrices. They determine neither the sign of every determinant factor nor the existence of an infinite noodle. No historical priority claim is made for the formulas.

## Independent finite enumeration

Run `python3 check_entry_sum_dec02.py` from the directory containing this note. Using only integer arithmetic, it generates matchings by the chord of zero, constructs all ordered overlays through order seven, and compares their two-row character sums with the separate weak-composition formula. At order six the direct two-row traces are 132, 120, 84 and 30 and the entry-sum coefficients are 17424, 7296, 2172 and 420. The signed and unsigned standard-module formulas and the sign-module formula pass for every order in the check. The character of the conjugate shape is the signed character, so the same check finds an instructive obstruction in shape (2,2,2) of order six: the trace is 0 while the entry-sum coefficient is 60. Thus the trace method for proving strict positivity cannot cover every shape. Finite checks do not replace the all-order proof above.
