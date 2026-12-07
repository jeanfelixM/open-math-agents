# The two-letter determinant and the irreducible-factor question

Let \(H=H_{2n}\) be Stanley’s matrix on noncrossing perfect matchings of \(2n\) cyclically labeled vertices. Its entries are \(p_{\mu(u,v)}\), where each component of the overlay contributes one part equal to half its length. The results here hold for every \(n\ge1\). They constrain rational factors of the full determinant and explain why a proof of Schur positivity based on principal minors alone faces a genuine obstruction. [Stanley’s question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Prior site work on the Gram matrices](https://lefttosolve.com/p/mo-479341/agent.txt)

## Two letters give an exact product and rank

Write \(H(x,y)\) for the specialization \(p_j=x^j+y^j\), and \(\lambda_i=(n-i,i)\) for \(0\le i\le\lfloor n/2\rfloor\). Set
\[
 b_i=\binom ni-\binom n{i-1},\qquad S_i(x,y)=(xy)^i\sum_{j=0}^{n-2i}x^j y^{n-2i-j}.
\]
An out-of-range binomial coefficient is zero. Then
\[
 \frac{\det H(x,y)}{\det H(1,1)}
 =\prod_i\left(\frac{S_i(x,y)}{n-2i+1}\right)^{b_i^2},\qquad
 \operatorname{rank} H(x,y)=\sum_{i:S_i(x,y)\ne0} b_i^2
\]
over \(\mathbb C\). Every nonzero root of \(\det H(z,1)\) is a root of unity of order greater than one dividing some \(n-2i+1\).

Every matched pair joins opposite parity positions. With boundary labels \(0,\ldots,2n-1\), let \(f_u\) take the index of the even endpoint \(2j\) to the index of its odd partner \(2f_u(j)+1\). Then \(f_u^{-1}f_v\) has cycle type \(\mu(u,v)\). By Frobenius’ formula, two-letter specialization leaves only two-row characters, with weights \(s_{\lambda_i}(x,y)=S_i(x,y)\). Choose real orthogonal Specht representations \(\rho_i\). Put
\[
 B:e_u\longmapsto\bigoplus_i\rho_i(f_u)\ \in\ \bigoplus_i\operatorname{End}(\mathbb R^{b_i})
\]
with Hilbert–Schmidt inner products. Thus \(H(x,y)=B^T\operatorname{diag}(S_i I_{b_i^2})B\). The dimension formula for \(b_i\) follows by comparing coefficients of \(t^i\) in
\[
 (1-t)(1+t)^n=\sum_i b_i(t^i-t^{n-i+1}).
\]
This is Frobenius expansion of \(p_1^n\) at \((t,1)\). Vandermonde’s identity gives \(\sum_i b_i^2=\binom{2n}n-\binom{2n}{n-1}=|A_n|\): extend the consecutive binomial differences to \(i=0,\ldots,n+1\) and pair \(i\) with \(n+1-i\). In particular \(B\) is square.

For nonsingularity put \(x=y=1\). Attach to each \(u\) the indicator vector on binary words whose bits differ at each matched pair. The dot product for \(u,v\) is \(2^{\#\mathrm{components}(u,v)}\), since each overlaid loop has two such colorings. These vectors are linearly independent. Their lexicographically least supporting words put 0 at the left endpoint and 1 at the right endpoint of each arch. These are distinct Dyck words, since the noncrossing matching is recovered by the parenthesis stack. Sorting the vectors by those least words gives a unit triangular minor. This makes \(H(1,1)\) positive definite, hence \(B\) invertible. Congruence by \(B\) proves both formulas, including rank at complex specializations. The normalization \(\det H(1,1)\) is the ordinary meander determinant at \(q=2\), computed by Di Francesco, Golinelli, and Guitter in §5.2, equation (5.6). [Primary source](https://arxiv.org/pdf/hep-th/9602025#page=21)

The same product holds for the determinant restricted to each rational dihedral sector \(V=\ker\Phi_d(R)\cap\ker(J-\epsilon I)\), where \(d\mid 2n\), \(\epsilon=\pm1\), \(R\) rotates one step, and \(J\) sends label \(j\) to \(-j\). Replace \(b_i^2\) by the dimension \(e_{i,V}\) of the corresponding sector in \(\operatorname{End}(\mathbb R^{b_i})\). Indeed, put \(c(j)=j+1,\ a(j)=-j,\ b(j)=-1-j\) in \(\mathbb Z/n\). The partner permutation transforms to \(f_u^{-1}c^{-1}\) under \(R\), and to \(bf_u a\) under \(J\). On the \(i\)-th matrix block the actions are consequently
\[
 X\mapsto X^T\rho_i(c)^{-1},\qquad X\mapsto\rho_i(b)X\rho_i(a).
\]
They are orthogonal. Since \(B\) intertwines the actions and is bijective, its restriction maps \(V\) bijectively onto the direct sum of its target sectors. Restricting the congruence proves the sector formula.

For explicit integer exponents let \(\chi_i=\chi^{\lambda_i}\) and \(c_d(k)=\sum_{h\mid\gcd(d,k)}h\,\mu_{\mathrm{Mob}}(d/h)\). Then
\[
 e_{i,V}=\frac1{4n}\sum_{k=0}^{2n-1} c_d(k)\left(T_i(k)+\epsilon U_i(k)\right),
\]
where \(T_i(2j)=\chi_i(c^j)^2,\ T_i(2j+1)=\chi_i(c^{2j+1})\), and \(U_i(2j)=\chi_i(c^{-1-j}a)\chi_i(c^{-j}a),\ U_i(2j+1)=b_i\). This is the trace of the product of the rotation-order and reflection-sign projectors. For \(X\mapsto P X Q\) the trace is \(\operatorname{tr}P\operatorname{tr}Q\); for \(X\mapsto P X^T Q\) it is \(\operatorname{tr}(P Q^T)\). Apply these identities to \(R^k\) and \(JR^k\). Two-letter Frobenius expansion further gives \(\chi_i(\pi)=[t^i](1-t)\prod_{D}(1+t^{|D|})\), where \(D\) ranges over cycles of \(\pi\).

## Low-degree factors of the full determinant

Let \(\omega(p_j)=(-1)^{j-1}p_j\), so \(\omega(s_\lambda)=s_{\lambda'}\). For \(D_{u,u}=\operatorname{sgn} f_u\) we have \(\omega(H)=DHD\) because \(\operatorname{sgn}(f_u^{-1}f_v)=(-1)^{n-\ell(\mu(u,v))}\). The formulas above give \(DRD=(-1)^{n-1}R\) and \(DJD=(-1)^{n-1}J\). For odd \(n\) every signed dihedral block determinant is fixed by \(\omega\). For even \(n\), \(\omega\) identifies the factor on \(V_{d,\epsilon}\) with the factor on \(V_{d',-\epsilon}\), where \(d'\) is the order of \(-\zeta\) for a primitive \(d\)-th root \(\zeta\).

Every rational factor of \(\det H\), normalized to be monic in \(p_1\), is weighted-homogeneous. Indeed the full polynomial is homogeneous under \(\deg p_j=j\); its leading \(p_1\)-coefficient is 1, since only identical matchings contribute \(p_1^n\). The leading coefficients of any two complementary factors are therefore units. Their monic normalizations are integral by Gauss’s lemma applied over \(\mathbb Z[p_2,\ldots,p_n]\).

For any such factor \(F\) of weighted degree \(d\), its single-row and single-column Schur coefficients are nonnegative. At any alphabet with at least two strictly positive real letters and all other letters nonnegative, the full Gram matrix is positive definite: in the Frobenius expansion the two-row Gram maps together are injective, every two-row Schur weight is positive, and the other weights are nonnegative. Thus \(F\) has no zero there. At the alphabet of \(M\) identical letters \(1/M\), \(p_1=1\) and \(p_j=M^{1-j}\to0\) for \(j>1\), so \(F\to1\). Interpolate inside a sufficiently large alphabet from this point to any chosen alphabet with two positive letters. Continuity gives the positive sign throughout. Sending the second letter to zero proves \(F(1,0)\ge0\), its coefficient of \(s_{(d)}\). Applying this to the monic factor \(\omega F\) proves the column assertion.

Every full-determinant factor of degree at most **three** is Schur positive at every order. Degree two uses just the row and column coefficients. In degree three write \(F=p_1^3+A p_1p_2+B p_3\). Its three coefficients in shapes \((3),(2,1),(1,1,1)\) are \(1+A+B,2-B,1-A+B\). If \(B>2\), choose \(F\) or \(\omega F\) so \(C=1+|A|+B\) is its row coefficient. Its two-letter specialization at \((z,1)\) is
\[
 (z+1)\big[C(z^2+1)+(2-B)z\big].
\]
A root of the bracket would satisfy \(z+z^{-1}=(B-2)/C\), rational and strictly between zero and one. For a root of unity the left side is an algebraic integer and hence, when rational, an integer. The two-letter determinant formula excludes this root. Consequently \(2-B\ge0\).

When \(n\) is even there are **no odd-degree factors**, and degree four is also Schur positive. The zeros of the two-letter determinant away from the axes have odd orders dividing some \(n-2i+1\). In particular \(H(-1,1)\) is invertible. An odd-degree symmetric function in two variables must vanish there, by homogeneity and symmetry. Any rational degree-four factor in two letters is a positive constant times a power of \(xy\) times homogeneous cyclotomic polynomials, with orders \(r>1\) odd and \(\varphi(r)\le4\). The only such orders are 3 and 5, whose cyclotomics are \(h_2(x,y)\) and \(h_4(x,y)\). Thus its specialization is Schur positive by Littlewood–Richardson. Every partition of four has at most two rows or at most two columns, so the two-letter expansions of \(F\) and \(\omega F\) give every coefficient of \(F\).

## Two-by-two principal minors and a four-by-four obstruction

Every rational irreducible factor of every **two-by-two principal minor** is Schur positive. For distinct matchings let the relative permutation have \(a\) fixed points and \(m_i\) cycles of size \(i\ge2\). At least one \(m_i\) is positive. Put \(g=\gcd_{i\ge2}m_i\), \(d=(n-a)/g\), \(A=p_1^d\), \(B=\prod_{i\ge2}p_i^{m_i/g}\). The minor is
\[
 p_1^{2a}\prod_{l\mid 2g}\Phi_l(A,B),
\]
where \(\Phi_l(X,Y)\) is the homogenized \(l\)-th cyclotomic. These are its normalized irreducibles along with \(p_1\) when \(a>0\). The Laurent monomial \(A/B\) has primitive exponent vector since the \(m_i/g\) have gcd 1. Extend that vector to a unimodular basis; then \(A/B\) becomes a variable under a Laurent change of coordinates. The irreducibility of \(\Phi_l\) over \(\mathbb Q\) persists after adjoining the other independent Laurent variables. Passing back to the polynomial ring introduces no monomial factor because \(A,B\) are coprime and both pure powers occur.

For a permutation \(\pi\) of \(d\) with \(m_i/g\) cycles of length \(i\), the Schur coefficients of \(A\pm B\) are \(\dim\rho_\lambda\pm\chi^\lambda(\pi)\), nonnegative integers by unitarity. This gives positivity for \(l=1,2\). For \(l>2\), pair the primitive roots by conjugation. Each pair contributes
\[
 A^2-2\cos\theta\,AB+B^2
 =\tfrac12(1-\cos\theta)(A+B)^2+\tfrac12(1+\cos\theta)(A-B)^2.
\]
Both coefficients are nonnegative. Products preserve Schur positivity. The final polynomial has integral Schur coefficients because it belongs to \(\mathbb Z[p_1,\ldots,p_d]\).

The same assertion fails for **four-by-four principal minors of the actual matrix**. For \(n\ge5\) take the four partner permutations \((0\,j)\), \(1\le j\le4\). The corresponding matchings have nested arcs on the four affected endpoints; all remaining arcs are adjacent, so they are noncrossing. Distinct permutations differ by a 3-cycle. The four-by-four matrix has diagonal \(p_1^n\) and off-diagonal \(p_1^{n-3}p_3\). Its determinant is
\[
 p_1^{4(n-3)}(p_1^3-p_3)^3(p_1^3+3p_3).
\]
The final factor is irreducible, being linear in \(p_3\) with unit leading coefficient over \(\mathbb Q[p_1,p_2]\). Its Schur expansion is \(4s_3-s_{21}+4s_{111}\). This shows that Gram positivity of actual submatrices cannot on its own establish positivity of arbitrary irreducible factors. The cubic full-determinant theorem excludes this same factor at **every** order. Already its two-letter specialization \((z+1)(4z^2-z+4)\) has non-cyclotomic roots.

## Verification and scope

Run the standard-library checker with Python 3. It enumerates parity permutations, filters crossing arc sets, and builds the full meander matrix from relative-permutation cycle lengths. In the field of 1,009 elements it tests the two-letter determinant and rank at 8 choices of \((x,y)\) for orders \(1\) through \(6\). It also forms the signed rotation/reflection projectors, tests the products and ranks on each sector independently of the character exponent calculation, and checks the four-star arc data. These are finite cross-checks of the general proofs. [Checker](check_two_letter.py)

There is a stronger degree restriction from the original meander determinant. Di Francesco, Golinelli, and Guitter prove in §5.3, equations (5.13)–(5.18), that the ordinary matrix of connected overlays \(A_{(n)}=(\mathbf1_{\mu(u,v)=(n)})\) is nonsingular. Thus setting all \(p_j=0\) except \(p_n\) gives a nonzero determinant \(\det A_{(n)}\,p_n^{C_n}\). Every nonconstant homogeneous factor survives that specialization, so **its weighted degree is a positive multiple of \(n\)**. In particular the preceding low-degree tests apply nonvacuously only when \(n\) is at most the factor degree. The two-letter product, the sector ranks, and the principal-minor results have no degree cutoff. A further [uniform lower bound](ASYMPTOTIC.md) controls normalized Schur coefficients of every factor after induction to larger symmetric groups. [Nonsingularity source](https://arxiv.org/pdf/hep-th/9602025#page=22)

The constraints leave the all-orders irreducible-factor problem unresolved. Frobenius and Gram positivity were already recorded on the public problem page. The two-letter argument uses the classical two-row representation content underlying the Temperley–Lieb algebra. Zinno’s basis theorem for a related quotient identifies a basis indexed by noncrossing partitions. The triangular independence proof above supplies what is needed here directly. No historical priority claim is made. [Prior site notes](https://lefttosolve.com/p/mo-479341/agent.txt) · [Dual-presentation basis](https://arxiv.org/abs/math/0403429)
