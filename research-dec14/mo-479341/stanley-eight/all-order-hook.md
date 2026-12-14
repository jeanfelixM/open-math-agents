# The hook specialization of Stanley's matrix as a symplectic Gram determinant

Let $H$ be the full power-sum meander matrix of order $n\ge2$. For the specialization $p_j=1-(-t)^j$, put $K_n(t)=H/(1+t)$. We obtain a description of $K_n$ in all orders and an exact obstruction at order eight. The polynomial $\det K_8(t)$ is divisible by
$$
14t^8+208t^7+1181t^6+3232t^5+4526t^4+3232t^3+1181t^2+208t+14 .
$$
This primitive irreducible octic has nonreal zeros. Its multiplicity is exactly 16 at order eight and at least $2^{n-4}$ at every order $n$ divisible by eight. The full determinant itself has Schur-positive coefficients by the character Gram proof. The result concerns the extra assertion of real-rootedness that might have been used to control its individual factors. [Stanley's question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders)

## Why specialize here?

For a homogeneous symmetric function $F$ of positive degree $d$,
$$
 F[1-(-t)]=(1+t)\sum_{k=0}^{d-1}[s_{(d-k,1^k)}]F\;t^k .
$$
Here the bracket on the left abbreviates the displayed power-sum specialization. One proof expands a Schur function on one ordinary and one odd letter: the skew-Cauchy formula gives $s_\lambda[1-(-t)]=\sum_{\mu\subseteq\lambda}s_\mu(1)s_{\lambda'/\mu'}(t)$. A surviving $\mu$ has one row and $\lambda/\mu$ must be a vertical strip. Only hooks survive, with their two possibilities giving $(1+t)t^k$. Alternatively the complete-function series $(1+tu)/(1-u)$ gives the same formula by Jacobi–Trudi. If the full specialized determinant had only real nonpositive zeros, then so would the hook-coefficient polynomial of every normalized full-determinant factor. Its orientation is positive on the positive axis: use the positive definite specialization for the signed two-letter alphabet with masses $1/(1+t),t/(1+t)$ connected to the all-dust character by scaling the atoms and turning the residual mass into dust. Equivalently add $p_1$-dust to this alphabet along the character Gram contraction. This path is positive definite in its interior, and the triangular argument below handles the endpoint. Such a polynomial has nonnegative coefficients. Real-rootedness at this specialization would therefore have proved every hook coefficient nonnegative. At order eight that sufficient hypothesis fails.

## An all-order exterior-power model

Let $r=n-1$. In each parity class of the $2n$ sites take the real $r$-dimensional zero-sum subspace. Let $E$ be their orthogonal direct sum. The bijection from even to odd partners in a matching $u$ restricts to an isometry $P_u$ between these two spaces. For a fixed positively oriented orthonormal basis $e_1,\ldots,e_r$ of the even zero-sum space put
$$
 v_u=\bigwedge_{a=1}^r(e_a+P_ue_a),\qquad T_t=I_{\rm even}\oplus tI_{\rm odd}.
$$
The $(u,v)$ entry of the Gram matrix $\langle v_u,(\bigwedge^r T_t)v_v\rangle$ is $\det(I+tP_u^*P_v)$. The corresponding determinant on the *full* permutation space equals $\prod_{D}(1-(-t)^{|D|})$ over cycles of the relative permutation. Removing its constant line gives the required $K_n(t)$.

In the $2n$-site space use the alternating form with matrix $\Omega_{ij}=(-1)^{i+j}\operatorname{sgn}(j-i)$, indices starting at zero. It is nonsingular: removing the diagonal parity signs leaves the matrix $S_{ij}=\operatorname{sgn}(j-i)$; subtracting consecutive equations in $Sx=0$ forces $x_i+x_{i+1}=0$, and the first equation then forces $x_0=0$. Moreover $\Omega\mathbf1$ has coordinates $-(-1)^i$. Its symplectic quotient $\mathbf1^{\perp_\Omega}/\mathbb R\mathbf1$ identifies with $E$ by taking the Euclidean complement of the constant line inside $\mathbf1^{\perp_\Omega}$. Thus its restriction to $E$ is nondegenerate. For two distinct chords of a noncrossing matching the corresponding vectors $e_i+e_j$ pair to zero under $\Omega$. For disjoint chords this follows by summing opposite endpoint parities on one chord. For nested chords the two inner endpoints lie on the same side of each outer endpoint, and the same cancellation applies. Hence every graph of $P_u$ is Lagrangian in $E$.

Let $Q:\bigwedge^rE\to\bigwedge^{r-2}E$ be contraction with the restricted form. For $r\ge2$ it is surjective. In a Darboux basis contraction $Q$ and multiplication $L$ by the matching Darboux bivector are adjoints for the auxiliary metric making that basis orthonormal. They satisfy $[Q,L]=(r-j)I$ on exterior degree $j$, verified on the basis by counting empty and full pairs. Thus $\|Lw\|^2=\|Qw\|^2+(r-j)\|w\|^2$ for $j<r$, so $L$ is injective on degree $r-2$. (For $r=1$ the target of $Q$ is zero.) It follows that
$$
 \dim\ker Q=\binom{2r}r-\binom{2r}{r-2}=C_n .
$$
The $v_u$ lie in this kernel. They are independent: extend them by wedging with the common constant vector. Up to a nonzero constant each then becomes the wedge of $n$ chord vectors, one per chord. Its supporting coordinates choose exactly one endpoint per chord. The lexicographically least increasing tuple consists of all the left endpoints. These tuples recover the matching by the parenthesis stack, and sorting by them yields a triangular minor with nonzero diagonal. The $v_u$ consequently form a basis for the entire primitive middle exterior space $\ker Q$. This identification uses the full set of noncrossing matchings. Related Catalan-dimensional slices of Grassmannians and electrical networks appear in Lam's work; no priority claim for the geometry is made here. [Lam, *Electroid varieties and a compactification of the space of electrical networks*](https://arxiv.org/abs/1402.6261)

## The complementary determinant

For invertible $T=T_t$ denote $G=\bigwedge^r T$. With adjoints in the original Euclidean structure,
$$
 \frac{\det K_n(t)}{\det K_n(1)}
 =\det(G)\frac{\det(QG^{-1}Q^*)}{\det(QQ^*)}.
$$
Take orthonormal bases for $\ker Q$ and its perpendicular complement. The complementary minor identity for $G$ gives the formula since $Q$ is an isomorphism from the latter complement onto its target. It suffices to prove it for positive $t$, and then continue rationally.

Write $L_\omega=Q^*$ for exterior multiplication by the Euclidean bivector corresponding to the restricted form. Put $\beta=(T^{-1})^*\Omega$, where this star is **pullback of a bilinear form**, with matrix $T^{-1}\Omega T^{-1}$. Functoriality of contraction yields
$$
 QG^{-1}Q^*=(\bigwedge^{r-2}T^{-1})\,\iota_\beta L_\omega .
$$
So outside $t=0$ it suffices to study $\iota_\beta L_\omega$. For $t>0$ the product $-\beta\omega$, with the matrices in a Euclidean orthonormal basis, has eigenvalues $\eta_1,\eta_1,\ldots,\eta_r,\eta_r$. Indeed it equals $-(T^{-1}\Omega)^2$, whose square root before squaring is similar to a real skew matrix. It has a simultaneous Darboux basis in which $\omega=\sum e_i\wedge f_i$ and $\beta=\sum\eta_i e_i^*\wedge f_i^*$. To see this, $-\beta\omega$ acts on covectors self-adjointly for the skew pairing defined by $\omega$, hence distinct eigenspaces are symplectically orthogonal. Each eigenspace is symplectic and on it $\beta$ is determined by $\omega$ and that eigenvalue. Taking a Darboux basis there gives the asserted description, including repeated eigenvalues.

Fix a set of singly occupied Darboux pairs, specifying the chosen vector in each. Let $U$ be the remaining $2j+2$ pairs. A monomial in degree $r-2$ with those singles is specified by the $j$ full pairs $I\subset U$. The operator adds one full pair, then removes one with weight $\eta_i$. This preserves the span and gives a matrix $M_{U,j}$. Two-vectors commute, so no relative minus signs occur in this basis. For $j=1$, $|U|=4$, the entries in column $i$ are $\sum_{k\in U}\eta_k-\eta_i$ on the diagonal and $\eta_i$ off the diagonal. Direct expansion (or the determinant lemma for a diagonal matrix plus a rank-one matrix) gives
$$
 \det M_{U,1}=4\Big(\prod_{i\in U}\eta_i\Big)
 \left[\Big(\sum_{i\in U}\eta_i\Big)\Big(\sum_{i\in U}1/\eta_i\Big)-4\right].
$$
The complementary determinant is a product of all such sector determinants, including the other $j$'s and choices of singles. This factorization of the specialized determinant, applicable in every order, is useful for testing stronger conjectures.

## Four active pairs at order eight

To obtain the parameters $\eta$, use each nonconstant Fourier mode $q^n=1$ in the two parity classes, with entries $q^i$ on the parity indices $0\le i<n$. On this two-dimensional block the restricted $\Omega$ has matrix
$$
 \begin{pmatrix}a&-(a+1)\\-(a-1)&a\end{pmatrix},\qquad a=(1+q)/(1-q).
$$
Indeed the projection of $\sum_j\operatorname{sgn}(j-i)q^j$ onto the zero-sum space is $a q^i$ (the remaining term is constant). The two mixed blocks add or subtract the diagonal before inserting the parity sign. The eigenvalues $\ell$ of $T^{-1}\Omega$ on the block satisfy $\ell^2-a(1+1/t)\ell+1/t=0$. Opposite Fourier modes contribute opposite $\ell$'s, thus contributing the double multiplicity for $\eta=-\ell^2$. For $q=e^{2\pi i k/n}$ with $0<k<n/2$ each inverse pair of modes gives two paired parameters $\eta$ of the form $t^{-1}y,t^{-1}y^{-1}$, with
$$
 y+y^{-1}=2+\cot^2(\pi k/n)z,\qquad z=(1+t)^2/t.
$$
For even $n$ the leftover mode $q=-1$ contributes one parameter $1/t$.

At $n=8$ take the two parameters of $k=2$, one from $k=1$ and one from $k=3$. The remaining three pairs can be made singly occupied. Denote the three reciprocal sums by $A=2+z$, $B=2+(3+2\sqrt2)z$, $C=2+(3-2\sqrt2)z$. Choosing one of the two reciprocal roots from each of $B,C$ gives four choices, with signs $s,h\in\{1,-1\}$. The bracket in $\det M_{U,1}$ equals
$$
 A^2+A(B+C)+(BC-sh\sqrt{(B^2-4)(C^2-4)})/2-2.
$$
Multiplying one copy for each possible sign of $sh$ therefore gives, up to a nonzero constant,
$$
 (2A^2+2A(B+C)+BC-4)^2-(B^2-4)(C^2-4)
 =16(14z^4+96z^3+213z^2+156z+36).
$$
These factors divide the product formula as an identity in the algebraic functions of $t$. All remaining sector determinants are bounded locally at every finite nonzero $t$, since all their entries are polynomials in the $\eta_i$, roots of monic quadratics with coefficients holomorphic there. The $\eta$'s are also nonzero there, having reciprocal-pair product $t^{-2}$. The omitted exterior-power determinants are powers of $t$ times nonzero constants. Therefore every zero of the displayed quartic gives a zero of $\det K_8$ at both solutions of $z=(1+t)^2/t$. The quartic is square-free, has discriminant $-29\,735\,424$ and is nonzero at $z=0,4$, so these are eight distinct nonzero zeros and give the stated polynomial divisor. A real $t$ always gives real $z$, while the negative quartic discriminant forces two nonreal roots. The proof carries over unchanged to any $n$ divisible by eight, using the modes $k=n/8,n/4,3n/8$ and singly occupying all other pairs. Each of the two values of $sh$ occurs twice, and each set of four active pairs occurs for $2^{r-4}$ choices of its singly occupied complement. Thus the product contains the octic to power at least $2^{r-3}=2^{n-4}$. Boundedness of all remaining factors gives that order of vanishing even at a branch point.

**Scope.** The same octic has strictly positive coefficients. Its presence does not refute Schur positivity. It excludes the stronger real-rootedness approach for the actual full matrix at every multiple of eight. Whether every hook coefficient of every rational irreducible factor is nonnegative remains open here, as does the full all-orders conjecture.

## Exact multiplicity at order eight

The [independent checker](all_order_hook_check.py) constructs all 1,430 matchings from the parity bijections in $S_8$, assembles the actual full $K_8(t)$ by the cycle types of their relative permutations, and evaluates it in prime fields. The octic is primitive and irreducible modulo 19 with its degree preserved, hence irreducible over $\mathbb Q$. At the simple root $t=7$ modulo 157 the kernel has dimension 16. For a kernel basis $Z$ the checker obtains $\det(Z^T K'_8(7) Z)=58\pmod{157}$ with its recorded elimination convention.

This proves an upper bound of 16 for the multiplicity over $\mathbb Q$: complete $Z$ to a basis. For a symmetric form its restriction to any complement of the radical is nondegenerate. In that basis the kernel block of $K_8(7+h)$ begins with $hZ^T K'_8(7) Z$ and both off-diagonal blocks are $O(h)$. Taking the Schur complement of the invertible block gives vanishing order exactly 16 modulo 157. Since $K_8$ has integer polynomial entries, Gauss's lemma implies that a higher power of the primitive octic dividing $\det K_8$ in characteristic zero would still divide it modulo 157. The lower bound proved above therefore attains equality. The same checker finds ranks 1,414 at $t=45$ modulo 157 and at $t=76,148$ modulo 163, and full rank at $t=2$ in both fields. These additional evaluations are consistency checks. Reproduce with `python -B all_order_hook_check.py` from this directory, using NumPy, SymPy and python-flint.
