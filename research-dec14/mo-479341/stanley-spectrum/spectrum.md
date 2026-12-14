# A two-component spectrum and a lower bound for the distinguished factor

Use the primitive-wedge notation and equations (2)–(3) of [the continuation proof](odd-distinguished.md). The arguments here include even orders. Let $n\ge 2$, write $r=n-1$, and put
$$
 A=T_{(n)},\qquad
 B=\sum_{a=1}^{\lfloor n/2\rfloor}a(n-a)T_{(n-a,a)},\qquad
 b=\frac n2\sum_{j=1}^{n-1}\csc(\pi j/n),\qquad
 L=\operatorname{lcm}(2n,4).
$$
Here $T_\lambda$ is the indicator of the specified half-cycle type. In particular equal parts of a two-component type are counted once. Let $F_*$ denote the distinguished monic simple absolutely irreducible rational factor at the one-letter alphabet. Throughout both arguments, monicity is in $p_1$, preserved by $\omega$. Thus $\omega F$ means its literal image, with no change of scalar.

1. The eigenvalues of $A^{-1}B$ are
$$
        \frac n2 \sum_{j=1}^{n-1}\epsilon_j\csc(\pi j/n).
        \tag{4}
$$
Use every vector $\epsilon\in\{0,1,-1\}^{n-1}$ with an even number $2a$ of zero coordinates, with multiplicity $C_a$ for each such vector, and aggregate coincidences. This operator is diagonalizable over $\mathbb R$. In particular the top eigenvalue $b$ is simple.

2. Suppose $F$ is any nonconstant monic divisor of $\det H$ of $p_n$-degree $k$. Its weighted degree is $nk$. The polynomial
$$
     J_F(u)=\lim_{v\to 0}v^{-2k}
      F\left(p_j=1-(1-v)^j\ (j<n),\ p_n=u v^2\right)
      \tag{5}
$$
exists and has degree $k$. Its roots are negatives of selected values of (4), respecting multiplicities. In particular $J_{F_*}(-b)=0$. For even $n$ one also has $J_{F_*}(b-n)=0$.

3. The $p_n$-degree of $F_*$ is at least $\varphi(L)/2$. For even $n\ge6$ the bound improves to $\varphi(2n)$. Thus the weighted degree is at least $n\varphi(n)$ for odd $n$ and $n\varphi(2n)$ for even $n\ge6$. These estimates hold without assuming that any full dihedral block is irreducible.

## 1. Compression and differentiation

Take $x,y$ arbitrary, $p_j=x^j-y^j$ for all $j$ and $T=xI_{W_e}\oplus yI_{W_o}$. Let $K(x,y)$ be the compression $\Pi\bigwedge^r T|_{\mathcal P}$. The determinant calculation of the continuation proof now gives
$$
                      A^{-1}H=n(x-y)K(x,y)
$$
in the basis of graph wedges. This identity holds polynomially also when $x=y$. The Darboux construction of (2) applies with $\alpha=(x+y)/2$, $\beta=(x-y)/2$, $d=\beta c$ and $\tau=xy$ on each of the $\lfloor(n-1)/2\rfloor$ ordinary real Fourier planes. For even $n$ there is one more Fourier mode, of $D$-eigenvalue zero. There the skew form on the two parity copies is $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$. Flipping the odd basis vector makes it standard Darboux and leaves $T=\operatorname{diag}(x,y)$ unchanged.

At $x=1,y=1-v$, the first two terms in $H$ are
$$
 H=nv A+v^2\left(B-\tfrac{n(n-1)}2 A\right)+O(v^3).
$$
Indeed $p_j=jv-\binom j2v^2+O(v^3)$, and an overlay with three or more components starts in order at least three. In Darboux coordinates write $T=(1-v/2)I+(v/2)Z$. By (2), $Z$ is the sum of
$$
 Z_1=\operatorname{diag}(h I_2,-h I_2),\qquad
 Z_2=\begin{pmatrix}0&cJ\\cJ&0\end{pmatrix}
$$
on the four-dimensional spaces, with $h=\csc(\pi j/n)$. On the leftover two-space take $Z_1=\operatorname{diag}(1,-1)$, $Z_2=0$. Let $\rho(X)$ be the derivation applying $X$ once, summed over all positions in a wedge. Differentiating gives
$$
             A^{-1}B=\frac n2\Pi\rho(Z)|_{\mathcal P}.
$$
The diagonal $Z_1$ is infinitesimally symplectic, so $\rho(Z_1)$ preserves $\mathcal P$. The other summand is self-adjoint relative to the alternating form and traceless. Its compression vanishes. Here is a direct proof. Write $a_i,b_i$ for all Darboux pairs, $\mathcal L$ for multiplication by $\sum a_i b_i$ and $\Lambda=\mathcal L^*$ for contraction in the auxiliary metric. For a skew $r\times r$ matrix $N$, take the contraction $D_N$ given by a two-form on the $a$ coordinates only. The commutator $[D_N,\mathcal L]$ is the derivation sending $a_i$ to a skew combination of the $b_j$ and killing all $b_i$. Indeed for contraction by $a_i^*\wedge a_j^*$ the commutator is $b_j\wedge\iota_{a_i^*}-b_i\wedge\iota_{a_j^*}$, taking the contraction to be $\iota_{a_j^*}\iota_{a_i^*}$. These span every such skew map. Interchange $a,b$ for the other off-diagonal block. Hence $\rho(Z_2)$ is a sum of such commutators. On $\mathcal P$, $\mathcal L$ kills every vector by middle degree and the projection kills the image of $\mathcal L$. This proves the claim without any assertion about nonlinear compressions.

We have thus diagonalized $A^{-1}B$ by restricting $\rho(Z_1)$. Choose the singly occupied Darboux pairs, each contributing either $+h$ or $-h$. The remaining $2a$ pairs are empty or full and must have $a$ full pairs. In this sector contraction is deletion of a full pair with unit coefficients, onto the $(a-1)$-subset space. Surjectivity follows from the usual up-down commutator at level $a-1$, or the Lefschetz commutator on the $2a$ pairs. Its kernel dimension is $\binom{2a}a-\binom{2a}{a-1}=C_a$. Relabeling the two copies of $h$ by $j,n-j$ gives precisely (4). The largest value uses every positive sign. For even $n$, reversing only the unique frequency with $h=1$ gives $b-n$, also simple. Every other change has a larger deficit since at least two zeros are needed and all other $h$ exceed one.

## 2. Passing to each divisor

Because $A$ is invertible, the $p_n$-leading coefficient of the entire determinant is the nonzero constant $\det A$ and that of each divisor must be constant. Weighted homogeneity follows by comparing the highest and lowest weights in a factorization. It gives the degree $nk$. Under (5), the full matrix is $v^2(uA+B)+O(v^3)$. Each divisor has $v$-order at most $2k$ from its nonzero coefficient at $u^k$. Summing these bounds with multiplicity gives the exact order $2C_n$ of the full determinant, so equality holds for all divisors. Their leading polynomials multiply to $\det(uA+B)$ with the appropriate multiplicities. This proves (5) and the spectrum selection assertion.

## 3. Continuing from the one-letter point to the top eigenvalue

Here the sign of $\tau=xy$ can be positive. Let $\mathcal U$ be the invariant span of paired diagrams and scalar labels constructed in the continuation proof on all ordinary four-dimensional spaces. Let $K_0(x,y)$ be its transfer with the normalized exterior operators of (3). When there are no such spaces take the transfer to be the one-dimensional identity. The normalization is harmless because each full diagram lies in the combined middle degree. For odd $n$ this is a restriction of $K(x,y)$. For even $n$, tensoring with the even basis vector of the leftover mode gives $xK_0(x,y)$ and tensoring with the odd basis vector gives $yK_0(x,y)$ as restrictions of $K(x,y)$. Indeed both singleton vectors are invariant for the local Lefschetz action.

For $x=1$ and $0\le y<1$ we claim $K_0(x,y)$ has a positive, simple, strictly dominant eigenvalue $\lambda(x,y)$ depending analytically on $y$. This follows from a proper cone carried by the five-dimensional local real vector space of (3), in the Cartesian basis for $V$. Use coordinates $(a,b,w)$ along $f,g_0,V$, and take the cone
$$
                         a\ge\|w\|,\qquad b\ge0 .
$$
For $\alpha,\beta>0$ the local matrix maps every nonzero point of this cone into its interior. First take $b=0$, $a=1$, and put $t=\langle w,z\rangle$. The outgoing $g_0$ coordinate is $G+Rt>0$ since $h>c$. The $f$ coordinate $F+Pt$ is positive, as $F-P=\alpha^2+\beta^2(h-c)^2$. Subtracting the squared norm of the outgoing vector part from the squared $f$ coordinate gives at least
$$
 (F+Pt)^2-(-P+(\tau-2d^2)t)^2-\tau^2(1-t^2)
                  =4\alpha^2(\beta h+dt)^2>0.
$$
For the pure $g_0$ ray this follows from $G>R$ and $H_0>0$. Addition proves the assertion for the full cone.

Take the cone generated by products of local cone elements. It is closed and pointed, since the local bases cut out by $a+b=1$ are compact and their tensor products have a compact convex hull in the slice where the tensor product of those linear functionals is one. It has interior and any product of interior vectors is interior. For the latter assertion, near each interior factor choose a finite family in the cone spanning its whole space and averaging to that factor. Tensor these families to express the product as a strictly positive combination of a spanning family. Thus the product of the local operators sends the nonzero cone into its interior. Averaging over simultaneous rotations preserves interior, since rotations preserve each local cone. Intersect the cone with $\mathcal U$ in its real Cartesian coordinates. This is a proper cone with relative interior, since $(f+g_0)^{\otimes\lfloor(n-1)/2\rfloor}$ lies in the ambient interior and in $\mathcal U$. The projected transfer preserves $\mathcal U$ by the diagram expansion even if its coefficients have mixed signs. It consequently maps the nonzero intersection strictly into relative interior.

For completeness, the finite-dimensional strict-cone Perron assertion follows by taking a compact base and normalizing the image to that base. Brouwer's theorem supplies an interior eigenvector $e$ with positive eigenvalue. Divide the operator by this eigenvalue. On the quotient by $\mathbb R e$ use the norm
$$
   \inf\{b-a: ae\le v\le be\}
$$
in cone order. For any nonconstant class both extremal inequalities become strict after one application, giving strict contraction by compactness of the unit sphere. Thus the positive eigenvalue is simple and strictly dominant. The implicit function theorem now proves analytic dependence.

At $x=1,y=0$ this eigenvalue is nonzero and agrees with the distinguished root by the rank-one specialization. Consequently $F_*$ vanishes for $p_j=1-y^j$ with the change
$$
                     p_n\longmapsto p_n-n(1-y)\lambda(1,y)
                     \tag{6}
$$
along $0\le y<1$. This uses the same identity theorem as in the continuation proof. For even $n$ the chosen singleton has scalar $x=1$, so (6) is unchanged. For all $n$, the top eigenvector of (4) is the wedge using all the $a$ coordinates in Darboux notation. On an ordinary cell it is $(f+g_0)/\sqrt2$. It thus belongs to the subspace just used. Near $y=1$ all eigenvalues of the transfer approach one. The simple largest slope of $K(1,1-v)$ for $v\downarrow0$ in that subspace is
$$
                    b/n-(n-1)/2,
$$
by the derivative computation and the top eigenvector. The strictly dominant eigenvalue has this slope. Indeed the matrix $(K-I)/v$ extends to the diagonalizable derivative, and its eigenvalues converge as a multiset to those of that derivative. The maximum first-order change in the moduli is uniquely attained at the largest slope. In (6) the new $p_n$ is therefore $-b v^2+o(v^2)$. Equation (5) gives $J_{F_*}(-b)=0$.

For even $n$ the other singleton also gives an actual branch. On $x=1-s,y=-s$, $0\le s\le1$, use the simple positive root $\lambda(x,y)$ of $K_0$ from the continuation proof, including its midpoint argument. The shifted $p_n$ for this singleton is
$$
                   p_n-n(x-y)y\lambda(x,y).
                   \tag{7}
$$
At $s=1$ the unique nonzero root belongs to $\omega F_*$. Therefore $\omega F_*$ vanishes along this entire branch, including $s=0$. To continue beyond $s=0$, use homogeneity for $x>0$ and put $y'=y/x$. The transfer is homogeneous of degree $n-2$ and the eigenvalue at $x=1,y'=0$ is simple, so the two analytic branches coincide there. This continues (7) along $x=1,0\le y<1$, even though the singleton itself has zero scalar at $y=0$. The additional multiplier $1-v$ changes the slope by $-1$. Consequently $J_{\omega F_*}(n-b)=0$. For any divisor of weight $nk$ one has
$$
           J_{\omega F}(u)=(-1)^{nk} J_F(-u).
$$
Indeed every surviving monomial uses $2k$ powers of $v$ at leading weight, counting $p_n$ twice. Its actual number of factors $p_j$ is thus $2k$ minus the exponent of $p_n$. This sign computation is legitimate before specializing the leading values of the other power sums. To see it with no cancellation issue, first substitute $p_j=vX_j$ for $j<n$ and $p_n=uv^2$ with all $X_j$ independent. The same full determinant order argument as in Section 2 applies, since its leading coefficient of $u^{C_n}$ is $\det A$. Now set $X_j=j$. Thus $J_{F_*}(b-n)=0$.

## 4. The field of the extreme slope

The number $b$ lies in the maximal real subfield of $\mathbb Q(\zeta_L)$. An automorphism represented by a unit $a$ modulo $L$ acts on each cosecant by
$$
      \csc(\pi j/n)\longmapsto
           (-1)^{(a-1)/2}\csc(\pi aj/n).
$$
The absolute values are permuted since multiplication by $a$ permutes the nonzero residues modulo $n$. Therefore $b$ is fixed exactly when all the signs on the right are positive. Choose the representative up to negation with $a$ reducing to $a_0\in[1,n-1]$ modulo $2n$. The term $j=1$ forces $a\equiv1\pmod4$. All sines $\sin(\pi a_0j/n)$ for $1\le j<n$ must then be positive. The sequence $\lfloor a_0 j/n\rfloor$ starts at zero and increases by at most one each step, so cannot stay even unless $a_0=1$. Together the congruences give $a=1\pmod L$. Hence $[\mathbb Q(b):\mathbb Q]=\varphi(L)/2$.

For even $n\ge6$, $n-b$ is outside this orbit. The value $n-b$ is $n$ above $-b$, and each changed sign costs at least $n$. Thus the only possible pattern in the orbit has the positive sign at $j=n/2$, the unique term of absolute value one, and negative signs elsewhere. A representative $a_0$ as above must have negative transformed sign at $j=1$ and the sine must remain positive for every $j<n/2$. This forces $a_0\equiv3\pmod4$ and $a_0(n/2-1)<n$ by the same step-size argument. For $n\ge6$ it implies $a_0<3$, impossible. Here $L=2n$. The two disjoint orbits of roots prove the stronger bound.

## Consequences and limits

The two-component condition is a constraint on each rational divisor, including the irreducible ones. It does not show that the full factor is the determinant of a constant invariant subspace. The degree estimate and the identity of the two odd-order distinguished factors are strict partial results toward Stanley's question.
