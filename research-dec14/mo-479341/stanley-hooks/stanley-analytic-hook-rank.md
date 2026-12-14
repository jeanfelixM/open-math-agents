# Exact hook ranks and the Dyck midpoint

For [Stanley’s refined meander matrix](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders), fix $n\ge1$. Let $C_n$ be the Catalan number, let $f$ run through the partner permutations of the noncrossing matchings, and write
$$
 b_i=\binom ni-\binom n{i-1},\quad 0\le i\le\lfloor n/2\rfloor,\qquad
 B_n=\left(1+\frac{\mathbf1_{n\text{ odd}}}{n}\right)
      \binom{n}{\lfloor n/2\rfloor}^{\!2}-C_n .
$$
Here and below out-of-range binomial coefficients are zero.

**Rank theorem.** For $0\le j\le n-1$, the dimension of the span of matrix coefficient functions on these $f$ for the hooks $(n-i,1^i)$ with $0\le i\le j$ is
$$
 R_j=\sum_{i=0}^{\min(j,\lfloor n/2\rfloor)} b_i^2.                       \tag{1}
$$
In particular this agrees at every level with the corresponding two-row filtration, although the two spans can differ as subspaces. Set $R_j=C_n$ also for $j\ge n$.

**Hook support of the full determinant.** Its nonzero coefficients at shapes $(n C_n-r,1^r)$ are exactly the strictly positive interval
$$
 \frac{n C_n-B_n}{2}\;\le\;r\;\le\;\frac{n C_n+B_n}{2}-1.                \tag{2}
$$
There are $B_n$ such shapes. This number is also the sum of the heights at time $n$ of all Dyck paths of length $2n$.

**A restriction on each divisor.** For a nonconstant rational divisor $F$ monic in $p_1$ with $k=\deg_{p_n}F$ and weighted degree $nk$, its hook coefficients can be nonzero only for
$$
 L_n(k)\le r\le nk-1-L_n(k),\qquad
 L_n(k)=\sum_{j\ge0}(k-R_j)_+.                                      \tag{3}
$$
This is a vanishing statement. The support need not fill this bound by the argument here. A separate [half-plane theorem](stanley-analytic-hurwitz.md) and its [extension](stanley-analytic-hurwitz-extension.md) give hook positivity for every divisor at orders twelve, thirteen and fourteen.

## 1. The filtered primitive space

We use the [exterior construction](../stanley-eight/all-order-hook.md). Let $r=n-1$ and let $E=E_e\oplus E_o$ be the direct sum of the real zero-sum subspaces on the even and odd sites, both of dimension $r$. Write $P_f:E_e\to E_o$ for the coordinate isometry induced by $f$, and
$$ w_f=\bigwedge_{a=1}^r (u_a+P_fu_a) $$
for a fixed oriented orthonormal basis $u_1,\ldots,u_r$ of $E_e$. The degree-$i$ coordinates in the odd summand are, up to fixed signs, the matrix coefficients of $\bigwedge^i P_f$. The $i$th exterior power of the zero-sum permutation representation is the hook $(n-i,1^i)$. For example, the exterior power of the full permutation representation is induced from the sign on $i$ letters and the trivial representation on the other letters. Pieri gives two consecutive hooks, and splitting off the constant line proves the identification by induction.

For clarity, the primitive-space facts used here can be seen as follows. On the full sites the alternating form with entries
$$ \Omega_{ab}=(-1)^{a+b}\operatorname{sgn}(b-a) $$
is nondegenerate. Conjugate away the diagonal signs and subtract consecutive kernel equations, which forces alternating coordinates and then zero in the first equation. The constant vector has symplectic perpendicular equal to the subspace where the two parity sums agree. Modulo the constant vector this is $E$, so the restricted form is nondegenerate. Distinct chord vectors $e_a+e_b$ of one matching pair to zero for this form by cancellation of the opposite parities and the absence of crossings. Thus each $w_f$ belongs to the kernel of contraction $\iota_\Omega:\bigwedge^r E\to\bigwedge^{r-2}E$.

The $w_f$ are independent. Wedging with the common constant vector gives, up to nonzero scalars, the wedges of the chord vectors in each matching. Their supporting coordinate subsets choose one endpoint per chord and have distinct lexicographically first subsets by parenthesis matching. The kernel of contraction has dimension $\binom{2r}{r}-\binom{2r}{r-2}=C_n$, by the elementary exterior-chain decomposition below. Hence these vectors form a basis of that kernel.

In the dual exterior algebra put $L$ equal to multiplication by the two-form $\Omega$. Since this is the transpose of contraction, the coefficient space in question is the quotient
$$
   \bigwedge^r E^*/L\bigwedge^{r-2}E^*.
$$
The filtration at $j$ is the image of monomials with at most $j$ factors outside the subspace $\operatorname{ann}(E_o)=E_e^*$. This follows from the coordinate description of $w_f$ and is independent of which complement of the annihilator we select.

### Elementary exterior chains

On any symplectic space of dimension $2h$ choose a Darboux basis in which the multiplying two-form is $x=\sum_{j=1}^h a_j\wedge b_j$. In the auxiliary inner product making the wedge monomials orthonormal, let $D$ be the adjoint of multiplication by $x$. Counting empty and full pairs gives $[D,x]=(h-i)I$ on degree $i$. Thus multiplication is injective below degree $h$. For $0\le i\le h$ the primitive vectors of degree $i$, those in the kernel of $D$, have dimension $p_i=\binom{2h}i-\binom{2h}{i-2}$. For a primitive vector $v$ one has
$$
 D x^a v=a(h-i-a+1)x^{a-1}v.
$$
This follows by commuting through the powers. Taking norms gives a chain of length $h-i+1$, ending in $x^{h-i}v$, followed by zero. Such chains from orthogonal primitive bases form a direct sum. At a fixed total degree, move the smaller power to the other side of the inner product to see orthogonality of distinct chains. They span up to middle degree by the decomposition into the image of $x$ and the kernel of its adjoint, then in higher degree by symmetry of both the chain dimensions and the binomial dimensions. On a given chain the vector space, with multiplication, is modeled by $\mathbb R[x]/(x^{h-i+1})$ shifted to start in degree $i$.

### Odd $n$

The restriction of $\Omega$ to $E_o$ is the compression of the matrix $\operatorname{sgn}(b-a)$ on the single parity class. On a nonconstant Fourier mode $q^a$, $q^n=1$, this compression has eigenvalue $(1+q)/(1-q)$ by the geometric series. Hence for $n$ odd it is nonsingular. Choose the symplectic complement to $E_o$ for the other summand. In the dual decomposition, that summand gives the low-cost covectors annihilating $E_o$, and the second summand gives the odd covectors costing one unit in the filtration.

Now $r=2h$. Denote the two exterior multipliers by $x,y$ in the low and high summands respectively. The full multiplier is $x+y$. Fix primitive generators of degrees $i,j$ in the two summands. In the quotient their tensor of chains is given by
$$
 \mathbb R[x,y]/(x^{h-i+1},y^{h-j+1},x+y).
$$
A term in the required total degree $2h$ has ordinary polynomial degree $h-(i+j)/2$. Substituting $y=-x$ shows that it survives precisely when $i=j$, and then gives one dimension. The smallest odd cost is $i$, realized by using only powers of $x$. Thus the increment at cost $i$ is $p_i^2$, which is $b_i^2$ since $2h=n-1$. The argument includes $n=1$.

### Even $n$

Here $r=2h+1$. The same Fourier calculation shows a one-dimensional radical in $E_o$ coming from the mode $q=-1$. Split off a nondegenerate complement to that radical inside $E_o$, of dimension $2h$. In its symplectic perpendicular take a Darboux pair containing the radical vector, then take the remaining symplectic complement, also of dimension $2h$. In dual coordinates the two $2h$-dimensional spaces have costs zero and one as before. The extra pair consists of $u$ of cost zero and $v$ of cost one. Indeed the annihilator of $E_o$ consists of the low summand and $u$. Put $z=u\wedge v$. The multiplier is $x+y+z$.

In the component using just one of $u,v$, multiplication by $z$ vanishes. The preceding calculation contributes $p_i^2$ at cost $i$ using $u$ and another $p_i^2$ at cost $i+1$ using $v$. In the component using the empty or full pair, each pair of primitive generators gives
$$
 \mathbb R[x,y,z]/(x^{h-i+1},y^{h-j+1},z^2,x+y+z).
$$
The required ordinary polynomial degree is $(2h+1-i-j)/2$, hence $i,j$ have opposite parity. Suppose first $j>i$. Replacing $x$ by $-y-z$ bounds the degree by $h-j+1$, forcing $j=i+1$. At this equality the target has dimension one, spanned by $y^{h-j}z$. It is also represented by the nonzero multiple $x^{h-i}$, since $h-i=h-j+1$. No relation kills this term, as the remaining $x$-power relation is one degree higher. The minimum odd cost is $j$, using the latter representative. If $i=j+1$, the analogous surviving monomial $x^{h-i}z$ has odd cost $j+1=i$. A lower cost is impossible because it would need $x^{h-i+1}$ alone, which vanishes. Larger differences again contribute nothing.

Each chain component respects the filtration, so these minima add directly in computing its successive dimensions. With $p_i$ extended by zero off $0\le i\le h$, the increment at level $i$ is
$$ p_i^2+p_{i-1}^2+2p_i p_{i-1}=(p_i+p_{i-1})^2=b_i^2 $$
by Pascal’s identity. This proves (1).

## 2. First and last exponents

Under $p_j=1-(-t)^j$, write $H_n=(1+t)K_n(t)$. The character Gram expansion gives
$$
 K_n(t)=\sum_{i=0}^{n-1}t^i G_{(n-i,1^i)}.
$$
Each coefficient is a positive semidefinite Gram. In the Cauchy–Binet expansion of $\det K_n(t)$, the least power achieved by a nonsingular row basis is
$$ Q_n=\sum_{i=0}^{\lfloor n/2\rfloor} i b_i^2 $$
by (1) and the minimum-weight basis algorithm. There is no cancellation because the coefficients are squared minors. Conjugating all hook shapes tensors the partner representations with the sign, so $t^{n-1}K_n(1/t)$ is diagonally sign-conjugate to $K_n(t)$. The greatest power in the determinant is $(n-1)C_n-Q_n$.

Even if some powers in between are missing, any two row bases can be connected by exchanges of one row at a time. Indeed add a desired basis row, find its unique dependence with the current basis and discard a row outside the desired basis that occurs in that dependence. Each exchange changes the exponent by at most $n-1$. Consequently there is no gap between consecutive supporting exponents larger than $n-1$. The full hook polynomial is $(1+t)^{C_n-1}\det K_n(t)$, and $C_n\ge n$. Therefore all exponents from $Q_n$ to $n C_n-1-Q_n$ have positive coefficients.

For a divisor $F$ the nonsingular connected matrix $A=[p_n]H_n$ gives $\deg F=nk$ and constant nonzero leading coefficient in $p_n$, by the [connected-matrix degree argument](../stanley-structure/STRUCTURE.md). After the hook substitution, every $k$-minor of $H_n$ has order at least $L_n(k)$ at $t=0$ by the same row-rank constraint. The sum in (3) is the sum of the $k$ smallest costs in the list with $b_i^2$ copies of cost $i$. Any choice of $k$ rows with lower total cost is dependent. This works for nonprincipal minors as well by rectangular Cauchy–Binet.

Changing $p_n$ by an additional variable $w$ adds $wA$ to $H_n$. Hence up to its nonzero leading coefficient in $p_n$, the value of $F$ after hook substitution is a product of $k$ eigenvalues of $A^{-1}H_n$ over an algebraic closure, counted with multiplicity. Such a product is an eigenvalue of its $k$th exterior power by triangularization. That matrix is divisible entrywise by $t^{L_n(k)}$. Dividing it by this power preserves regularity at zero. Its eigenvalue obtained from $F$ is rational and cannot have a pole by the monic characteristic relation. Dividing the specialization of $F$ by $1+t$ preserves this order. Applying the same argument to the sign-conjugate factor $\omega F$ reverses the hook coefficients and gives the upper bound. This proves (3).

## 3. Dyck midpoint and the sharp primitive degree bound

For a Dyck path of length $2n$, the number of prefixes of length $n$ ending at height $n-2i$ is $b_i$ by reflection. The reversed suffix gives the same count independently. Thus the sum of midpoint heights equals
$$
 \sum_i (n-2i)b_i^2=n C_n-2Q_n.
$$
To evaluate it put $a_i=\binom ni$ and $g_i=n+1-4i+4i^2/n$. The identity
$$ (n-2i+1)(a_i-a_{i-1})^2=g_i a_i^2-g_{i-1}a_{i-1}^2 $$
is checked by the ratio of adjacent binomial coefficients. Summing from zero through $\lfloor n/2\rfloor$ and subtracting $\sum_i b_i^2=C_n$ gives exactly $B_n$. This finishes (2).

The same number with index $m$ is the sharp centered exponent bound used in the [cyclotomic hook certificates](stanley-analytic-hurwitz-extension.md). To see this, write $V$ for the incidence matrix of the primitive noncrossing columns on $2m$ labels in the [smaller determinant](stanley-analytic-hurwitz.md). Its rows are labeled by $m$-subsets $S$. For a chosen coordinate set $A$ of size $k$, use row weight $2|S\cap A|-k$. Because the column space of $V$ is invariant under every permutation of the labels, the maximum total weight of an independent row basis depends only on $k$. Take $A$ to be the first $k$ positions. In any nonzero determinant term, the chosen orientation $S$ for a matching contains at most as many points of $A$ as the set of all left endpoints in that matching. The latter weight is precisely the height of its Dyck path at step $k$. The triangular minor taking the left endpoints for every matching simultaneously attains this bound. Hence the maximum basis weight equals the sum of all Dyck heights at $k$.

These height sums are symmetric and concave in $k$. For concavity compare the frequencies of an up-step then down-step and of a down-step then up-step at consecutive positions. Swapping the latter to the former never violates nonnegativity, giving an injection. The midpoint therefore maximizes the sum. Taking the maximum over coordinate sets, as in the exponent argument of the cyclotomic certificates, gives $B_m$. This also proves the certificate weight bounds without row reduction.

## 4. A sector free of hook roots in every order

Put $M=\lfloor(n-1)/2\rfloor$. For $n\ge3$ every nonzero hook root $t$ of every rational divisor satisfies
$$ |\arg t|>\frac{\pi}{2B_M}, $$
with the principal argument. This bound is weaker than a full half-plane bound in high orders. It follows directly from the centered exponent estimate.

Indeed the reduced determinants in the exterior formula have $2m$ active labels with $m\le M$. Set $z=(1+t)^2/t$. In the indicated closed sector for $t$ one has $|\arg z|\le |\arg t|$, since $z=2+t+t^{-1}$ and $|\arg t|\le\pi/2$. For every nontrivial label $y$ with $y+y^{-1}=2+c z$, $c>0$, one has $|\arg y|\le |\arg z|$ when $|\arg z|\le\pi/2$, with strict inequality off the positive real axis. To check this choose the reciprocal with modulus $\rho\ge1$, write $y=\rho e^{i\theta}$ and use
$$
 (\rho+\rho^{-1})\cos\theta=2+c\operatorname{Re}z,\qquad
 (\rho-\rho^{-1})\sin\theta=c\operatorname{Im}z.
$$
For nonreal $z$ with positive real part, comparing the absolute tangents reduces to $(\rho+\rho^{-1})\cos\theta-2<(\rho-\rho^{-1})\cos\theta$, which holds since $\rho>1$. The boundary case of a purely imaginary nonzero $z$ also follows from the first equality.

Center the primitive determinant by the common scalar $\prod_i y_i^{-C_m/2}$ using principal arguments. Every resulting monomial has argument in $(-\pi/2,\pi/2)$ because its centered exponent sum in absolute value is at most $B_m\le B_M$. The last inequality follows by enclosing a Dyck path within an additional outer arch, which increases its midpoint height. All coefficients are nonnegative by Cauchy–Binet and the determinant is nonzero at unit arguments. The real part after centering is strictly positive. The exterior determinant test excludes such a root. In orders one and two the hook determinant can be read directly, and there is no active label pair to test.

### Two or four active labels

There is a stronger all-order statement for the two smallest primitive blocks. Neither can give a zero with $\operatorname{Re}z\ge0$, even for labels drawn from arbitrary real positive mode parameters. The block with two labels has determinant $y_1+y_2$, which is nonzero by the positive real parts just proved. For four labels, expansion in either of the two noncrossing columns gives
$$
 \Delta(y)=\left(\prod_i y_i\right)
          \left[\left(\sum_i y_i\right)\left(\sum_i y_i^{-1}\right)-4\right].
$$
For real $z\ge0$ all labels are positive and the bracket is at least 12 by Cauchy–Schwarz. For $\operatorname{Im}z>0$ and $\operatorname{Re}z\ge0$ the labels have the form
$$ y(a)=\exp\big(2\operatorname{arsinh}(a\sqrt z)\big),\qquad a\in\mathbb R, $$
where $a=\pm\sqrt c/2$ or $a=0$. Along the real parameter line the logarithm has derivative $2\sqrt z/\sqrt{1+a^2z}$, whose real and imaginary parts are both positive. Consequently both the modulus and argument of the labels are strictly increasing in $a$. The arguments stay between $-\pi/2$ and $\pi/2$ by the positive real parts. For two distinct parameters the ratio of the larger to the smaller label has modulus $\rho>1$ and argument $0<\phi<\pi$. Its sum with the inverse has imaginary part $(\rho-\rho^{-1})\sin\phi>0$. Summing over unordered pairs shows that the bracket has positive imaginary part unless all labels coincide, in which case it equals 12. The lower half-plane follows by conjugation. Thus possible half-plane obstructions must involve at least six active labels.

The [signed-minor checker](stanley-analytic-hook-check.py), using the [matching enumerator](stanley-analytic-check.py), verifies (1) by modular elimination through order seven and the midpoint formula by binomial arithmetic through order 150. The all-order proofs are independent of this finite comparison.
