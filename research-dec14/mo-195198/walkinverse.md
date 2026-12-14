# An inverse theorem for the two-barrier walk

[Timothy Chow's problem](https://mathoverflow.net/questions/195198) asks whether a finitely supported integer walk with asymmetric jumps can exit every sufficiently large symmetric interval with equal probabilities on its two sides.

**Theorem.** Let $X$ be a nontrivial, finitely supported integer jump, and let $d$ be the gcd of its nonzero possible values. If the walk is eventually fair and
$$
\mathbb E X^2\le \frac32 d\,\mathbb E|X|,
$$
then $X$ has a symmetric law. There is no bound on the largest jump, and the proof permits arbitrary repeated roots and products of roots.

After span reduction, symmetry also follows if either mean first strict ladder height is at most $31/25$, or if the second-to-first moment ratio of either $X_+$ or $X_-$ is at most $13/9$. A separate test uses a Fourier tail of one of two explicit factors. The theorem leaves the general question open.

## Reduction to every barrier

Remove the span by replacing $X$ by $X/d$ and considering barriers at multiples of $d$. Write $p_j=\Pr(X=j)$ for the reduced law. The strong law of large numbers forces zero drift. For example, with positive drift the path has a finite minimum almost surely and exits on the right with probability tending to one. The support therefore has endpoints $-a,b$ with $a,b\ge 1$. For any fixed barrier $n\ge1$ the first exit time $\tau_n$ from $(-n,n)$ has finite expectation, by considering blocks of sufficiently many consecutive positive jumps.

Here is the finite recurrence argument used by earlier contributors to [the problem page](https://lefttosolve.com/p/mo-195198). A two-sided sequence $f$ solving $f(i)=\sum_j p_j f(i+j)$ on all of $\mathbb Z$ is determined by any $a+b$ consecutive values. Both extreme coefficients are nonzero, so the shift on this solution space is invertible. For the Dirichlet problem prescribe $-1$ on $[-n-a+1,-n]$ and $1$ on $[n,n+b-1]$. The map to these $a+b$ boundary values is invertible for every $n\ge1$. Indeed its kernel vanishes throughout the interior by optional stopping, hence vanishes identically by the recurrence. The value at zero is the difference of the two exit probabilities.

In a fixed basis the determinant giving the numerator of that value by Cramer's rule is a finite sum of products of entries of integer powers of the shift and its inverse, with constant factors. Such a sequence has the form $\ell(T^n v)$ for an invertible matrix $T$, by tensor products and direct sums. The characteristic polynomial of $T$ has nonzero constant term. Vanishing for all large $n$ therefore implies vanishing for all $n\ge1$. In particular every barrier is fair.

## Factors and the exit identity

Use the involution $f^*(z)=f(z^{-1})$ for real Laurent series. Write
$$
 P(z)=\mathbb E z^X,\quad q(z)=\frac{1-P(z)}{(1-z)(1-z^{-1})}
       = c\,u(z)v^*(z).
$$
Here $u,v$ are real polynomials without zeros on the closed unit disk, normalized by $u(1)=v(1)=1$, and $c=q(1)=\mathbb E X^2/2$. Such a factorization follows by separating the zeros inside and outside the unit circle. Indeed $q$ is a Laurent polynomial by centering. Its real part on the unit circle is positive because the span is one. Hence its winding number is zero and its inside zeros balance its pole at zero. An elementary coefficient comparison gives
$$
 q_j=\mathbb E(X-j)_+,\qquad q_{-j}=\mathbb E(-X-j)_+\qquad(j\ge0).
$$

For the exit position $Z_n=S_{\tau_n}$ define the probability generating polynomials
$$
 A_n(z)=2\mathbb E[z^{Z_n-n};Z_n>0],\qquad
 B_n(z)=2\mathbb E[z^{-Z_n-n};Z_n<0].
$$
They have degrees at most $b-1,a-1$ respectively. Optional stopping gives $A_n'(1)=B_n'(1)$ because $\mathbb E Z_n=0$. With $G_n(z)=\mathbb E\sum_{k<\tau_n}z^{S_k}$, telescoping yields
$$
 2-z^n A_n-z^{-n} B_n^*=2(1-P)G_n. \tag{1}
$$
The lowest power of $G_n$ is at least $1-n$. Multiplying (1) by $z^n/v^*$ shows that the strictly negative coefficients of $B_n^*/v^*$ are those of $(2z^n-z^{2n}A_n)/v^*$. Their absolute sum, even weighted by the coefficient index, tends to zero since $1/v$ has exponentially decaying Taylor coefficients and $A_n$ has nonnegative coefficients summing to one. Evaluation at $1$ fixes the constant coefficient. Consequently $B_n\to v$ with first derivatives at $1$. Reflection gives $A_n\to u$ in the same sense. In particular $u'(1)=v'(1)$ and
$$
 D=\frac{1/u-1/v}{(1-z)^2},\qquad F=z^{-1} D^*
$$
are regular at $1$. The coefficients $F_k=[z^{-k}]F$, $k\ge1$, decay exponentially, and $F$ has only strictly negative powers. Symmetry is equivalent to $F=0$.

## An exact equation with a Hankel matrix

Choose either $r=1/u$ or $r=1/v$. More generally one can take $r=t/u+(1-t)/v$ for any $t\in[0,1]$. Let
$$
 \phi=r^*/r,\qquad h_j=[z^{-j}]\phi,\qquad
 H_{ij}=h_{i+j}\quad(i,j\ge1).
$$
On the unit circle $\operatorname{Re}(u/v)=\operatorname{Re}q/(c|v|^2)>0$. The harmonic minimum principle gives the same strict inequality throughout the closed disk. Hence $t v+(1-t)u$ has no zeros there, and both $r$ and $1/r$ are analytic on a neighborhood of the closed disk. Thus $|\phi|=1$ on the circle and $h_j$ decay exponentially. For a Laurent series $f$ supported on negative powers, the negative coefficients of $\phi f^*$ are $Hf$ in the above indexing.

Suppress $n$ on $A,B$ and set
$$
 L_n=t A+(1-t)B,\quad R_n=(1-t)A+t B,\quad
 Q_n=(A-B)/(1-z)^2,\quad c_n=z^{-n-1}r^*Q_n^* .
$$
Here $Q_n$ is a polynomial by the equality of masses and first derivatives. The coefficients of $c_n$ are confined to $z^{-k}$ with $k>n$.

Divide (1) by $zv^*(1-z^{-1})^2$ and its reflection by $zu^*(1-z^{-1})^2$, then subtract the first from the second. Both right sides begin at power $1-n$. The result is
$$
 (2-z^n L_n-z^{-n}R_n^*)F-(c_n-\phi c_n^*)
       \quad\text{has no powers }z^{-k}\text{ with }k\ge n. \tag{2}
$$
For example the two identities used to expand the left side are
$$
 B/u^*-A/v^* = L_n(1/u^*-1/v^*)-r^*(A-B),
$$
$$
 A^*/u^*-B^*/v^*= R_n^*(1/u^*-1/v^*)+r^*(A^*-B^*).
$$
This formulation uses positive coefficients on both exit sides and involves no separation of characteristic frequencies.

## A sufficient Fourier criterion

Put $\rho_m=\sum_{j\ge m}|h_j|$. If $\rho_3<1$, for every $n\ge1$ there is a vector $w^{(n)}=e_n+y^{(n)}$ supported on $k\ge n$, with $y^{(n)}$ supported on $k>n$, satisfying
$$
 w^{(n)}_k=(H w^{(n)})_k\quad(k>n),\qquad
 \|y^{(n)}\|_1\le\frac{\rho_{2n+1}}{1-\rho_{2n+2}}. \tag{3}
$$
Indeed, the matrix $H$ restricted to rows and columns $>n$ has column absolute sums bounded by $\rho_{2n+2}$. Solve the tail equation by the geometric series. Its inhomogeneous term has norm $\rho_{2n+1}$.

Test (2) against $w^{(n)}$. The correction vanishes because $H$ is symmetric and $c_n$ is supported on indices $>n$. Writing $F_k=0$ for $k\le0$, this gives
$$
 \sum_{k\ge n} w^{(n)}_k
 \left(2F_k-\sum_{j\ge0} L_{n,j} F_{k+n+j}
               -\sum_{j\ge0} R_{n,j} F_{k-n-j}\right)=0. \tag{4}
$$
If $F$ is nonzero, take the **last** index $n$ attaining $M=\max_k|F_k|>0$. In the bracket at $k=n$ the last sum is zero, while the first sum has absolute value strictly below $M$. Hence this bracket has absolute value strictly above $M$. Each later bracket has absolute value at most $4M$. By (3) and (4) this is impossible if
$$
 \boxed{\quad 4\rho_3+\rho_4\le1.\quad} \tag{5}
$$
Either choice of factor suffices. More generally, an asymmetric example would have to attain its last maximum at an index with $4\rho_{2n+1}+\rho_{2n+2}>1$ for every admissible choice of $t$.

## A short argument for the constant $9/7$

By the coefficient formulas, $q_0=\mathbb E|X|/2$ and the sum of all coefficients is $\mathbb E X^2/2$. Write $q/q_0=1+g$ with $\|g\|_1=\epsilon=\mathbb E X^2/\mathbb E|X|-1$ in the reduced lattice. Assume $\epsilon\le2/7$. The absolutely convergent logarithm series gives
$$
 \|\log(1+g)\|_1\le-\log(1-\epsilon).
$$
Its strictly positive and strictly negative parts are the nonconstant Taylor coefficients of $\log u$ and $(\log v)^*$ respectively. This follows by the analytic logarithms of $u,v$ on a neighborhood of the closed disk, with real values at $1$. Choose the factor whose nonconstant logarithm $a$ has smaller coefficient norm. Then $2\|a\|_1\le-\log(1-\epsilon)$ and $\phi=\exp(a-a^*)$. The absolute coefficients of $\phi$ are bounded term by term by those of $\exp(b+b^*)$ with $b_j=|a_j|$ for $j>0$, $b_j=0$ otherwise. This majorant has symmetric nonnegative coefficients and constant coefficient at least one. Thus
$$
 \rho_3\le \sum_{j\ge1}|h_j|
 \le \tfrac12\big(\exp(2\|a\|_1)-1\big)
 \le \frac{\epsilon}{2(1-\epsilon)}\le\tfrac15 .
$$
Now (5) gives the result under the smaller constant $9/7$.


## Improving the constant to $3/2$

Assume throughout that $\epsilon\le1/2$. We use two probabilistic features of the factors and the exit laws.

### Ladder heights

The coefficients of $u$ and $v$ are nonnegative and nonincreasing. To see this for $u$, stop when the walk first enters the positive integers or reaches $(-\infty,-m]$. The probability of the latter event is at most $b/m$ by optional stopping. As $m\to\infty$ the positive exit tends to the first strictly positive location $Y$, which is thus well-defined almost surely. Put $J(z)=\mathbb E z^Y$.

At any zero $\xi$ of $u$, the stopped polynomial identity $1-\mathbb E z^{S_\tau}=(1-P(z))G(z)$ vanishes to at least the multiplicity of $\xi$. The contribution from the negative exit tends to zero locally uniformly near $\xi$ since $|\xi|>1$. The positive contribution tends to $J$ coefficientwise. Hence $1-J$ is divisible by $(1-z)u$, including all multiplicities. Both have degree $b$, and evaluation at zero gives
$$
 \frac{u(z)}{u(0)}=\frac{1-J(z)}{1-z}
   =\sum_{j\ge0}\Pr(Y>j)z^j .
$$
Reflection proves the assertion for $v$.

If necessary reflect the walk so that $u(0)\ge v(0)$. Write
$$
 C(z)=u(z)/u(0)=1+\sum_{j\ge1}c_j z^j,\qquad
 x=\sum_{j\ge1}c_j,\qquad y=1/v(0)-1\ge x .
$$
The dot product of the coefficients of $u,v$ is $q_0/q(1)=1/(1+\epsilon)\ge2/3$. It is at most $u(0)$, so $x\le1/2$. Using the maximum of the positive-index coefficients of $C$ gives
$$
 \frac23\le\frac{1+c_1 y}{(1+x)(1+y)}
 \le \frac{1+c_1 x}{(1+x)^2}
 \le \frac{1+x^2}{(1+x)^2}.
$$
Consequently $x\le2-\sqrt3<27/100$ and, for $x>0$,
$$
 3c_1-x\ge 4+x-1/x. \tag{6}
$$

### Expected exit distance

Write $m_n=\mathbb E|Z_n|$. For $|k|\le n$, fairness implies $\mathbb E|Z_n-k|=m_n$. Telescoping the absolute value along the walk gives
$$
 \sum_{|i|<n} q_{k-i}G_{n,i}=\tfrac12(m_n-|k|),
 \qquad G_{n,i}=[z^i]G_n.
$$
This follows directly from $\mathbb E|X-j|-|j|=2q_j$. In particular $G_{n,i}\le m_n/(2q_0)$. Add the equations at $k=n,-n$. Their indices use disjoint parts of the noncentral coefficients of $q$, whose total mass is $\epsilon q_0$. Thus $m_n-n\le\epsilon m_n/2$, or
$$
 m_n\le 4n/3. \tag{7}
$$
The conditional mean exit distance on each side also equals $m_n$ by zero drift and fairness.

### Monotonicity in the Fourier estimate

Use $t=1$ in (2), so $\phi=C/C^*$. Put $b_j=[z^j]\phi$ for $j\ge0$ and keep $h_j=[z^{-j}]\phi$ for $j\ge1$. Then
$$
 0\le b_j\le c_j\quad (c_0=1).
$$
Indeed, the coefficients $r_i$ of $1/(1-J)$ belong to $[0,1]$ because they are the probabilities that successive sums of independent copies of the strictly positive $Y$ ever equal $i$. Since $1/C=(1-z)/(1-J)$, summation by parts gives
$$
 b_j=\sum_{i\ge0}(c_{j+i}-c_{j+i+1})r_i .
$$
From the constant term of $\phi C^*=C$ we also have $b_0\ge 1-c_1x\ge9/10$.

For $k\ge1$ put $d_k=\sum_{j\ge0} c_{k+j}b_j$. These numbers are nonnegative and nonincreasing. Their sum is bounded by
$$
 \sum_{k\ge1}d_k\le x+\sum_{1\le i<j}c_i c_j\le s:=x+x^2/2.
$$
Comparing negative coefficients in $\phi C^*=C$ gives
$$
 h_k=-d_k+e_k,\qquad e_k=-\sum_{i=1}^{k-1} c_i h_{k-i}.
$$
It follows that $\sum_{k\ge1}|h_k|\le s/(1-x)<1$ and
$$
 \sum_{k\ge1}|e_k|\le E:=xs/(1-x). \tag{8}
$$

### Closing the maximum argument

Assume $F\ne0$ and choose $n,M$ as in (4). Write $w=w^{(n)}$, and $T_k$ for the bracket in (4). We have $|T_n|>M$. Define
$$
 A=2n d_{2n+1},\qquad B=\sum_{j\ge 2n+1}d_j,\qquad
 \delta=d_1-d_{2n+1}.
$$
Then $A+B\le s-\delta$ by monotonicity. Moreover
$$
 \delta\ge b_0(c_1-c_{2n+1})\ge\tfrac9{20}(3c_1-x)_+
$$
since $2c_{2n+1}\le x-c_1$. The tail equation (3) and (8) give $\|w\|_1\le1/(1-B-E)$.

For each $\ell\ge n$ the sequence $p_k=d_{k+\ell}\mathbf 1_{k>n}$, extended by zero to the integers, has total variation at most $2d_{2n+1}$ and mass at most $B$. Therefore
$$
 \left|\sum_{k>n} d_{k+\ell}T_k\right|
    \le M\min(4B,8A/3).
$$
The first bound uses $|T_k|\le4M$. For the second, move both translations of $F$ in (4) onto $p$. Translating $p$ by an integer $j$ costs at most $2|j|d_{2n+1}$ in coefficient norm. The two mean absolute translations are each $m_n\le4n/3$ by (7).

Substitute $w_k=\sum_{\ell\ge n}w_\ell(-d_{k+\ell}+e_{k+\ell})$ for $k>n$ in (4). Bounding the error by (8) gives
$$
 1<\frac{\min(4B,8A/3)+4E}{1-B-E}.
$$
But $B+\min(4B,8A/3)\le2(A+B)$, so this requires
$$
 1< 2s+5xs/(1-x)-\tfrac9{10}(3c_1-x)_+. \tag{9}
$$
For $0\le x\le6/25$ the first two terms are increasing and their sum at $6/25$ is less than $0.963$. For $6/25\le x\le27/100$, the sum is at most $22x/5$ since $(1+x/2)(2+5x/(1-x))<22/5$ on that interval. By (6), the right side of (9) is then at most
$$
 \tfrac72 x-\tfrac{18}{5}+\frac9{10x}.
$$
This expression decreases throughout the interval, and its value at $6/25$ is $0.99$. This contradicts (9) and proves the $3/2$ theorem.



### A one-sided test without any second-moment restriction

In the span-one walk, eventual fairness also forces symmetry whenever **either** mean first strict ladder height is at most $31/25$. To see this, orient the walk so the positive height has mean $1+x\le31/25$. The first crossing of $[n,\infty)$ by the unrestricted walk occurs by the $n$th strict ascending ladder epoch. Its overshoot is bounded by $\sum_{i=1}^n(Y_i-1)$ for successive independent ladder heights of law $Y$, by the strong Markov property. On paths exiting the symmetric interval on the right, the overshoot is that same one. Therefore
$$
 m_n-n=2\mathbb E(Z_n-n)_+\le 2nx,\qquad
 m_n\le 37n/25 .
$$
The Fourier and maximum arguments above use the moment hypothesis only to bound $x$, $m_n$, and the extra gain $\delta$. Here we may discard that gain. With $y_*=37/25$, the two bounds for the translated sum give $\min(4B,2 y_* A)$ in place of $\min(4B,8A/3)$. Since
$$
 B+\min(4B,2y_*A)\le \frac{5y_*}{2+y_*}(A+B)=\frac{185}{87}(A+B),
$$
a nonzero $F$ would require
$$
 1<\frac{185}{87}s+5E
 \le\frac{168}{625}\left(\frac{185}{87}+\frac{30}{19}\right)<1.
$$
This proves the one-sided test.


### A condition on the jumps of only one sign

Write $X_+=\max(X,0)$ and $X_-=\max(-X,0)$ in the reduced lattice. If either side satisfies
$$
 \mathbb E X_\pm^2\le \frac{13}{9}\,\mathbb E X_\pm,
$$
the law must be symmetric under eventual fairness, irrespective of the second moment on the other side.

Orient the walk so the positive side satisfies this condition, and write $v(z)/v(0)=1+\sum_{k\ge1}a_k z^k$. From the formulas for $q_j$,
$$
 \frac{2}{9}\ge
 \frac{\mathbb E X_+^2-\mathbb E X_+}{2\mathbb E X_+}
 =\frac{\sum_{j\ge1}q_j}{q_0}
 =\frac{x+\sum_{j\ge2} c_j\sum_{k=1}^{j-1}a_k}
        {1+\sum_{j\ge1}c_j a_j}.
$$
Since $a_j$ decreases, the double sum in the numerator is at least $\sum_{j\ge2}c_j a_j$. Thus $x\le2(1+c_1)/9$, implying $x\le2/7$ and $3c_1-x\ge25x/2-3$.

The case $x\le6/25$ was already proved. In the remaining interval $6/25\le x\le2/7$, the monotonicity estimates still hold because $b_0\ge 1-x^2>9/10$ and $s/(1-x)<1$. Use $m_n\le(1+2x)n$ in the preceding argument and retain the gain $\delta$. With $f(x)=5(1+2x)/(3+2x)\ge2$, a nonzero $F$ would require
$$
 1<f(x)(s-\delta)+5E
 \le f(x)s+5E-\frac9{10}(25x/2-3).
$$
The last expression is decreasing. Indeed $s\le1/3$, $s'\le9/7$, $f\le11/5$, $f'\le2$ and $E'=s' x/(1-x)+s/(1-x)^2<6/5$ on this interval, giving $(fs+5E)'<10<45/4$. At $6/25$ the expression equals the strict upper bound from the ladder test. This contradiction proves the assertion.

## A limitation of finite tests

There are explicit rational examples with any prescribed finite number of fair initial barriers and vanishing odd moments. They can lie arbitrarily close to the symmetric nearest-neighbor law, even in the moment ratio used in the theorem.

Fix positive integers $h,k$ and put $a_j=(-1)^j\binom{k+1}{j}$ for $0\le j\le k+1$. Choose a symmetric reference law $p^0$ with
$$
 p^0_{2h+j}=p^0_{-2h-j}=2\delta |a_j|,
$$
and split the remaining probability equally between $1$ and $-1$. For a sufficiently small positive rational $\delta$, change just these tail probabilities to
$$
 p_{2h+j}=p^0_{2h+j}+\delta a_j,
 \qquad p_{-2h-j}=p^0_{-2h-j}-\delta a_j .
$$
The sum $\sum_j a_j f(2h+j)$ vanishes for every polynomial $f$ of degree at most $k$, by the finite difference formula. The two laws thus have identical moments through order $k$. Their absolute jump distributions agree at every size and $\mathbb E X^2/\mathbb E|X|$ tends to one as $\delta$ decreases to zero.

For $1\le n\le h$ every altered jump exits the interval immediately from every interior point, and the total change on each side is zero. Thus all these exits are fair. At $n=h+1$, let $f$ be the signed exit expectation of the reference law, extended by $\pm1$ on the two exterior half-lines. It is odd and $f(h)<1$ by the availability of consecutive negative unit jumps. The only modified jumps which can remain in the interval are the transitions $-h\to h$ and $h\to-h$. Consequently the new conditional mean change of $f$ is zero except at $\pm h$, where it equals $-\delta(1-f(h))$ at both sites. Telescoping until exit gives the signed bias
$$
 -\delta(1-f(h))\;\mathbb E_p\!\sum_{j<\tau_{h+1}}\mathbf 1_{\{|S_j|=h\}}<0,
$$
since a sequence of positive unit jumps reaches $h$ with positive probability. This proves that no fixed finite collection of barriers and moments can substitute for eventual fairness when the support width is unrestricted.

## Reproducible checks

[The rational verification script](walkinverse_exact.py) constructs a separate family of asymmetric laws using geometric ladder polynomials. It verifies the cleared version of (2) exactly for four choices of $t$ across 18 laws, with largest jumps from 8 to 28. Each law is fair at the chosen initial barriers and fails at the next. The script output records 252 identity checks. A [second script](walkinverse_bounds.py) checks the rational endpoint and slope inequalities and 54 instances of the finite-difference family. Run with Python 3 and the standard library, keeping both scripts together. The [spectral companion](walkinverse_spectral.md) has independent root-based obstructions.

## Remaining issue

Even when (5) fails, the tail equation in (3) can be solved for all sufficiently large $n$. In fact it works for every $n$ and every $t$ by strict Hilbert-space contraction of each tail. To see this, $H$ is compact by exponential decay and is a contraction by projection of the unitary operation $f\mapsto\phi f^*$. Equality for a vector supported on strictly negative powers would require $\phi f^*$ to have only negative powers. Writing $p=1/r$ gives $\phi=p/p^*$. Multiplying by $p^*$ would give a strictly negative series equal to the strictly positive series $pf^*$, forcing $f=0$. Hence the operator norm is strictly below one by compactness, and the solution in $\ell^2$ has an exponentially decaying tail by the equation $w_k=(Hw)_k$.

For $t=1/2$, the two weights in (4) coincide and equal the law of $|Z_n|-n$. Along a single walk, $|Z_n|$ is nondecreasing. This supplies additional constraints on the averaging in (4). A proof that the resulting system has no nonzero exponentially decaying solution in the remaining parameter range would complete the argument. The estimate (3) by itself does not give that proof.
