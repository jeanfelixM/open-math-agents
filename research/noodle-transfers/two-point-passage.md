# An excursion from 0 that first hits n at time m

Fix $n\ge1$, let $\tau_n$ be the first visit to $n$ and $\tau_0^+$ the first positive-time return to zero. Write $f_m=P_0(\tau_n=m<\tau_0^+)$. Two different models implement exponential decay of conductances. The nearest-neighbor and translation-invariant jump cases both have explicit answers. The original source fixes $n$ as $m$ tends to infinity. [Source question and author's clarification](https://mathoverflow.net/questions/160720/asymptotic-estimate-of-random-walk-involved-hitting-time-and-return-time)

## Nearest-neighbor conductances

For positive step probabilities in both directions and no holding, denote the right-step probabilities by $p_i$, the restricted transition matrix on $1,\ldots,n-1$ by $K$, and its positive eigenvalues by $\lambda_1>\cdots>\lambda_h$. Write $A=\prod_{i=0}^{n-1}p_i$. For $n\ge2$,
$$
\sum_m f_m z^m=A z^n\prod_{j=1}^h(1-\lambda_j^2 z^2)^{-1}.
$$
The mandatory first and final steps give $p_0p_{n-1}z^2[(I-zK)^{-1}]_{1,n-1}$. Its cofactor is the product of the intervening right-step probabilities times $z^{n-2}$. The tridiagonal matrix is diagonally similar to a symmetric matrix with positive off-diagonals. Its eigenvalues are simple by the second-order recurrence and come in opposite-sign pairs by conjugation by alternating signs. They have modulus less than one by uniform positive probability of absorption in at most $n$ steps. For $n\ge3$, partial fractions at $t=z^2$ give
$$
 f_{n+2k}\sim A\lambda_1^{2k}\prod_{j>1}(1-\lambda_j^2/\lambda_1^2)^{-1}.
$$
For $n=1,2$ only $m=n$ contributes. If $c_{i,i+1}=C r^i$ for $i\ge0$, with $0<r<1$, the positive eigenvalues are $2\sqrt r\cos(j\pi/n)/(1+r)$ by the sine basis. For simple random walk and $n\ge3$ the same basis (the two extreme eigenvectors both contribute) gives $f_m\sim n^{-1}\sin^2(\pi/n)\cos(\pi/n)^{m-2}$ on the attainable parity. Fill's birth–death first-passage product also applies after conditioning the walk from 1 to hit $n$ before zero. [Fill, Theorem 1.2](https://arxiv.org/pdf/0707.4042#page=2)

## Translation-invariant long jumps

Suppose increments are symmetric, integer-valued, have variance $\sigma^2>0$ and an exponential moment, have positive probability of a jump of absolute size at least 2, and have $|\phi(t)|<1$ for $0<t\le\pi$, where $\phi(t)=\mathbb E\cos(tX)$. Set
$$
 v=\frac1\pi\int_0^\pi\frac{1-\cos(nt)}{1-\phi(t)}\,dt.
$$
Then
$$
 f_m\sim\frac{\sigma}{4\sqrt{2\pi}}
 \left(1-\frac{n^2}{\sigma^4v^2}\right)m^{-3/2}.
$$
Uchiyama's finite-set entrance theorem already gives this asymptotic under just finite variance, irreducibility and aperiodicity in this symmetric long-jump case. Take its target set $\{0,n\}$, initial point 0, and terminal point $n$. The first entrance there is at a strictly positive time. Its equations (1.11) and (1.13) give the constant after inserting the entrance probability $1/(2v)$ computed below. The following independent argument exploits the exponential moment. [Uchiyama, Corollary 1](https://arxiv.org/pdf/1603.02117#page=7)

Let $G_j(z)=\pi^{-1}\int_0^\pi\cos(jt)/(1-z\phi(t))\,dt$. Fourier inversion gives the unrestricted Green functions from zero. On $B=\{0,n\}$, decompose paths at the first positive-time visit to $B$ to obtain $G_B=I+F_BG_B$. Diagonalize the two-by-two matrix with diagonal $G_0$ and off-diagonal $G_n$. The off-diagonal entry of $I-G_B^{-1}$ is
$$
 F(z)=\sum f_m z^m=\tfrac12[(G_0-G_n)^{-1}-(G_0+G_n)^{-1}].
$$
Put $h=1/(\sqrt2\sigma)$ and $s=\sqrt{1-z}$. Near $z=1$ the following are convergent Laurent expansions in $s$:
$$
 G_0(z)=h/s+O(1),\qquad G_0(z)-G_n(z)=v-\frac{n^2}{\sqrt2\sigma^3}s+O(s^2).
$$
Indeed, the contribution away from $t=0$ is analytic in $z$ near 1. For the near part use $u=\sqrt{1-\phi(t)}$, extending as an odd analytic local coordinate with $t'(0)=\sqrt2/\sigma$. After division by $\pi z$ the integral has the form $\int_0^a b(u)/(u^2+\delta^2)\,du$, where $\delta=s/\sqrt z$ and $b$ is even analytic. Subtract $b(i\delta)$ inside the integrand. The difference divided by $u^2+\delta^2$ is analytic in $u^2,\delta^2$ on the small interval, including at the removable zero. The remaining explicit integral equals $b(i\delta)(\pi/2-\arctan(\delta/a))/\delta$. For $G_0$ use $b(0)=\sqrt2/\sigma$. For the difference use $b(u)=(n^2/2)(\sqrt2/\sigma)^3 u^2+O(u^4)$. This proves both expansions.

In particular $F(1)=1/(2v)$ and the coefficient of $s$ in $F$ is $-(1-(n/(\sigma^2v))^2)/(4h)$. This coefficient is negative. Indeed $1-\cos(jt)\le j^2(1-\cos t)$, strictly in the interior for $|j|\ge2$. Integration gives $v>n/\sigma^2$ by the Fejér-kernel identity $\pi^{-1}\int_0^\pi(1-\cos(nt))/(1-\cos t)\,dt=n$. All other points of $|z|=1$ have analytic neighborhoods for the integrals: $|\phi(t)|<1$ away from zero and $\phi(0)=1$. The two denominators $G_0\pm G_n$ have strictly positive real part there, by the integral with nonnegative weight $1\pm\cos(nt)$. Compactness and the convergent expansions near 1 thus give continuation to a disk slightly larger than the unit disk with a wedge removed at 1. Transfer of $(1-z)^{1/2}$ contributes $-m^{-3/2}/(2\sqrt\pi)$. Subtracting the constant and linear polynomial terms leaves the next Puiseux order $3/2$ after the square-root term. [Flajolet and Sedgewick, Theorem VI.4](https://algo.inria.fr/flajolet/Publications/book.pdf)

For the no-holding geometric jump law $P(X=k)=P(X=-k)=(1-r)r^{k-1}/2$ for $k\ge1$, $0<r<1$, direct summation gives $\sigma^2=(1+r)/(1-r)^2$ and $\phi(t)=(1-r)(\cos t-r)/(1-2r\cos t+r^2)$. In the potential integral $1/(1-\phi(t))=[2r+(1-r)^2/(1-\cos t)]/(1+r)$, hence $v=[2r+n(1-r)^2]/(1+r)$. This evaluates the prefactor explicitly for exponential conductances in the jump length. Positive conductances depending arbitrarily on both endpoints need additional hypotheses for either calculation.
