# One marked vertex in Stanley's random product of matchings

Let \(W_1,W_2,\ldots\) be independent uniform noncrossing perfect matchings of the \(2n\) cyclically ordered vertices \(\mathbb Z/(2n)\), regarded as involutions. Put \(X_t=W_t\cdots W_1(0)\). Write \(d_n(t)\) for the total variation distance from \(\mathcal L(X_t)\) to the uniform law on the \(n\) vertices congruent to \(t\bmod 2\).

**Theorem.** For \(0<\varepsilon<1\), the least time with \(d_n(t)\le\varepsilon\) is of order \(\sqrt n\) as \(n\to\infty\), with constants depending on \(\varepsilon\). More precisely, for each \(s>0\) and any integer times \(t_n/\sqrt n\to s\),
\[
 d_n(t_n)\longrightarrow \frac12\int_0^1
 \left|\sum_{k\in\mathbb Z\setminus\{0\}}e^{-s b_{|k|}}e^{2\pi i k x}\right|\,dx,\qquad
 b_k=\frac1{4\sqrt\pi}\int_0^1
 \frac{1-\cos(2\pi k x)}{[x(1-x)]^{3/2}}\,dx.
\]
The product walk on the full attainable permutation coset consequently needs at least order \(\sqrt n\) steps at each fixed accuracy. A matching upper bound for that walk remains open in this argument.

This concerns the third question in Stanley's original post. The site's Lean target concerns the two Schur-positivity questions. Earlier work in this workspace determines the attainable cosets and their stationary laws. [Stanley's question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Site target](https://lefttosolve.com/p/mo-479341) · [Coset calculation](../matching-walk.md)

## Proof

Let \(C_m=\binom{2m}{m}/(m+1)\). The probability that \(W(0)=2j+1\) is
\[
 a_j=C_j C_{n-1-j}/C_n,\qquad 0\le j<n.
\]
Indeed, this chord splits the remaining vertices into two intervals of sizes \(2j\) and \(2(n-1-j)\). Conditional on every past matching, the next matching is independent and rotation invariant. Consequently the circular displacements \(X_{t+1}-X_t\) are independent with this same law at every step. This argument uses a newly sampled matching at each step.

For integer \(k\) let
\[
 r_{n,k}=\sum_{j=0}^{n-1}a_j\cos(2\pi k(j+\tfrac12)/n).
\]
The corresponding sine sum vanishes by \(a_j=a_{n-1-j}\). Thus the Fourier coefficient of the displacement law at frequency \(k\) on \(\mathbb Z/(2n)\) is \(r_{n,k}\). Write \(h=t\bmod2\). The Fourier coefficient of the index \((X_t-h)/2\) on \(\mathbb Z/n\) is \(e^{-\pi i kh/n}r_{n,k}^{\,t}\), with the positive-exponent convention. In particular its modulus is \(|r_{n,k}|^t\). We use frequency representatives \(-n/2<k\le n/2\).

For \(1\le k\le n/2\) there are universal constants \(c,C>0\) such that
\[
 c\sqrt{k/n}\ \le\ 1-|r_{n,k}|\ \le\ C\sqrt{k/n}. \tag{1}
\]
Stirling's formula gives \(C_\ell\sim 4^\ell/(\sqrt\pi\,\ell^{3/2})\) and hence universal upper and lower bounds by constant multiples of \(4^\ell/(\ell+1)^{3/2}\), including \(\ell=0\). Thus \(a_j\) is bounded above and below by constant multiples of \((1+\min(j,n-1-j))^{-3/2}\). For the upper bound in (1), \(1-|r_{n,k}|\le1-r_{n,k}\). Pair the two ends of the sum and use \(1-\cos v\le\min(2,v^2/2)\). With \(\alpha=k/n\), this gives an upper bound by a constant times
\[
 \sum_{\ell\ge1}\ell^{-3/2}\min(1,\alpha^2\ell^2)\le C\sqrt\alpha,
\]
by splitting at \(1/\alpha\). For the lower bound,
\[
 1-|r_{n,k}|^2=\sum_{i,j}a_i a_j\bigl(1-\cos(2\pi k(i-j)/n)\bigr).
\]
Keep \(i=0\), for which \(a_0\ge1/4\). If \(k\le n/16\), keep the integers \(n/(8k)\le j\le n/(4k)\). Their number is at least \(n/(16k)\), their \(a_j\) are at least \(c(k/n)^{3/2}\), and the factor involving the cosine is at least \(1-\cos(\pi/4)>0\). If \(n/16<k\le n/2\), the single term \(j=1\) gives an absolute positive lower bound. Dividing by \(1+|r_{n,k}|\le2\) proves (1).

For each fixed integer \(k\ge1\),
\[
 \sqrt n\,(1-r_{n,k})\longrightarrow b_k. \tag{2}
\]
In fact, for \(j/n\) in any compact subinterval of \((0,1)\), Stirling's formula gives \(n^{3/2}a_j=(4\sqrt\pi)^{-1}[(j/n)(1-j/n)]^{-3/2}+o(1)\) uniformly. This gives a Riemann sum on that subinterval. By the same upper bound for \(a_j\) and the quadratic bound for the cosine, both tails \(0\le j<\delta n\) and \(n-1-\delta n<j<n\), together, contribute at most \(C_k(\delta+1/n)^{3/2}\) after scaling by \(\sqrt n\). The limiting integral has integrable tails of the same order. This proves (2).

At time \(t_n\) each fixed Fourier coefficient converges to \(e^{-s b_{|k|}}\). By (1), for large \(n\) the coefficients at all nonzero representative frequencies are bounded by \(e^{-cs\sqrt{|k|}/2}\), summable over \(\mathbb Z\). Fourier inversion now gives, uniformly in the grid point \(i/n\),
\[
 n\,\mathbb P(X_{t_n}=2i+(t_n\bmod2))=
 g_s(i/n)+o(1),\qquad
 g_s(x)=\sum_{k\in\mathbb Z} e^{-s b_{|k|}}e^{2\pi i kx},
\]
where \(b_0=0\). Indeed, truncate the two series at the same fixed frequency, pass to the limit termwise there and use the summable bound for the tails. The sign of the Fourier exponent is immaterial in the limiting symmetric sum. The Riemann sum of \(|g_s-1|/2\) gives the displayed profile.

For completeness the profile tends to zero as \(s\to\infty\), by \(b_k\ge c\sqrt k\) from (1)–(2). It tends to one as \(s\downarrow0\). To see this, \(g_s\) is continuous and nonnegative from the uniform grid estimate, and integrates to one. The Fourier coefficients of \(g_s(x)\,dx\) tend to those of the unit mass at zero as \(s\downarrow0\). Uniform approximation of continuous periodic functions by trigonometric polynomials gives weak convergence to that mass. A continuous tent function supported on an arc of arbitrarily small length around zero and equal to one there at zero tests total variation against uniform and proves the assertion. Distance \(d_n(t)\) is nonincreasing because the transition sends the uniform law on each parity class to uniform on the other. These two limits thus give the claimed time bounds for every fixed \(0<\varepsilon<1\). Finally the uniform permutation law on the attainable coset sends 0 uniformly to its allowed class, by transitivity, so projection cannot increase total variation.

## Verification and scope

Run `python3 outputs/left-to-solve/stanley-structure/check_card_profile.py` from the workspace. It independently generates matchings from balanced words, checks the transition counts for every initial vertex and compares four successive exact counting distributions for the marked vertex to alternating convolutions for \(1\le n\le8\). The limit follows from the proof. Fresh independent matchings are essential. An alternating exploration of two fixed original noodle matchings does not have the same conditional displacements.
