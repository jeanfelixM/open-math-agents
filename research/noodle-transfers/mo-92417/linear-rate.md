# Exact exponential rate when the return count is proportional to time

The cutoff \(n\ge2k\) in MathOverflow 92417 changes the answer at high return densities. For the lazy walk used in the formal counterexample, it first affects the exponential rate at \(k/x=9/16\). The following real-variable argument gives the rate for every first-return law under the question's power-tail hypothesis. [Original question](https://mathoverflow.net/questions/92417/n-th-return-of-a-random-walk-on-bbb-zd)

Let \(X\) be a positive integer-valued return duration with probabilities \(f_j\asymp j^{-1-\alpha}\), \(0<\alpha<1\). Let \(S_k\) be a sum of independent copies. For \(s>0\), write

\[
\phi(s)=\mathbb E e^{-sX},\qquad m(s)=\frac{\mathbb E[Xe^{-sX}]}{\phi(s)},\qquad
h(t)=1-t+t\log t.
\]

Suppose \(x\to\infty\), \(k/x\to\lambda\in(0,\infty)\). There is a unique \(s_0>0\) with \(e^{s_0}=\lambda m(s_0)\). If \(m(s_0)\ge2\), use \(s=s_0\). Otherwise use the unique \(s>0\) with \(m(s)=2\). Put \(t=\lambda m(s)\). Then

\[
\lim\frac1x\log g_k(x)=\lambda\log\phi(s)+st-h(t).
\]

Indeed the tilted law \(f^{(s)}_j=e^{-sj}f_j/\phi(s)\) has finite moments of all orders, and \(m'(s)=-\operatorname{Var}_s(X)<0\). Its mean decreases continuously from infinity to the smallest point of the support. The first limit uses the infinite mean of \(X\); the second follows by dividing the numerator and denominator by the exponential weight of that smallest point. These facts give the stated uniqueness results. In the case requiring \(m(s)=2\), the minimum is 1 and \(s<s_0\), so \(e^s<2\lambda\).

For the upper bound, tilt the increments and complete the Poisson weight:

\[
g_k(x)=\phi(s)^k e^{x(e^s-1)}
\mathbb E_s\!\left[\Pr(\mathrm{Pois}(xe^s)=S_k\mid S_k)\,
                    \mathbf 1_{\{S_k\ge2k\}}\right],
\]

where the Poisson variable is independent. The expectation is at most the largest Poisson point mass among integers at least \(2k\). Successive Poisson probabilities have ratio \(xe^s/(n+1)\), so a maximizing integer divided by \(x\) converges to \(\max(e^s,2\lambda)=t\). Stirling's formula there gives the asserted upper exponent.

For the lower bound first take any fixed \(v>0\) with \(m(v)>2\). Under its tilted law, \(S_k/x\to t_v=\lambda m(v)\) in probability. On a sufficiently small fixed neighborhood of \(t_v\), the cutoff is satisfied for all large \(x\). Uniformly over integers with \(n/x\) in that neighborhood, the original Poisson mass at \(n\) has log divided by \(x\) equal to \(-h(n/x)+o(1)\). Undo the tilt, restrict to this event, then shrink the neighborhood. This yields

\[
\liminf x^{-1}\log g_k(x)\ \ge\ \lambda\log\phi(v)+v t_v-h(t_v).
\]

Take \(v=s\) when \(m(s)>2\). At \(m(s)=2\) take \(v\uparrow s\) and use continuity. This proves equality without a local limit assumption for tilted sums.

For the lazy walk \(\phi(s)=1-\sqrt{1-e^{-s}}\). Set \(u=\sqrt{1-e^{-s}}\); then \(m(s)=(1+u)/(2u)\). At the cutoff transition \(u=1/3\), \(e^s=9/8\), and \(\lambda=e^s/2=9/16\). For \(\lambda\ge9/16\) the displayed exponent is explicitly

\[
\lambda\log(2/3)+2\lambda\log(9/8)-h(2\lambda).
\]

This rate concerns positive limiting \(k/x\). The sublinear regime and the counterexample to the proposed crossover are treated in the main return-regime proof. The rate formula has been independently reviewed on paper. The separate Lean file verifies the refutation.
