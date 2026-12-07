# The two proposed regimes in MathOverflow 92417

Let \(f\) be a probability mass function on the positive integers. Suppose for some \(0<\alpha<1\), \(0<c<C\), and all sufficiently large \(m\),
\[
c m^{-1-\alpha}\le f_m\le C m^{-1-\alpha}.
\]
Let \(S_k\) be a sum of \(k\) independent samples from \(f\), and let \(Z_x\) be an independent Poisson variable of mean \(x\). The source's exact quantity, including its lower cutoff, is \(g_k(x)=\Pr(S_k=Z_x,\ Z_x\ge2k)\). Successive positive return times of a recurrent random walk have precisely this convolution law.

**Answer.** For every fixed \(B>0\), uniformly in \(1\le k\le Bx^\alpha\),
\[
g_k(x)\asymp_B k x^{-1-\alpha}\asymp_B k g_1(x)
\qquad (x\longrightarrow\infty).
\]
If \(f_m\sim a m^{-1-\alpha}\), \(a>0\), then \(g_k(x)\sim k g_1(x)\) for \(k=o(x^\alpha)\). At fixed multiples of \(x^\alpha\) the ratio can have a limit different from one. The second proposed regime has a different threshold. For **every** sequence \(x\to\infty\), \(k=k(x)\ge1\),
\[
\limsup \frac{\log g_k(x)}x<0
\quad\Longleftrightarrow\quad
\liminf\frac{k}{x}>0.
\]
In particular there is no fixed positive exponential rate in \(x\) when \(x^\alpha\ll k\ll x\). These results answer the source's question for the stated power-law comparison and make the two possible meanings of its approximation sign explicit. Local large-deviation estimates for regularly varying lattice masses have extensive prior literature. No historical priority is asserted here. [Left to Solve](https://lefttosolve.com/p/mo-92417) · [Original question](https://mathoverflow.net/questions/92417/n-th-return-of-a-random-walk-on-bbb-zd) · [Doney, 1997](https://doi.org/10.1007/s004400050093)

## The exponential threshold

First suppose \(k=o(x)\), set \(N=\lfloor x\rfloor\), and fix \(j\) with \(p=f_j>0\). For all large \(x\), \(N\ge2k\) and \(N-(k-1)j\sim x\). Take the single tuple \((j,\ldots,j,N-(k-1)j)\) and require \(Z_x=N\). Stirling's formula gives
\[
1\ge g_k(x)\ge c' x^{-3/2-\alpha}p^{k-1}.
\]
Thus \(\log g_k(x)/x\to0\). This applies on a subsequence whenever \(\liminf k/x=0\).

Conversely let \(k\ge\varepsilon x\) for all large \(x\). Write \(\phi(s)=\mathbb E[e^{-sX}]\) for \(X\) of law \(f\). From \(X\ge1/s\) we get \(1-\phi(s)\ge c' s^\alpha\) for small positive \(s\). By independence and exponential Markov,
\[
g_k(x)\le\Pr(S_k\le Z_x)
\le \phi(s)^k \exp(x(e^s-1))
\le \exp\{x(e^s-1-\varepsilon c' s^\alpha)\}.
\]
Since \(\alpha<1\), a sufficiently small fixed \(s>0\) makes the exponent strictly negative. This proves both directions.

## The comparability regime

We prove \(c_B k n^{-1-\alpha}\le\Pr(S_k=n)\le C_B k n^{-1-\alpha}\) uniformly in integers \(1\le k\le B n^\alpha\) for large \(n\). Adjust constants so that the upper bound on \(f_m\) holds for every \(m\ge1\). Summation gives \(\Pr(X>y)\le C' y^{-\alpha}\) and \(\mathbb E[X;X\le y]\le C' y^{1-\alpha}\) for \(y\ge1\).

For the upper bound partition the largest summand into bands \((y/2,y]\), \(y=n2^{-\ell}\), \(\ell\ge0\), \(y\ge1\). Designate one of the \(k\) summands as largest. Once the others are known its value is prescribed, with probability at most \(C' y^{-1-\alpha}\) for a value in that band. The others are all at most \(y\) and must sum to at least \(n-y\). Their restricted exponential moment at \(1/y\) is at most \((1+C' y^{-\alpha})^{k-1}\), by the chord bound \(e^u\le1+(e-1)u\) on \([0,1]\). The contribution of the band is at most
\[
C' k y^{-1-\alpha}\exp(1-n/y+C'k y^{-\alpha}).
\]
After division by \(k n^{-1-\alpha}\), a summable majorant independent of \(k,n\) is \(C'2^{(1+\alpha)\ell}\exp(1-2^\ell+C'B\,2^{\alpha\ell})\). This proves the upper bound, including ties by overcounting.

For the lower bound designate the exceptional summand, and require the other \(k-1\) samples to be at most \(\delta n\), for a small constant \(\delta>0\). This has probability at least \(\exp(-C''B\delta^{-\alpha})\) for large \(n\), since \((1-u)^k\ge e^{-2ku}\) for \(0\le u\le1/2\). Given that event the other samples are independent truncated copies with total mean at most \(C''B\delta^{1-\alpha}n\). Choose \(\delta<1/2\) so this is at most \(n/8\). With conditional probability at least \(3/4\) their sum is less than \(n/2\) (using the event that the sum is below \(n/2\)). The remaining prescribed value then lies in \((n/2,n]\), with mass at least \(c n^{-1-\alpha}\). Exactly one summand can exceed \(n/2\) on \(S_k=n\), so the \(k\) choices are disjoint. This proves the lower bound.

To pass to \(Z_x\), first take \(|Z_x-x|\le x^{2/3}\). Throughout that window \(n\sim x\), \(2k\le n\) for large \(x\), and \(k\le2B n^\alpha\). The omitted probability is \(O(\exp(-c_0 x^{1/3}))\) by the Poisson exponential bound. It is negligible even for \(k=1\). This proves the asserted comparability.

## When asymptotic equivalence holds

Suppose \(f_m\sim a m^{-1-\alpha}\) and \(k=o(n^\alpha)\). For fixed \(\varepsilon>0\), \(\Pr(S_{k-1}\ge\varepsilon n)=O_\varepsilon(k n^{-\alpha})\to0\), by a union bound for any sample above \(n\) and Markov's inequality for the truncated sum. For \(0<\varepsilon<1/2\) the contribution where one sample exceeds \((1-\varepsilon)n\) is
\[
k\,\mathbb E[f_{n-S_{k-1}};\ S_{k-1}<\varepsilon n]\sim k f_n.
\]
Indeed \(S_{k-1}/n\to0\) in probability and the ratios inside the expectation are uniformly bounded there and tend in probability to one.

Fix \(0<\eta<1-\varepsilon\). Configurations whose maximum is in \([\eta n,(1-\varepsilon)n]\) contribute at most \(C_\eta k n^{-1-\alpha}\Pr(S_{k-1}\ge\varepsilon n)=o(k f_n)\). For maximum \(<\eta n\), the upper-bound proof gives a tail of the summable majorant with \(B=1\) and \(2^{-\ell}<2\eta\). This tail tends to zero as \(\eta\downarrow0\). Hence \(\Pr(S_k=n)\sim k f_n\) for every such sequence. The same sequential estimate is uniform over the Poisson window when \(k=o(x^\alpha)\). Poisson concentration gives \(g_k(x)\sim k a x^{-1-\alpha}\).

The notebook's ballot kernel supplies a concrete check at the boundary. For the recurrent lazy walk with increment probabilities \(1/4,1/2,1/4\), the exact \(k\)-return mass at \(n\ge k\) is
\[
\frac{k}{2n-k}\binom{2n-k}{n}2^{-(2n-k)}.
\]
For \(k/\sqrt{x}\to c>0\), uniform Stirling estimation on the same Poisson window gives \(g_k(x)/(k g_1(x))\to e^{-c^2/4}\). In particular \(0<c<1\) supplies a counterexample to interpreting the first approximation as asymptotic equivalence throughout the strict-inequality regime. A derivation and the planar collision application are in the companion walk note.
