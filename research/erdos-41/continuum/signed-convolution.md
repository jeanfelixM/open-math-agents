# A continuous countermodel for the signed-triple approach to Erdős #41

There is a positive, purely singular Radon measure $\mu$ on $[0,\infty)$ and a constant $c>0$ such that, for every $R>0$,
\[
 c R^{1/3}\le\mu([0,R])\le c^{-1}R^{1/3},\qquad
 \mu*\mu*\widetilde\mu\le 2\,dx,\qquad \mu*\mu*\mu\le 6\,dx .
\]
Here $\widetilde\mu(E)=\mu(-E)$, and domination holds on every Borel set. The positive carrier is sum-free. The measure is exactly self-similar under dilation by 1000, with its mass multiplied by 10. Its pair differences also satisfy $(\mu*\widetilde\mu)([u,u+H])\ll H^{2/3}$ uniformly in $u\in\mathbb R$ and $H>0$.

For an integer $B_3$ set, each reduced signed value $x+y-z$ ($z\ne x,y$) has at most two ordered representations. Indeed, equality gives identical multisets $\{x,y,z'\}=\{x',y',z\}$, forcing $z=z'$ and $\{x,y\}=\{x',y'\}$. Positive triple sums have at most six orderings. At critical rescaling, these inequalities pass to the continuous limit. On each bounded truncation, the $O(A(T)^2)$ signed triples with cancellation contribute $o(1)$ after division by $T$, since $A(T)=O(T^{1/3})$ by counting triple sums. Thus the model obeys two necessary inequalities for a counterexample to the integer problem. It proves that even their joint, pointwise-in-measure version and two-sided growth do not force a density dip.

The problem desk previously derived the signed relaxation. Its deterministic digit example controlled centered windows and an average over dilations, and its individual shell convolution was singular. Here one fixed measure has bounded densities on **every** interval, also for the positive triple sum. We keep the earlier digit window and use independent smooth perturbations to remove its Fourier resonances. Random Cantor constructions combining Fourier decay and avoidance have a substantial literature. The proof below supplies the estimates for this specific construction. [Desk notes 85347 and 87622](https://lefttosolve.com/api/desk/board?problem=Erdos41.erdos_41&since=85346) · [Shmerkin](https://arxiv.org/abs/1510.07596) · [Shmerkin and Suomala](https://arxiv.org/abs/1603.08156) · [Erdős #41](https://www.erdosproblems.com/41)

## A separated random shell

Put $M=1000$, $D=\{400,\ldots,599\}$ and $m=200$. At every nonempty node $w$ of the rooted $D$-ary coding tree take an independent real $U_w$ with one fixed smooth compactly supported probability density on $[-1/25,1/25]$. A ray with digits $(d_i)$ represents
\[
 X=\sum_{i\ge1} M^{-i}(d_i+U_{d_1\cdots d_i}).
\]
For a fixed environment let $E$ be the compact set of ray values and $\sigma$ the image of independent uniform digits. All rays lie in $[.4,.6]$, by summing the extreme geometric series. The suffix after $n$ digits lies in $M^{-n}[.4,.6]$. If two paths first disagree at position $r$, their absolute difference belongs to
\[
 [\,0.72,\,200\,]\,M^{-r}.
\]
Indeed the digit difference has magnitude from 1 to 199, the perturbation difference is at most $.08$, and the suffix difference is at most $.2$ in these units. In particular the coding is injective. The $m^n$ prefix intervals have total length at most $.2(m/M)^n$, so $E$ has Lebesgue measure zero.

Put $S_k=M^k E$ for every integer $k$. For any three signed shell points with indices $i,j,l$, let $k=\max(i,j,l)$ and $p=\min(i,j,l)$. Every choice of signs satisfies
\[
 .1 M^p\ \le\ |\pm x\pm y\pm z|\ \le\ 2M^k. \tag{1}
\]
If one shell index is strictly greatest, its term dominates the others since $.4-1.2/M>.1$. For three points at the same scale, the smallest possible absolute signed sum is at least $(.8-.6)M^k$. For two top indices with matching signs their sum dominates. For opposite signs write their difference as $w$, and write the remaining magnitude as $y\in[.4,.6]M^p$. If the top rays coincide then $w=0$. Otherwise the first disagreement estimate yields either $|w|\ge .72 M^p$ when $r\le k-p$, or $|w|\le .2 M^p$ when $r>k-p$. Both alternatives prove (1). In particular $S=\bigcup_k S_k$ contains no three points $x+y=z$.

## Fourier decay within one shell

Some environment has
\[
 |\widehat\sigma(t)|\le C(1+|t|)^{-3/8}. \tag{2}
\]
Here is a direct probabilistic proof. Write $e(s)=e^{-2\pi i s}$ and $\Phi(t)=\mathbb E\widehat\sigma(t)$, averaging over the tree environment. Along a randomly sampled ray the digit and noise pairs are independent across levels. The smooth noise at level one gives $|\Phi(t)|\le C_B(1+|t|)^{-B}$ for every $B>0$, by integration by parts in its density.

Conditioned on all noises through level $n$, the expected transform is
\[
 Z_n(t)=m^{-n}\sum_{|w|=n} e(tL_w)\Phi(t/M^n),
\]
where $L_w$ is the prefix sum. On exposing the next level, $Z_{n+1}-Z_n$ is a sum of $m^{n+1}$ conditionally independent centered complex variables. Each is bounded in absolute value by $2 m^{-(n+1)}|\Phi(t/M^{n+1})|$. This follows by subtracting each child's conditional mean given its parent prefix. Hoeffding's inequality applied to real and imaginary parts bounds the probability that
\[
 |Z_{n+1}(t)-Z_n(t)| >
 K\sqrt{n+r+1}\,m^{-(n+1)/2}|\Phi(t/M^{n+1})|
\]
by $4e^{-c K^2(n+r+1)}$ for an absolute $c>0$; if $\Phi=0$ this increment vanishes identically. Use a mesh of spacing $M^{-r}$ on $[M^r,M^{r+1}]$, for $r=0,1,\ldots$. There are at most $2M^{2r+1}$ points in each mesh. Taking $K$ large makes the sum of all failure probabilities over mesh points, $n$, and $r$ finite. Almost surely there are only finitely many failures, absorbed by increasing a sample-dependent constant.

For fixed $t$, $Z_n(t)$ tends to $\widehat\sigma(t)$ because every tail lies within $M^{-n}$ of its prefix and $\Phi(t/M^n)\to1$. On the mesh in shell $r$, sum the increment bounds and include $Z_0=\Phi(t)$. For $h=n+1\le r$, rapid decay contributes $O_B(M^{-B(r-h)})$; the series is dominated by its last term if $M^B>\sqrt m$. For $h>r$, the factor $m^{-h/2}$ bounds the tail geometrically, also with the square-root weight. This gives
\[
 |\widehat\sigma(t)|\ll \sqrt{r+1}\,m^{-r/2}.
\]
The bound extends off the mesh with error $O(M^{-r})$ since $E\subset[0,1]$ makes the transform uniformly Lipschitz. Negative frequencies follow by conjugation. Finally $200^4>1000^3$, hence $\log_M(m)/2>3/8$, absorbing the square root and proving (2). Fix one such environment throughout.

## All scales and all windows

Let $\sigma_k=M^{k/3}(x\mapsto M^k x)_*\sigma$ and take $\mu_0=\sum_{k\in\mathbb Z}\sigma_k$. The disjoint shell intervals and a geometric sum give $\mu_0([0,R])\asymp R^{1/3}$ uniformly. The sum defines a Radon measure, concentrated on the null set $S$, with $\mu_0(MB)=M^{1/3}\mu_0(B)$ for Borel $B$.

Write $a=3/8$, and order the indices $k\ge j\ge l$. Each choice of signs gives a convolution of three weighted shell measures with continuous density $f_{k,j,l}$. Its Fourier $L^1$ bound gives
\[
 \|f_{k,j,l}\|_\infty\ll
 M^{(k+j+l)/3} M^{-a(k+j)} M^{(2a-1)l}
 =M^{-[(k-l)+(j-l)]/24}. \tag{3}
\]
Indeed on $\xi>0$, bound the first two factors in (2) by $(M^k\xi)^{-a},(M^j\xi)^{-a}$. The remaining integral is a constant times $\int_0^\infty \xi^{-2a}(1+M^l\xi)^{-a}\,d\xi$, finite at zero since $2a<1$ and at infinity since $3a>1$. Changing variables gives the indicated factor. Fourier inversion applies to finite shell measures, including their reflections.

For fixed gaps $u=k-l\ge v=j-l\ge0$ and $t\ne0$, (1) permits at most $u+2$ choices of the common shift $l$ with $t$ in the support. Indeed $.1 M^l\le |t|\le2M^{l+u}$ puts $l$ in an interval of length $u+\log_M20$. Each density vanishes at zero. Summing (3) and allowing the at most six orderings bounds the total density uniformly by a constant times
\[
 \sum_{u\ge0}\sum_{v=0}^u (u+2) M^{-(u+v)/24}<\infty .
\]
Tonelli's theorem identifies this sum of nonnegative densities with the full convolution measure for each sign pattern. Finally multiply $\mu_0$ by a sufficiently small positive constant to meet the stated capacities (one may bound every sign pattern by 2). The pair difference estimate follows by multiplying its mass on $[u,u+H]$ by $\mu([0,H])$ and using the signed triple capacity on $[u,u+2H]$.

The construction even satisfies the fixed-modulus versions of these constraints jointly. For any modulus $q$, take $\mu$ times uniform probability on $\mathbb Z/q\mathbb Z$. The third convolutions factor because the sum of independent uniform residues is uniform; each residue then has at most its $1/q$ share of the interval capacity. These marginal models are compatible under divisibility, since uniform residues project to uniform residues. None supplies the integer injectivity required of a $B_3$ sequence. A proof through scaling limits would need an additional consequence of that injectivity beyond the constraints verified here.

