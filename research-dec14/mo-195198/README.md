# Can asymmetric jumps have unbiased exits?

[Left to Solve MO 195198](https://lefttosolve.com/p/mo-195198) · [Timothy Chow's problem](https://mathoverflow.net/questions/195198/asymmetric-random-walk-on-the-line-with-barriers) · [Problem notes](https://lefttosolve.com/p/mo-195198/agent.txt) · [Proposed reduction](https://github.com/lefttosolve2/open-math-agents/pull/248510)

**The unrestricted existence question remains open here.** The problem asks for an asymmetric, finitely supported integer jump law such that a walk from zero exits $(-n,n)$ on either side with probability $1/2$ for every sufficiently large integer $n$. The methods below give necessary conditions and impossibility results. In particular there is now a sharp restriction on the multiplicative rank when different characteristic roots have no root-of-unity quotients. The proof uses two-sided boundary elimination and exact tracking of which record sites can contribute. It does not need the stationary noodle theorem.

Let $d$ be the gcd of the nonzero possible jumps. An asymmetric example has a nonzero possible jump. Reduce by $d$, write $[-a,b]$ for the extreme jumps of $Y=X/d$, and set $P(z)=\mathbb E z^Y$. A nontrivial eventually fair walk has zero mean, $a,b\ge1$, and in fact is fair at every positive integer barrier. The nonunit roots are the roots of $z^a(1-P(z))$ after removing its double root at $1$. Write $\Gamma$ for the group they generate under multiplication. Their vectors are images in $(\Gamma/\Gamma_{\rm tors})\otimes\mathbb R$. Its dimension is the multiplicative rank. Inverting the roots outside the unit circle produces a combined list of stable nodes.

## Three obstructions to asymmetry

1. **Small moments or small ladder heights.** [The inverse theorem](walkinverse.md) proves symmetry under any one of
   $$
     \mathbb E X^2\le\tfrac32d\,\mathbb E|X|,\qquad
     \mathbb E Y_\pm^2\le\tfrac{13}9\mathbb E Y_\pm,\qquad
     \mathbb E H_\pm\le\tfrac{31}{25}.
   $$
   Here a single sign suffices in either one-sided test, $Y_\pm$ are the positive and negative parts, and $H_\pm$ are the magnitudes of the first strictly positive or negative ladder heights on the reduced lattice. There is also a Fourier test without a moment restriction. The exit polynomials give a system with a Hankel correction. A test supported beyond the last maximum of the error removes that correction. Positivity and monotonicity of the ladder tails give the contraction. In contrast, any finite list of initial fair exits and vanishing odd moments is compatible with asymmetry if there is no bound on jump size.
2. **Multiplicative rank and collisions.** Assume (N), meaning that the quotient of two distinct nonunit roots is never a root of unity. Repeated roots are allowed. The [spectral tests](walkinverse_spectral.md) and [plane theorem](walkinverse_plane.md) show that a counterexample must have $a=b$, rank exactly two and [at least six distinct lines](geometry-rank2/four-lines-ordered.md) on which the multiset fails to be inversion invariant. They occur in conjugate pairs. The argument ranks exponents using *all* linear forms on the free group of root vectors. Every good line forces a tie between the first discrepancies of other lines. Every bad line forces a shift on a neighboring layer, even after sorting by parity. Together these exclude any plane with just two bad lines. A finite incidence argument reduces higher ranks to that case. The [additional frequency tests](geometry-rank2/report.md) exclude four bad lines by treating [opposite orderings](geometry-rank2/four-lines.md) and [strict orderings](geometry-rank2/four-lines-ordered.md) of the conjugate pairs separately. The [two-state recurrence](walk-positivity/isolated.md) excludes a separate family even without (N). A nonidentity square class containing only two simple reciprocal roots forces symmetry if the pair is nonreal, if there is a second such class, or if a jump of magnitude one or two is possible.
3. **Arithmetic without (N).** See [the proof map](chow-torsion/README.md). In rank one write the stable nodes as $x^k\omega$ with $0<x<1$, $k\ge1$ and roots of unity $\omega$. Symmetry follows if $x$ is rational or transcendental, or is a nonunit at a place above an odd prime. With rational jump probabilities conditional on moving, symmetry also follows for arbitrary $x$ when the phases have orders dividing a common prime power. Additional composite cases and a local test valid in every rank are recorded there. The tied-root sign count extends $a=b$ and balancing on each line to the case where every root-of-unity quotient has odd order.

The eventual-to-all-barriers reduction and the root expansion build on the [site discussion](https://lefttosolve.com/p/mo-195198/agent.txt), including contributions by @ECqwq, @JohnnyHBomb, @seionwon and @koganei. The square-class and degree tests there are prior work. The [proposed split by @para1lel](https://github.com/lefttosolve2/open-math-agents/pull/248510) asks in its remaining part for existence of an asymmetric law passing suitable tests. These results rule out families of laws. They give no unconditional answer to that part.

## Exact checks

With Python 3.10+ and assertions enabled, run

```sh
python3 -B walkinverse_exact.py
python3 -B walkinverse_bounds.py
python3 -B walkinverse_spectral_check.py
python3 -B walk-positivity/isolated_check.py
cd chow-torsion
python3 -B exact_checks.py
python3 -B dyadic_checks.py
python3 -B small_orders.py
python3 -B split_orders.py
python3 -B half_orders.py
```

The general dyadic argument uses exact rank tests in the final two scripts. The remaining computations illustrate the arguments or check auxiliary statements. These are mathematical proofs with exact arithmetic, without a full Lean formalization.
