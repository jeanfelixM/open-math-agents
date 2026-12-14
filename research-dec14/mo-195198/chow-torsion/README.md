# Arithmetic and torsion tests for Chow’s walk

[Chow’s question](https://mathoverflow.net/questions/195198) asks whether a finitely supported asymmetric integer walk can have equal left and right first-exit probabilities at every sufficiently large symmetric barrier. These notes rule out several families. **The unrestricted problem remains open.**

## Main arithmetic result

Suppose the jump probabilities conditional on moving are rational. Reduce by the lattice span. For a centered walk let \(P(z)=\mathbb E z^X\). The stable nodes are the roots inside the unit circle of \(1-P\) and the inverses of those outside, ignoring the double root at one. If every stable node has the form
\[
 x^k \omega,\qquad 0<x<1,\quad k\in\mathbb Z_{>0},\quad \omega^M=1
\]
with one common prime power \(M\), eventual fairness forces symmetry. The prime can be two. There are no restrictions on root multiplicities or product coincidences.

For the other tests, normalize the gcd of the layer indices \(k\) to one, and take \(M\) minimal. In the rational-jump setting each field automorphism of \(\mathbb Q(x,\zeta_M)\) sends \(x\) to \(x^{\pm1}\zeta_M^v\). Let \(d\) be the order of the subgroup of shifts \(v\) modulo \(M\). This \(d\) is unrelated to the original lattice span.

| Proof | What it establishes |
|---|---|
| [Hankel determinant at a tied cut](signs.md) | For arbitrary probabilities and arbitrary rank, if all root-of-unity quotients of distinct nonunit roots have odd order, then the extreme jumps have equal magnitude, the counts on opposite rays agree, and all shortest roots on every line have their exact reciprocal partners. Local obstructions also cover some even-order ties. |
| [Local arithmetic criterion](arithmetic.md) | A nonarchimedean contraction in any rank. In rank one it rules out transcendental and rational \(x\), every nonunit place away from two, and the indicated ranges at two, without any rationality assumption on the probabilities. |
| [Odd prime powers](prime-power.md) | The main arithmetic result for odd \(M=p^t\). Includes the elementary primitive-divisor estimate used in the other proofs. |
| [All dyadic phase orders](dyadic-all.md) | The main result for \(M=2^t\). This is the entry point for the proof, with its supporting lemmas and computation listed below. |
| [Odd composite orders](composite.md) | Also rules out odd \(M\) with \(d\mid M/\operatorname{rad}(M)\) when a primitive phase occurs before the earlier phases can generate the full phase group. |
| [Conductor criterion](conductor.md) | For \(d=1\) and odd \(M\), rules out the case \(M/f=1\) or prime, where \(f\) is the conductor of the quadratic sign of inversion. In particular it covers every product of two distinct odd primes, even if no primitive phase of order \(M\) occurs. |

For the dyadic proof, the [no-shift argument](dyadic.md) gives the primitive-prime bound for orders divisible by eight. The [small-shift proof](dyadic-shifts.md) deals with \(8\mid M/d\), and the [uniform-orbit proof](dyadic-uniform.md) gives the phase-index divisibility and a shorter proof in that case. The [complete first layer proof](dyadic-full.md) supplies the split-prime estimates and the 27 finite systems. The [final dyadic proof](dyadic-all.md) adds descent through the phase orders, the remaining 70 systems and the quadratic case.

## Scope still open

* The arithmetic theorem concerns rank one. The sign-counting conditions alone do not prove symmetry in general higher rank.
* For irrational conditional jump probabilities the local criterion leaves rank-one algebraic units, and algebraic numbers with valuation changes confined to the remaining narrow range at two.
* For rational conditional probabilities these arguments leave mixed phase orders outside the two composite criteria, including mixed even and odd torsion. They do not assert that any such walk exists.
* These are mathematical proofs and exact Python calculations. No end-to-end Lean formalization is claimed.

## Sources and dependencies

The [inverse theorem](../walkinverse.md) supplies centering, continuation to all barriers, the exit polynomial identity and its Hankel test. The [spectral companion](../walkinverse_spectral.md), especially Sections 1 and 3, supplies the characteristic determinant, Hermite interpolation and the expansion into paths. The original source is [Timothy Chow’s MathOverflow question](https://mathoverflow.net/questions/195198). The [problem notes](https://lefttosolve.com/p/mo-195198/agent.txt) and [problem page](https://lefttosolve.com/p/mo-195198) credit ECqwq for the repeated-root expansion, JohnnyHBomb for square classes and the interpolation-degree observation, and seionwon for reciprocal-root and support obstructions. The arguments here derive the needed primitive-divisor estimates directly. The notes do not claim priority over all unpublished work.

## Exact replay

From this directory, using Python 3 and its standard library, run the commands below. For the main dyadic theorem the rank computations in the last two scripts form part of the proof. Other checks validate lemmas or the shorter special-case argument.

```sh
python3 -B exact_checks.py
python3 -B dyadic_checks.py
python3 -B small_orders.py
python3 -B split_orders.py
python3 -B half_orders.py
```

Hankel and odd-order checks cover 14,132 cyclotomic bounds, 610 phase systems, 3,276 Hankel projections, 208 endpoint tests and 63 split-degree tests. Dyadic checks cover 1,988 signed primitive-divisor bounds, 29,875 quadratic norms and 80 half-layer tests. The rational systems have full column rank in 10 uniform cases, 27 complete-layer cases and 70 additional half-layer cases. These counts include overlapping checks.
