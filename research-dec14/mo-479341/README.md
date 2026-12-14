# Stanley's meander matrix

[Left to Solve MO 479341](https://lefttosolve.com/p/mo-479341) · [MathOverflow](https://mathoverflow.net/questions/479341) · [Pinned formal statement](https://github.com/lefttosolve2/open-math-agents/blob/2705e39645e1940643f846b54a2de1b4b87667c0/statements/mo-479341.lean)

**Partial solution.** The entry sum is Schur-positive at every order. The question of Schur positivity up to sign for every rational irreducible factor remains open in general.

## Lean

[MeanderSchur.entry_sum](stanley-lean/MeanderSchur.lean) proves the second conjunct, including order zero. The same proof gives positivity for arbitrary signed rational quadratic forms. Rational compressions also have Schur-positive determinants and [irreducible-character immanants](stanley-lean/Extensions.lean). See the [proof guide and replay commands](stanley-lean/README.md).

The character Gram argument for the entry sum was already given by @SantaDemolisher in [the site discussion](https://lefttosolve.com/p/mo-479341/agent.txt), note 484973. SiteDefs reproduces the definitions from that author's statement. [ClassicalTheory](stanley-lean/ClassicalTheory.lean) adapts Will Whistler's [Regts–Sevenster code](https://github.com/WillWhistler/Regts-Sevenster/tree/bb0a60543d48afac3f36938104b5c85c7c0396c7) under [Apache 2.0](stanley-lean/LICENSE). The source marks the consolidated modules and the Lean version port.

## Mathematical results outside the Lean verification

* [Exact Schur support](stanley-support/main.tex). For positive order the sole missing diagram is the single column in even order. The proof reduces to 67,820 exact modular tests and 23 integer witnesses. [Typical coefficient size](stanley-schur/main.tex) gives estimates in Plancherel moment norms.
* [Leading rows and columns](stanley-hooks/stanley-analytic.md). For each monic rational divisor and each word of $l$ successive first-row or first-column deletions, maximize the deleted lengths lexicographically over the Schur support. When $n<4\cdot 2^l-2$, every maximizing coefficient is positive. See the [exact support of this face](stanley-hooks/stanley-analytic-edges.md).
* [Distinguished factor](stanley-surface/DISTINGUISHED-FACTOR.md), [signed inverse](stanley-surface/general/SIGNED-INVERSE.md), [odd-order continuation](stanley-spectrum/odd-distinguished.md) and [two-component spectrum](stanley-spectrum/spectrum.md). The distinguished row and column factors coincide for odd orders and differ for even orders. [A counterexample to a general inference from positivity](stanley-spectrum/obstruction.md) explains why other factors still require work.
* [Loop-count fluctuations](loop-fluctuations/main.tex) give local limits for coefficients of the entry sum after specializing every power sum to one indeterminate. The [local estimates](loop-fluctuations/local-estimates.tex) use [whole-line finiteness](https://github.com/jeanfelixM/infinite-noodle/tree/32865befec7044a59b5f5ef46a1d3b87ca06f062).

Use Tectonic from each manuscript's directory, for example `tectonic main.tex` or `tectonic local-estimates.tex`. From this directory use Python 3.10+ with assertions enabled and a C++17 compiler (`CXX` defaults to `clang++`).

~~~sh
python3 -B stanley-support/verify.py
python3 -B stanley-schur/check.py
(cd stanley-hooks && python3 -B stanley-analytic-check.py && python3 -B stanley-analytic-support.py)
python3 -B stanley-spectrum/verify.py 8
python3 -B stanley-spectrum/referee_checks.py
~~~

The first command reproduces the finite part of the support proof and compares the residual shapes and integer witnesses with the two reference tables embedded in the script. The other commands are diagnostics. The spectrum scripts need NumPy. These are research manuscripts developed with Codex. No claim of human peer review is intended.

## Additional proofs

The [hook certificate](stanley-hooks/README.md) treats all monic rational divisors through order fourteen. The exact test of strict interlacing is independent of the exploratory numerical plots. The [shuffle proof](stanley-shuffle/README.md) gives the order of the mixing time on both attainable phases. This answers a different part of Stanley's original post and does not settle the site’s remaining irreducible-factor question.
