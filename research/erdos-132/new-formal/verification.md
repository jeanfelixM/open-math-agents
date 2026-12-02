# A checked power lower bound for rare distances

Let $R(n)$ be the minimum over planar sets of $n$ points of the number of distances realized by between one and $n$ unordered pairs. For some absolute $c>0$, every sufficiently large $n$ satisfies

```math
R(n) \ge c n^{1/247400}.
```

`RareDistanceRate.power_rate_247400` in [PowerRate.lean](PowerRate.lean) proves this directly for the upstream Euclidean definition `OMA.S_erdos_132.minRareCount`. Its finite form, `cardinality_bound`, says every planar set with $n$ points and $r$ rare distances satisfies $n<C(r+2)^{247400}$. Both $C$ and an eventual cutoff are effective through the expressions `threshold.coeff + 1` and `threshold.eval 1`. The real-valued theorem takes $c=1/(3C)$. The question of two rare distances for every $n\ge5$ remains separate. [Erdős and Pach's problem](https://www.erdosproblems.com/132) · [Upstream Lean statement](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/statements/erdos-132.lean)

## What changes in the proof

Gupta introduced the common-centre and block method. Factory's Lean proof provides the geometric estimates and a parameterized contradiction. For a requested count $t$, its peeling lemma supplies a layer containing more than $n/c_t$ points, with $c_t=t(4t-3)+1$. If the layer has at most $4\ell$ points, the chain of length $\ell$ has the required density as soon as $4c_t\le4k(2k-1)$. Here the subtraction in the layer formula is truncated in the natural numbers. The upstream wrapper takes $k=\max(t,c_t,2)$. Our proof checks the density inequality with $k=2(t+1)$, which preserves every geometric hypothesis while lowering the composed degree from $494800$ to $247400$. The existence of some power bound already follows from the earlier explicit thresholds. [Gupta's manuscript](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md) · [Factory's proof and choice of parameters](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/proofs/erdos-132.R1.H2.lean#L5686-L5707)

[ThresholdPolynomial.lean](ThresholdPolynomial.lean) proves a structural upper bound for natural expressions, covering products, powers, maxima, truncated differences and rounding to an even integer. Lean checks by definitional equality that our expression evaluates to Factory's exact `bigN (2*(t+1)) (16*758^3) (96^3) + (3+2*t^2)` and that the bounding degree is $247400$. Applying this with $t=r+1$ gives the finite result. [RateInversion.lean](RateInversion.lean) proves the real-root inversion. The Euclidean minimum is attained for every $n$ by nonemptiness and the well-ordering of the natural numbers.

## Replay and dependencies

To reproduce the theorem in a new directory, place these four files together: [PowerRate.lean](PowerRate.lean), [ThresholdPolynomial.lean](ThresholdPolynomial.lean), [RateInversion.lean](RateInversion.lean), and [replay.ps1](replay.ps1). Install Git and PowerShell, and provide Lean 4.33.1 and a built checkout of mathlib at revision `0df444a360eaa60ab8c11dca51a86af692955474`. One way to prepare that checkout on a system with Elan is to clone mathlib, check out the pinned revision, then run `lake exe cache get` in the checkout. Use the Lean binary selected by that checkout's `lean-toolchain`. [Pinned mathlib build instructions](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474#readme)

```powershell
./replay.ps1 -MathlibRoot /path/to/mathlib4 -LeanBin /path/to/lean
```

The script checks the toolchain version and mathlib Git revision, fetches the three immutable upstream blobs into a local Git cache, checks their SHA-256 values, and recompiles all six modules in dependency order. Its generated files live in `.public-source-cache` and `.public-replay-build` alongside the four release files. The upstream problem, reduction, and full geometry come from `lefttosolve2/open-math-agents` revision `8c50928c7717ecd9409cd1afda9776eb951b90db`. The upstream statement file contains the repository's placeholder for the full problem. The axiom audit verifies that this placeholder does not enter the power bound. [Pinned Factory proof](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/proofs/erdos-132.R1.H2.lean) · [Pinned problem](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/statements/erdos-132.lean) · [Pinned reduction](https://github.com/lefttosolve2/open-math-agents/blob/8c50928c7717ecd9409cd1afda9776eb951b90db/reductions/erdos-132.R1.lean)

```text
'RareDistanceRate.explicit_plane' depends on axioms: [propext, Classical.choice, Quot.sound]
'RareDistanceRate.cardinality_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'RareDistanceRate.power_rate_247400' depends on axioms: [propext, Classical.choice, Quot.sound]
```
