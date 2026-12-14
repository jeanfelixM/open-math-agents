# Hirsch's randomly colored chords

**The answer to the fair-color question is no.** Under the connectivity interpretation below, the probability of termination is strictly between zero and one. The argument keeps a single global line and a single global color at every step. This is a paper proof, with selected parts checked in Lean.

[Full proof, 12 pages](main.pdf) · [Main source](main.tex) · [Biased marks](bias.tex)

## What is answered

[Christian Hirsch's question and comments](https://mathoverflow.net/questions/95052/on-randomly-colored-random-chords) concern a unit square with black horizontal sides, white vertical sides and independent invariant random lines hitting the square. A new line clips every currently surviving polygon it hits. Its new edges all get the same color. We test connectivity of the black subset of the boundary, as supported by Hirsch's simulations and [the proposed Left to Solve formalization](https://github.com/lefttosolve2/open-math-agents/pull/267173). A literal test of whether that subset equals a whole connected component of the entire polygon boundary would describe a different process.

For fair marks the answer holds whether an all-white cell is kept or discarded. In either convention termination at the first step has exact probability $(\sqrt2-1)/2$. With positive probability, the nested intersection of the unions of surviving closed cells has strictly positive Hausdorff dimension. Both positive survival and positive termination persist under sufficiently small adaptive biases, even when the conditional color probabilities depend on the hitting line.

For independent marks of fixed black probability $p$, put $m=\min(p,1-p)$. Under deletion of an empty black part, extinction occurs almost surely for sufficiently small $m$. If $S_N$ is survival at step $N$, for any $0<\eta<1$ and sufficiently small $m>0$ the bounds are
$$
     c m N^{-1-Cm}\le \Pr_p(S_N)\le C_\eta N^{-\eta},\qquad N\ge2.
$$
Thus the upper and lower decay exponents tend to 1 as $m$ tends to zero through positive values. No complete phase diagram or monotonicity in $p$ is claimed. If an empty black part is kept, a pure white family survives with positive probability exactly for $p<1/2$. For $p\ge1/2$ the two conventions have almost surely identical events of perpetual survival, with the bounds above on the rare-white branch.

## Why common randomness matters

A cell whose boundary changes color $2r$ times has weight $(r-1)_+$. For a fixed cut of an active cell the fair expected sum of child weights is the parent weight plus $1/2$ when one of the two inherited arcs has no transitions, with no gain otherwise. Normalize this gain away to get a mass with preserved first moment. Selecting histories proportionally to their mass leaves the geometry of the next hitting line unbiased. The proof controls thin cells using both area divided by squared integrated width and distances between vertices with different birth times. On typical histories the individual mass decays by a power of the step number. Discarding exceptional histories still retains at least half the expected total mass.

One mark can change many masses simultaneously. For distant cells an angular estimate bounds the measure of lines hitting both. For nearby cells disjoint interiors and the individual mass cap control the pair sum, including the diagonal. The resulting second moments are uniformly bounded. This is sufficient for positive survival. The approach reuses weighted histories, separation by scale and accounting for joint exposure from the noodle research. The statement $\theta=0$ itself is not a premise.

## Formal scope

At the check the [site entry](https://lefttosolve.com/p/mo-95052) had a pending statement by @maxkrut in [PR 267173](https://github.com/lefttosolve2/open-math-agents/pull/267173). It takes a uniform seed in $[0,1)$ for the fair color and keeps an empty black part, since Lean's `IsConnected` includes nonemptiness. Its operations agree almost surely with the paper's second convention. On a miss one appended inequality is redundant and the other side has no strictly feasible point. Tangencies and lines through old vertices are null at each finite step. The nondegenerate edges of the half-plane list are exactly the polygon edges. The countable product process supplies a counterexample to the universal assertion on paper.

[Question.lean](lean/Question.lean) preserves the upstream definitions and turns the assertion into a definition. [Chord.lean](lean/Chord.lean) proves properties of the line support, finite positive normalization, the iid coordinate law, a conditional disproof by a mass criterion, the elementary transition identity, the likelihood normalization, and common-draw and near/far second-moment estimates. In particular `ChordCheck.negative_of_mass` **takes the moment and extinction properties of a mass as hypotheses**. Constructing that mass on the polygon process and deriving its estimates from the geometry remain outside Lean. This is not a complete Lean disproof.

[Replay.lean](lean/Replay.lean) prints the types and axioms of 17 roots, rejects use of the upstream unproved theorem and replays all dependencies at trust level zero. Replay covered 36,956 declarations in standalone mode and 36,955 with the original statement, with only `propext`, `Classical.choice` and `Quot.sound`. The standalone graph also passed `leanchecker --fresh`. The one placeholder warning comes from the original upstream file in the second run. The review was performed on the version before editorial clarifications of the convention, exponent, clock law and exceptional event. No claim of human review or priority.

## Reproduction

Run `tectonic main.tex` here. In the [pinned Lake environment](../mo-479341/stanley-lean/) run `lake env python3 /path/to/mo-95052/lean/verify.py`. To test the proposed statement too, supply `--statement` with the path to the [pinned question](https://github.com/lefttosolve2/open-math-agents/blob/d13d1665d74e93634ddc0c539e24b1b9125e693f/statements/mo-95052.lean). The file hash is checked before use.
