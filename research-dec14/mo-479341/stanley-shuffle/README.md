# Uniform noncrossing matching walk

[Proof](proof.md) · [Independent AI review](REVIEW.md) · [Exact diagnostics](check.py)

[Stanley's question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) about shuffling uses independent uniform noncrossing perfect matchings. The ambient sign-class target misses a parity constraint, as in the [earlier lower bound](../stanley-structure/full-shuffle-lower-dec07.md). On the attainable two phases the mixing time of the **entire permutation** in total variation is

$$
\Theta\big(\sqrt n(\log n+\log(1/\epsilon))\big),\qquad 0<\epsilon\le1/2.
$$

The new upper bound uses a conditional product of random local replacements, inspired by the color selection in the [stationary proof](https://github.com/jeanfelixM/infinite-noodle). This argument concerns a product of more than two fresh matchings. The [Left to Solve formal statement](https://lefttosolve.com/p/mo-479341) selects the Schur questions, so a proof of mixing does not complete it.

From this directory use `python3 -B check.py` with Python 3.10+ and assertions on. The finite checks enumerate all compatible local replacements through order 10 and all generated groups through order 5. They verify the local singular norm by rational symmetric elimination and test the height and rotation counts. Two retained triples require at least eight slots in total, since their protecting sites must also be disjoint. The estimates for arbitrarily large orders follow from the mathematical proof. No Lean verification of the mixing theorem is claimed.
