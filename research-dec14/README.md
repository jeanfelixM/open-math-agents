# Meanders, ribbon matrices and related problems

Research notes and proofs for [Left to Solve](https://lefttosolve.com/) developed with Codex for @jeanfelixM, 14 December 2026. Each folder gives the statement, dependencies and verification scope. A mathematical proof in this archive does not imply site acceptance or human peer review.

| Problem | Result and scope |
|---|---|
| [Borga, Gwynne and Park](arxiv-2212.00534/) | Whole-line finiteness, Conjecture 1.7, proved in Lean in the [companion project](https://github.com/jeanfelixM/infinite-noodle/tree/32865befec7044a59b5f5ef46a1d3b87ca06f062). Additional papers on tails, crossings and fluctuations. The joint scaling conjecture remains open here. |
| [MO 511452](mo-511452/) | Strict planar volume limits, [Lean submission](https://github.com/lefttosolve2/open-math-agents/pull/294224). The [paper](mo-511452/main.pdf) also treats higher dimensions. |
| [Nguyen and Pylyavskyy](arxiv-2605.12880/) | [Paper proof](arxiv-2605.12880/main.pdf) for all Kazhdan–Lusztig immanants, building on Ho2ru's sketch. Partial Lean formalization. |
| [MO 95052](mo-95052/) | [Paper proof](mo-95052/main.pdf) of positive survival and positive extinction for fair common marks. Conditional Lean criterion. |
| [MO 479341](mo-479341/) | Entry-sum Schur positivity in Lean for every order. Exact Schur support, [hook results through order 14](mo-479341/stanley-hooks/) and [mixing on the two phases](mo-479341/stanley-shuffle/). |
| [MO 348907](mo-348907/) | General bijective argument and weighted recurrence on paper. |
| [MO 424040](mo-424040/) | All-size recurrences and growth bounds with exact arithmetic. |
| [MO 378236](mo-378236/) | Independent Lean proof of the classical joint cycle count. Two earlier proof PRs exist. No duplicate submission. |
| [MO 444983](mo-444983/) | Hook moments separate rival shapes. Newton polygons recover prime-power hook counts. General reconstruction remains open here. |
| [MO 195198](mo-195198/) | Restrictions on eventual fairness of asymmetric walks. Partial results. |

### Replaying the Lean files

Use Lean 4.33.1 with the [pinned Lake project](mo-479341/stanley-lean/) and Mathlib revision `0df444a360eaa60ab8c11dca51a86af692955474`. From this directory, the standalone checks can be run with

```sh
here="$PWD"
cd mo-479341/stanley-lean
lake exe cache get
lake env python3 verify.py
lake env python3 "$here/mo-511452/verify.py"
lake env python3 "$here/mo-378236/verify.py"
lake env python3 "$here/mo-95052/lean/verify.py"
lake env python3 "$here/arxiv-2605.12880/lean/verify.py"
```

See the individual folders for optional site comparisons. The companion whole-line project has its own replay instructions. Credits to earlier proofs, discussions and upstream code are given with each result. The archived work is separate from the single-file Cantor submission.
