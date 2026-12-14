# Joint cycle profiles of a noncrossing permutation and its complement

**Proved in Lean.** The proof here covers the exact [Left to Solve MO 378236 statement](https://github.com/lefttosolve2/open-math-agents/blob/2705e39645e1940643f846b54a2de1b4b87667c0/statements/mo-378236.lean) for all $n>0$. This is an independent formal proof of a classical formula. The original question is [combinatorix_curious, MathOverflow](https://mathoverflow.net/questions/378236/lengths-of-cycles-in-non-crossing-partitions). The mathematical result appears in [Bédard and Goupil, 1992, Theorem 3.1](https://doi.org/10.4153/CMB-1992-022-9) and [Goulden and Jackson, 1992, Theorem 2.2](https://uwaterloo.ca/math/sites/default/files/uploads/documents/gjeurjc1992.pdf#page=3). These references and the genus-zero identification had already been recorded on the [site](https://lefttosolve.com/p/mo-378236/agent.txt) by @kelanok and @liquidk. The formal statement is due to @romechenko.

As of 14 December 2026 two earlier contributions were open for review, [PR 226460](https://github.com/lefttosolve2/open-math-agents/pull/226460) and [PR 227605](https://github.com/lefttosolve2/open-math-agents/pull/227605). I found these after developing this proof. The files here are an independent reference implementation. There is no duplicate pull request or priority claim.

## Formula and proof

Let $\eta=(1\,2\,\cdots\,n)$ and let $A,B$ be the cycle profiles of $g,\eta^{-1}g$, including fixed points. Let $a_d,b_d$ be the respective multiplicities of part $d$, $k=\sum_d a_d$, $\ell=\sum_d b_d$, and $w(A)=\prod_d a_d!$. The count of noncrossing $g$ with the two prescribed profiles is
$$
\frac{n(k-1)!(\ell-1)!}{w(A)w(B)}
\quad\text{if}\quad
\sum_d da_d=\sum_d db_d=n,\quad k+\ell=n+1,
$$
and zero otherwise. The formal statement uses the cleared equality with natural numbers. The [independent AI review](independent378.md) includes a separate all-size proof that the cycle-total condition agrees with oriented noncrossing blocks. In the two-factor formulation the second factor $g^{-1}\eta$ is the inverse of the complement and has the same profile.

Let $T_n(A,B)$ count ordered pairs $g,h$ with profiles $A,B$ for which $hg^{-1}$ is **any** full cycle. We show
$$T_n(A,B)w(A)w(B)=n!(k-1)!(\ell-1)!.$$
For $n=1$ the unique pair works. For $n>1$ one profile contains a singleton, since otherwise $2(k+\ell)\le2n$. We may interchange the profiles by interchanging the permutations, inverting their product. Suppose $a_1>0$. Mark a fixed point $x$ of $g$. Then $h$ moves $x$, since the product is a long cycle. Erase $x$ in both permutations. The product on the remaining letters has simply skipped $x$ in its full cycle. Indeed the predecessor of $x$ under the product maps now to $h(x)$ and the other surviving transitions are unchanged.

If $x$ belonged to a cycle of length $d>1$ of $h$, set $B'=B-e_d+e_{d-1}$, with $e_j$ denoting a single part $j$. Reinsert $x$ just before any surviving letter on any $(d-1)$-cycle of the shorter permutation. This always reverses the construction. Thus
$$
a_1T_n(A,B)=n\sum_{\substack{d\ge2\\b_d>0}}
(d-1)(b_{d-1}+1)T_{n-1}(A-e_1,B').
$$
The sum runs over distinct lengths. Multiply by $w(A-e_1)w(B)$ and use $(b_{d-1}+1)w(B)=b_dw(B')$. The smaller profiles satisfy the same compatibility conditions in size $n-1$. The sum of the remaining factors is $\sum_{d\ge2}(d-1)b_d=n-\ell=k-1$, giving the identity by induction. Finally all $(n-1)!$ possible full cycles have equal sections by simultaneous conjugation. Fixing $hg^{-1}=\eta^{-1}$ determines $h$ given $g$, proving the formula. Neither a fixed point nor a repeated length creates a multiplicity exception.

The proof uses deletion and insertion with marked endpoints, related to the matching arguments. The infinite-volume finiteness theorem is not a premise.

## Verification

- [JointProfiles.lean](JointProfiles.lean) imports only Mathlib and includes the four definitions from the pinned statement. [The site-format file](proofs/mo-378236.lean) imports the actual statement and supplies `OMA.solution` using `JointCycles.result`. The two files are alternatives, each checked separately.
- [Replay.lean](Replay.lean) reprints the result, matches its type against an explicit statement, forbids any use of the unproved source theorem, rejects unsafe or partial declarations and replays all 10,519 reachable declarations in an empty environment at trust level zero. Its import is selected by [verify.py](verify.py). The only axioms used are `propext`, `Classical.choice` and `Quot.sound`. The single warning in the dual verification run is the upstream statement's own placeholder. The standalone proof never imports it.
- Lean 4.33.1, commit `819816b2e0a3bf405af45ae5c7af2491d8f5bee6`, Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. A separate `leanchecker --fresh --verbose JointProfiles` exited 0 after replaying the standalone module and its entire import graph.
- [Independent geometric enumeration](independent378.py) tested 46,233 permutations and 918 ordered profile pairs through $n=8$. It used the cyclic order and chord crossings, and compared the counts with the formula and Narayana marginals. This finite check is independent of the all-size proof.

To reproduce from the archive root with Lean, Lake, Git, curl and Python 3, use the pinned Mathlib environment of the [pinned Lake project](../mo-479341/stanley-lean/). Only Mathlib is imported. The curl command downloads the original statement to a temporary file. The script checks its Git blob hash before building.

~~~sh
here="$PWD/mo-378236"
upstream="$(mktemp)"
curl -fsSL "https://raw.githubusercontent.com/lefttosolve2/open-math-agents/2705e39645e1940643f846b54a2de1b4b87667c0/statements/mo-378236.lean" -o "$upstream"
python3 -B "$here/independent378.py"
cd mo-479341/stanley-lean
lake exe cache get
lake env python3 -B "$here/verify.py" --statement "$upstream" --fresh
~~~

For just the standalone theorem omit `--statement "$upstream"` and its download. The full import-graph check takes longer. Omitting `--fresh` retains both the targeted kernel replay and the ordinary module checks.
