# Four cash-prize problems with a concrete next step

3 December 2026. Each offer below concerns the full problem. The computations and arguments here address subcases. Present payout arrangements have not been independently confirmed.

| Rank | Problem | Historical or listed offer | What would move it forward |
|---|---|---|---|
| 1 | [Erdős–Szekeres, #107](https://lefttosolve.com/p/Erdos107.erdos_107) | Erdős offered $500 for a proof and $100 for a disproof. Graham separately offered $1,000 for either. | Exhibit 33 rational planar points in general position such that no seven are in convex position. One such file of coordinates would refute the full conjecture. |
| 2 | [Power-of-two cycles, #64](https://lefttosolve.com/p/Erdos64.erdos_64) | The board lists $1,000. The older UC San Diego entry records $100 for a proof and $50 for a counterexample. | Look for a finite graph of minimum degree three with no cycle of length 4, 8, 16, … . Our inequality narrows the diameter-three search for a globally minimal counterexample. |
| 3 | [Logarithmic additive representations, #66](https://lefttosolve.com/p/Erdos66.erdos_66) | $500 listed. | Determine whether a set of nonnegative integers can represent each large integer as a sum of two members in asymptotically exactly $c\log n$ ordered ways. Our proof rules out every fixed-base finite automaton as a construction. |
| 4 | [An odd weird number, #470](https://lefttosolve.com/p/Erdos470.erdos_470.parts.i) | $10 for an example and $25 for a proof of nonexistence in the historical record. | An odd integer coprime to five with divisor sum $\sigma(n)=2n+6$ would settle existence. Searching for this exact excess gives a short, checkable witness. |

Erdős's two directions for #107 appear in the [problem history](https://www.erdosproblems.com/history/107). Graham's own [Problem 4](https://mathweb.ucsd.edu/~ronspubs/07_04_favorite_problems.pdf#page=3) explicitly includes a disproof. The conflicting #64 amounts appear on [Left to Solve](https://lefttosolve.com/p/Erdos64.erdos_64) and the [UCSD page](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/PowerOfTwoCycles.html). For #470 see the [prize discussion](https://www.sci.unich.it/~amato/papers/jnt2019.pdf#page=16) and [Fang's search bounds](https://arxiv.org/abs/2207.12906).

## What the geometry search covers

The seed is a specific integer realization of 32 points with largest convex subset six. The independent polygon checker verifies this directly. Published work already establishes one-point saturation for the classical construction and proves the conjectured bound for decomposable point sets. We removed one seed point and inserted two. The original points lie at the even abscissae from 0 to 62. Each inserted point may occupy any odd abscissa from −1 to 63 and any real ordinate consistent with general position. Both may use the same vertical line. [Saturation results](https://arxiv.org/abs/2312.01223) · [Decomposable sets](https://doi.org/10.4230/LIPIcs.SoCG.2025.13) · [Other anchored computations](https://arxiv.org/abs/2512.24061)

For removals 0 through 25, two independently written searches agree on every count for every pair of vertical lines. There are 398,735 single-point cells. Only 1,068 avoid creating a heptagon. Testing the surviving pairs gives 84,227 joint cells, including 5,920 in which the new points have the same abscissa. Every joint cell contains a convex heptagon. [Raw results](heptagon-first26.json) · [Independent replay](geometry-audit-all.json)

For removals 26 through 31, 36,835,191 pairs of individually admissible ordinate intervals survived the first test. Every placement in these pairs also yields a heptagon. A fixed heptagon can certify a whole rectangle because its orientation tests are affine in the two ordinates. When a single witness failed to cover a block, the search subdivided and checked the remaining orientation cells. A separate predicate checking all 35 cyclic triples reproduced the conclusion for removal 26. This completes all 32 choices of the removed point on the fixed 33 verticals. The interval pairs in this calculation can contain many joint cells, so the two totals measure different things. [Rectangle checker](rectangle_cover.py) · [Six results and cross-check](rectangle-cover.json)

The finite calculation covers infinitely many ordinates. Within an open cell every ordered triple retains its orientation, which determines which subsets are convex. For an individual point the cuts are the lines through pairs of anchors. For two individually feasible points, the additional boundaries come from triples consisting of both new points and one anchor. With the two abscissae fixed, these boundaries are lines in the plane of the two ordinates. Three collinear sites are excluded by the problem. The two checkers construct and visit these cells by different procedures. [Search](heptagon_pilot.py) · [Independent cell sweep](verify_pilot.py) · [Independent polygon checker](check_polygon.py)

To replay the first 26 removals, run these from this directory using Python 3.10 or later.

~~~sh
python -B check_polygon.py
python -B verify_pilot.py heptagon-first26.json --workers 4
python -B rectangle_cover.py --check rectangle-cover.json 26 27 28 29 30 31
~~~

The natural next geometry experiment allows the two abscissae to vary continuously. Proving the upper bound for seven would resolve only the seven-vertex case. A counterexample at seven would refute the universal conjecture.

## Other results

* **#64.** If a counterexample is chosen with least order and then fewest edges and has diameter at most three, its order is at most $6\Delta+4$. The proof counts walks of length at most three from cubic vertices. Together with the published computation through order 40, it forces maximum degree at least seven. The literature check and the computational dependency are recorded in the [proof and sources](graph-diameter.md).
* **#66.** Two-sided logarithmic representation counts would force the number of accepted length-$k$ digit strings to grow within constant factors of $b^{k/2}\sqrt{k}$. Their generating function would have to diverge like a pole of order $3/2$. Counts from a finite automaton have rational generating functions, whose poles have integer order. This excludes every automatic set in any integer base. Priority for this consequence is unverified. [Proof](automatic-bases.md)
* **#470.** For 24,024 specified squarefree kernels $m$, the exact search rules out excess six at every $n=3^a m p q$ with $a\ge1$ and the specified coprime prime factors $p<q$. Divisibility turns the unbounded search into a finite check. A separate count evaluated excesses of 146,312 distinct integers above $10^{28}$. Other excesses, kernels and factorizations remain possible. Reproduce the calculation with `python -B odd_weird/search.py --check odd_weird/receipt.json`. [Search and derivation](odd_weird/search.py) · [Result](odd_weird/receipt.json)
