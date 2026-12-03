# Forcing a convex heptagon from 29 prescribed points

Computational research note, 3 December 2026. [Read the paper](heptagon-stability.pdf) · [Download the complete certificate](certificate.zip) · [File checksums](SHA256SUMS)

Let $S$ be the explicit 32-point planar configuration in the accompanying paper. Its largest convex subset has size six. An **order type** records the direction of every ordered triple of distinct points. A copy can change coordinates and can undergo an overall reflection. Throughout, no three points are collinear. A convex heptagon may contain other points in its interior.

**Four-point replacement theorem.** Delete any three points from $S$. Move the surviving 29 anywhere that preserves the orientation of their triples, then add four arbitrary points. If the 33 points are in general position, seven are the vertices of a convex heptagon. The largest heptagon-free size for each of these 29-point anchor order types is exactly 32. The original seed attains that size.

A 33-point counterexample to the unrestricted conjecture can therefore share at most 28 points' order type with this seed. In a search starting from $S$, at least four seed points must be discarded and at least five new ones introduced. The proof covers all 4,960 three-site deletions by checking 116 representative order types and explicit bijections for every deletion. The other 29-point order types in the plane remain outside this theorem.

The four-point proof uses 1,802 variable triple signs. When a tentative Boolean assignment suggests a convex heptagon, the search extracts a shorter certificate by building the heptagon one vertex at a time from its convex anchor subset. Each insertion checks the three turns around its edge. An independent checker verifies the insertion rule from determinant sign identities and validates every retained clause before deriving a contradiction. Across all cases it checks 1,618,462 input clauses and 286,103 reverse-unit-propagation steps. Lean 4.33.1 independently accepted all 116 Boolean refutations. A separate encoding based on four-point convexity independently verifies two representative cases. The package includes all 116 proofs. [Four-point proof](four-free.md)

**Three-point replacement theorem.** Delete any two points of $S$. Place the remaining 30 anywhere in the real plane with their order type preserved, and add three arbitrary points in general position. The resulting 33-point set contains a convex heptagon. The threshold is sharp for each choice of deleted points, since the original 32-point set contains the same 30-point subset and avoids convex heptagons.

Equivalently, a hypothetical 33-point counterexample cannot share the order type of any 30-point subset of $S$. This removes the restrictions on both coordinates from the earlier fixed-vertical experiment, allows another replacement, and permits every retained point to move. The general Erdős–Szekeres question also includes sets with other anchor order types. [Prior experiment](https://github.com/jeanfelixM/open-math-agents/blob/ba42248baa7e0de88324f275dc5240038aa0f151/research/prize-scout-20261203/REPORT.md) · [Problem 107](https://lefttosolve.com/p/Erdos107.erdos_107)

## Why the finite computation covers continuous motion

Orientations are signs of determinants. Every possible realization of the anchors and placement of the three free points gives these signs a value. The search uses only conditions that each genuine heptagon-free realization must satisfy. The contradiction therefore applies even to coordinates never considered explicitly.

For four points $a,b,c,d$, their affine-dependence coefficients have signs given by $[bcd],-[acd],[abd],-[abc]$, where brackets denote oriented area. A split into two positive and two negative coefficients means the four points form a convex quadrilateral. A split into one and three means that one point lies inside the triangle of the others. If seven points have every four-point subset convex, the seven are in convex position. Otherwise some point would lie in the convex hull of the other six and, by planar Carathéodory, in a triangle of three of them.

The three-free-point proof encodes this criterion, determinant identities, and forced heptagons from convex anchor hexagons. Its Boolean refutations have a combined 608,869 retained assumptions and 132,434 reverse-unit-propagation steps. A separate checker reads every retained assumption as geometry and replays every deduction without the generator or SAT solver. Lean 4.33.1's standard LRAT checker independently accepts the propositional proofs. The Euclidean-to-Boolean argument and the relabelings are checked separately from Lean's Boolean replay.

There are 496 choices of two deleted points. They give 36 distinct order types up to relabeling and reflection. The coverage check compares every triple under an explicit bijection for all 496 subsets. Proof generation, equivalence classification and verification are separate operations. The companion package supplies the seed, maps, proof cores, source code and receipts.

## Independent check of the original two-point question

For one deletion and two replacements, two further computations agree. The order-type computation verifies each of the 32 deletions with a separate orientation certificate. The coordinate computation uses exact projective polygons covering every individually feasible placement in the real plane. Its 74,423 polygons yield 309,761,127 unordered same-deletion pairs, counting a polygon paired with itself. A hierarchical check covers those pairs with 1,410,037 group tests. Its arithmetic uses integers, including for the directions at infinity. Possible exceptional positions on subdivision lines follow by perturbation because strict orientation signs are open conditions. These two proofs use different representations of the search space. [Previous saturation results](https://arxiv.org/abs/2312.01223) · [Prior anchored SAT work](https://arxiv.org/abs/2512.24061)

## Reproduction

Extract **certificate.zip** and run **python -B verify.py --workers 4** for the 29-anchor theorem. Python 3.10 or later suffices. Use ordinary Python with assertions enabled. The detailed commands below start in the extracted directory.

~~~sh
python -B four_search/check_four.py --all --workers 4
python -B verify_family.py pair-classes.json pairs --replay --workers 4
python -B semantic/check_axioms.py --folder pairs --workers 4
python -B sat/check_certificate.py
~~~

The first command verifies the strongest theorem, including all 4,960 relabelings, using only the Python standard library. The second checks the 496 relabelings and regenerates the proof inputs for the three-free-point method. The third checks those geometric assumptions independently. The last checks the two-free-point certificates and the seed's largest convex subset. Optional Lean replay and the coordinate-domain check are documented inside the archive.

Damásdi, Dong, Scheucher and Zeng studied saturation by one-point addition. Baek and Balko prove the conjectured bound for decomposable configurations. The statements above concern arbitrary extensions around a specified family of anchor order types. Publication priority and independent external mathematical review remain open. No prize is claimed. [Saturation paper](https://arxiv.org/abs/2312.01223) · [Decomposable sets](https://doi.org/10.4230/LIPIcs.SoCG.2025.13) · [Graham's historical offer, Problem 4](https://mathweb.ucsd.edu/~ronspubs/07_04_favorite_problems.pdf#page=3)
