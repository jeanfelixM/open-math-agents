# Stanley's meander determinant at order eight

There are exactly seven irreducible rational factors at order eight, all Schur positive after monic normalization. The factor degrees are 520, 240, 240, 520, 752, 1488 and 2720, with multiplicities 1, 1, 1, 1, 2, 2 and 2. The same statements apply to the characteristic polynomial with positivity coefficientwise in its characteristic variable. These results concern the refined power-sum matrix on all 1,430 noncrossing matchings. Stanley's assertion for arbitrary order remains open here. The original character Gram observation on the desk is due to @SantaDemolisher. [Source question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Problem board](https://lefttosolve.com/p/mo-479341)

- [The full commutant](COMMUTANT.md) is exactly the image of the dihedral group algebra, of dimension 32. Two explicit evaluations already have this commutant. The proof includes all-order permutation symmetries and a positivity result before specializing independent Schur variables.
- [The seven factors](FACTORS.md) are certified using exact finite-field factorizations and descent. A second implementation rebuilds the matching list and certifies the degree witnesses.
- [The two-matrix test](SPARSE.md) shows that the individual order-eight geometric blocks are absolutely irreducible. Their projective plane sections are smooth, with full symmetric monodromy for the eigenvalue projection.
- [The odd-order obstruction](ODD-OBSTRUCTION.md) shows why the same smoothness proof cannot hold for all orders. [Adding a third overlay type](THREE-SHAPE.md) gives one fixed choice that works throughout orders five to eight. A uniform theorem on the singular locus of this larger matrix family would be sufficient for the conjecture. [An alternative tangent test](factor-tangent.md) works at a rank-one specialization.
- [At the original degree](factor-first-row.md), every full factor has a provable band of vanishing Schur coefficients and a nonnegative layer near the first row and first column. [After multiplication by sufficiently many copies of the first power sum](all-order-boundary.md), all two-row, two-column and hook coefficients are nonnegative.
- [The hook specialization](all-order-hook.md) has nonreal zeros in every order divisible by eight. The explicit irreducible octic occurs exactly 16 times at order eight, and its location among the seven factors is [determined exactly](factor-hook-octic.md). This rules out a stronger real-rootedness argument.

## Reproduce the certificates

Use Python 3, NumPy, SymPy and python-flint, with assertions enabled. Keep the adjacent stanley-six directory for its Catalan generator. Each proof specifies the applicable commands. From this directory the core independent replays are

~~~sh
python -B commutant.py
python -B review_commutant.py
python -B review_eight.py
python -B review_sparse.py
python -B sparse_pencil.py
python -B three_shape.py
python -B all_order_hook_check.py
python -B factor_hook_octic.py
~~~

The three direct full-matrix residues are 50, 655 and 684 at (prime, first power sum) = (769,11), (881,19) and (929,23), using the remaining power sums fixed in the factor certificate. The finite computations certify the asserted orders. The all-order statements use the linked paper proofs. No proof-assistant verification is claimed for this work.
