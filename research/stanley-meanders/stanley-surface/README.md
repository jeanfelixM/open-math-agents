# Stanley's refined determinant and its three-shape surface

Stanley's rational factor conjecture holds through order eleven. At orders nine, ten and eleven the numbers of distinct rational irreducible factors are eight, eight and six, respectively. All are Schur positive in their monic normalization. The projective three-shape surface has only finitely many complex singular points in every geometric dihedral sector in all defined orders from three through ten. Global finiteness at order eleven and beyond, and the positivity conjecture at order twelve and beyond, remain unresolved here. The characteristic polynomial has the analogous factor result at the certified orders. [Original question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Earlier archive](../stanley-eight/README.md)

## Results in arbitrary order

* [Distinguished factor](DISTINGUISHED-FACTOR.md). Each order has a simple rational absolutely irreducible factor in the invariant sector. Its simple rational zero follows from the exact inverse-connected sum $2(2^n-1)/(n+1)$. At even orders there is a second distinct such factor. The only possible ranks below $2^{\lfloor n/2\rfloor}$ of the full power-sum matrix are zero and one; the nonzero rank-one specializations are classified. [Independent exterior-algebra proof and mixed inverse identity](general/SIGNED-INVERSE.md)
* [Odd-order singularity](rank/PARITY-ALL-ORDERS.md). The point $[0:0:1:0]$ is singular in every sector at every odd order at least nine. Its multiplicity grows at least as $(1/4-o(1))C_{(n-1)/2}$ uniformly over sectors. [Local compression and isolated singularity checks in orders 9 and 11](rank/PARITY-VERTEX.md)
* [Parity plane](PARITY-PLANE.md). A plane fixed by the sign involution detects singular curves via the reducedness of its section and the coefficient of $z^2$ at its singular points. The stated nonvanishing is sufficient. [An order-five counterexample and a Sylvester test](SYLVESTER.md) show that it fails at a same-sign node, where the fourth-order term instead proves isolation.
* [Forest cuts](FOREST-CUTS.md). A lattice forest volume identifies the extreme rank blocks of near-connected overlay indicators. Encoding the second shape by a single polynomial of its cut vector requires degree $2\lfloor n/2\rfloor$. [Rank bands, deletion and the exterior basis](rank/RANK-AND-EARS.md) · [Largest real eigenvalue and quantitative sector gap](PERRON.md)
* [Schur-support estimate](general/TAIL-BAND.md). Gram-minor valuations force a wider vanishing band near the first row and first column of every full factor, with a nonnegative leading layer at the specified rank thresholds.

## Finite certificates

* [Order nine](nine/ORDER-NINE.md) and [order ten](SURFACE-TEN.md) use exact discriminants to exclude global singular curves. The reported proof at order ten uses symmetry to transport the good plane between sectors.
* [Orders ten and eleven](FIBERS.md) use the irreducible degrees of several finite-field fibers and a smooth rational point. This certifies the full factorizations independently of global surface smoothness. [Alternative rank-one test for the invariant sector](general/RANK-ONE.md)

## Reproduction

Keep this folder next to `stanley-eight` and `stanley-six`. Run Python with assertions enabled and install NumPy, SymPy and python-flint 0.8.0. The optional second invariant-sector implementation uses a C++ compiler. The certificate documents give the exact commands for each test. From this directory the main factor replays are

```sh
python -B fiber_certificate.py 10
python -B fiber_certificate.py 11
python -B review_ten.py
python -B rank/review_eleven.py
python -B connected_residue.py
```

The smoothness runs are `python -B nine/sector_nine.py`, `python -B signed_ten_surface.py`, and `python -B nonreal_ten_surface.py 1 2 5`. For the ordinary multiple points run `python -B rank/parity_tangent.py 9` and `python -B rank/parity_tangent.py 11`; `python -B rank/review_character.py` checks the signed character formulas. These are paper proofs with exact arithmetic, with no Lean formalization claimed.
