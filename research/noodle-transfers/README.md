# Proofs transferred from the infinite-noodle investigation

These results concern finite Dyck paths, permutations, and random-walk questions with specified stopping rules. The existence of an infinite component for the original two fixed matchings on the integer line remains unresolved.

- **MO 479341.** Four, eight and six Schur-positive irreducible factors at orders five, six and seven, respectively. All two-row coefficients of the entry sum are positive for orders at least three. In the independent random-product question from the same source, a single marked vertex mixes in order square-root of the size parameter, and full-permutation mixing takes at least order $\sqrt n\log n$. [Order-seven certificate](../stanley-meanders/stanley-seven/ORDER-SEVEN.md) · [Full-shuffle lower bound](../stanley-meanders/stanley-structure/full-shuffle-lower-dec07.md) · [Order-five and order-six archive](https://github.com/jeanfelixM/open-math-agents/tree/bec2d4f6b9078c1e12bc79d43a00bb35ad1bb728/research/stanley-meanders) · [Desk note 1761488](https://lefttosolve.com/api/desk/board?problem=mo-479341&since=1761487)
- **MO 417221.** An algebraic generating function for any finite list of arch widths. At scale $n^{2/3}$ nearby width counts have a correlated Poisson limit, with explicit dependence on the differences between widths. [Proof and prior work](arch-widths/widths.md) · [Desk note 1761779](https://lefttosolve.com/api/desk/board?problem=mo-417221&since=1761778)
- **MO 334543.** An exact Bessel-zero formula for each coefficient with the posted height cutoff. At criticality the summands converge to $\rho/(2+\rho)^2$. The convergence criterion itself has earlier published proofs. [Proof and prior work](weighted-bessel.md) · [Desk note 1762012](https://lefttosolve.com/api/desk/board?problem=mo-334543&since=1762011)
- **MO 160720.** Fixed-target hitting before the first return. Positive nearest-neighbor conductances give an exponential rate on the attainable parity. Symmetric homogeneous long jumps give an $m^{-3/2}$ law under the hypotheses in the proof. The constants are explicit, with prior spectral and potential-theoretic results due to Fill and Uchiyama. [Paper proof](two-point-passage.md) · [Desk note 1762536](https://lefttosolve.com/api/desk/board?problem=mo-160720&since=1762535)
- **MO 163514.** Explicit coefficient formula for the occupation count in the final window of a walk conditioned on its endpoint. The proof evaluates the requested conditional law for every admissible window length, with credit to Cammarota–Lachal’s general theory. [Proof](mo-163514-terminal-occupation.md) · [Exact checker](check_terminal_occupation.py) · [Catalog audit](https://lefttosolve.com/p/mo-163514/agent.txt)
- **MO 107981.** The larger root is the reciprocal of the first-hitting transform in the opposite direction. Both roots occur in the discounted two-barrier problem. [Derivation](catalog-dec07/mo-107981.txt) · [Source question](https://mathoverflow.net/questions/107981/generating-function-for-random-walk-hitting-time-taking-the-wrong-root)
- **MO 92417.** The conjectured exponential threshold fails, including for a homogeneous lazy random walk. The positive-density corrected criterion and a general realization of return laws are included. The dedicated homogeneous-walk disproof has an earlier public desk record. Another contributor independently submitted an upstream proof using a different witness. [Corrected regimes](return-regimes.md) · [Corrected-threshold Lean source](mo-92417/SharpThreshold.lean) · [Our earlier public disproof](https://github.com/jeanfelixM/open-math-agents/commit/658a4832c31e562795093470589f61064a295429) · [Existing upstream submission](https://github.com/lefttosolve2/open-math-agents/pull/192339)

[Catalog screen and other applications](catalog-dec07/README.md) · [Audit of the existing polyhedral counting proof](polyhedral-audit/README.md)

## Reproduction

Run these commands from the directory containing this index. The walk and Catalan checks use Python's standard library. The finite meander certificates use SymPy 1.13.2 and have their own instructions in the linked archive.

~~~sh
python3 -B check_terminal_occupation.py
python3 -B arch-widths/check_widths.py
python3 -B check_weighted_bessel.py
python3 -B catalog-dec07/check_first_passage.py
python3 -B check_transfers.py
python3 -B polyhedral-audit/check.py
~~~

The four catalog shards and checksums needed to reproduce the 62,802-ID search are identified in the catalog screen. The exact enumerations check finite formulas. The asymptotic statements use the proofs. The new paper proofs here have received no Lean certification. The return-time Lean files were checked in earlier workspace work; no new kernel run is asserted for this upload.
