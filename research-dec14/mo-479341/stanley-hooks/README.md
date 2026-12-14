# Individual factors of the refined meander determinant

[Stanley on MathOverflow](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Left to Solve MO 479341](https://lefttosolve.com/p/mo-479341) · [Independent AI review](stanley-referee.md)

**Established for every order.** Take any nonconstant rational divisor $F$ of Stanley's determinant, made monic in $p_1$, of weighted degree $d$. For any fixed sequence of $\ell$ row or column deletions, maximize the lengths taken lexicographically over the Schur support of $F$. When $n<4\cdot2^\ell-2$, every coefficient attaining this maximum is positive. The argument keeps the original degree of the divisor. It works without knowing the irreducible factors. See the [proof by successive restrictions](stanley-analytic.md) and [exact support of the resulting leading terms](stanley-analytic-edges.md).

For hooks $(d-i,1^i)$ the [rank theorem](stanley-analytic-hook-rank.md) gives the cumulative ranks of their representation matrices for the matching permutations, a vanishing bound for each divisor and the exact support interval for the full determinant. The earlier factor results include all Schur coefficients through order 11.

**Established for $1\le n\le14$ by analysis and exact computation.** For every such divisor, the hook polynomial
$$ h_F(t)=\sum_{i=0}^{d-1} [s_{(d-i,1^i)}]F\,t^i $$
is nonzero and all its nonzero complex roots have strictly negative real part. Its coefficients are positive on a single nonempty interval and zero elsewhere. The elementary factors over the reals are a power of $t$, positive linear polynomials and quadratics with all three coefficients positive, with an overall positive sign fixed by evaluation on positive $t$. The root assertion is stronger than coefficient nonnegativity.

- [Reduction and proof for 12](stanley-analytic-hurwitz.md). It uses the [exterior formula](../stanley-eight/all-order-hook.md) and compresses the determinant to the middle kernel of an incidence matrix.
- [Orders 13 and 14](stanley-analytic-hurwitz-extension.md). The arithmetic uses exact modular interpolation, height bounds, integer reconstruction and strict interlacing tests. At order 14 the original matrix has 2,674,440 rows. The compressed determinants have at most 132.
- [Smaller orders and separate verification](stanley-referee.md). The two smallest blocks are analytic. Orders 7 to 11 require a separate calculation for the stronger root assertion. The earlier coefficient results alone do not prove it.

These are results on the determinant clause of the site problem. General Schur positivity for each irreducible factor remains unresolved. In particular we make no such claim for arbitrary non-hook coefficients in orders 12 and above. The Gram proof of the separate entry-sum clause was already on the site.

## Reproduction

From this directory use Python 3.10 or later with assertions enabled and a C++17 compiler supporting 128-bit integer operations. The default compiler is `clang++`, configurable with `CXX`.

~~~sh
python3 -B verify.py
python3 -B stanley-analytic-check.py
python3 -B stanley-analytic-hook-check.py
python3 -B stanley-analytic-support.py
~~~

[verify.py](verify.py) builds the generators in a fresh temporary directory. It computes the smaller cases, regenerates the three modular streams, and runs [the independent checker](stanley-review/audit.py) with the saved dyadic sign witnesses. The proof notes include commands to search for the witnesses again. The supplementary scripts for exploring ranks and zeros that import NumPy are optional. No sampled ratios or floating-point results enter the hook theorem. There is no Lean verification of these statements here.

