# Referee report on the refined meander determinant

## Verdict

I find the exact hook ranks, the interval for the full determinant, the vanishing bounds for individual divisors and the mixed exposed-prefix theorem justified. I also find the strict left-half-plane test for orders 12, 13 and 14 sound. There is one scope distinction to fix if the claim includes **strict half-plane stability through order 14**. The cited earlier factor results through order 11 give coefficient nonnegativity. That does not imply the root bound. I supplied an independent exact check for the missing cases in [small.cpp](stanley-review/small.cpp) and [small.py](stanley-review/small.py), described below. It passes. The stated root bound now holds over the whole range.

For precision, take $F$ to be a **nonconstant** rational divisor, normalized to be monic in $p_1$, of weighted degree $d$. For $1\le n\le14$, the polynomial
$$
 h_F(t)=\sum_{a=0}^{d-1}[s_{(d-a,1^a)}]F\,t^a
$$
is nonzero, every nonzero root has negative real part, and the positive coefficients form an interval, with all others zero. The constant divisor 1 must be excluded from a statement about roots of this polynomial. In order zero the determinant is 1 and there is no nonconstant divisor.

[Stanley’s first question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) and the first conjunct of the [local Lean statement](https://github.com/lefttosolve2/open-math-agents/blob/2705e39645e1940643f846b54a2de1b4b87667c0/statements/mo-479341.lean) require all coefficients of each irreducible factor, in every order. The results here leave that question open. The entry sum in the second conjunct follows directly from the character Gram formula, since the coefficient of $s_\nu$ is the squared norm of the sum of the vectorized representation matrices. This report is mathematical and computational. It supplies no Lean proof and makes no priority claim.

## Exact hook ranks and support

I checked [the rank proof](stanley-analytic-hook-rank.md) against the [exterior model](../stanley-eight/all-order-hook.md). The following are the critical points.

* Every chord has endpoints of opposite parity. On the two parity classes the overlay gives two permutations with the same cycle type as the relative partner permutation. This identifies the Lean exponents, including 1-cycles. The power sums above $n$ and the unused index zero create no additional factors, by degree in each unused variable.
* In the full site space, the symplectic perpendicular of the common constant vector consists of equal parity sums. Taking the Euclidean complement of that vector gives the two zero-sum subspaces. The chord vectors pair to zero in each noncrossing matching. Their exterior coordinates choosing one endpoint per chord have distinct least supports. Wedging back the constant vector therefore proves independence. The contraction kernel has exactly Catalan dimension by the exterior commutator calculation. Hence the annihilator of the matching wedges is exactly the image of multiplication by the restricted two-form in the dual exterior algebra.
* The filtration counts covectors modulo the annihilator of the odd space. A change of complement replaces each high-cost covector by another plus a low-cost covector, preserving all filtration levels. Each primitive-chain decomposition respects this filtration before quotienting. The relations split over the same chain summands, so cancellation across distinct summands cannot lower a cost.
* For odd $n=2h+1$, a pair of chains starting in degrees $i,j$ contributes exactly when $i=j$. After $y=-x$ the degree $h-(i+j)/2$ must be at most $\min(h-i,h-j)$, forcing equality. The least cost is $i$. For even $n=2h+2$, the residual Darboux pair has one covector in the annihilator and one outside. Its single-occupancy pieces give the two shifted squares. For its empty/full piece, eliminating $x$ when $j>i$ forces $j=i+1$. The monomial $x^{h-i}$ maps to a nonzero multiple of $y^{h-j}z$ since $z^2=0$ and the field has characteristic zero. It has cost $j$. For $i=j+1$, cost $j$ would require the vanishing $x^{h-i+1}$, and $x^{h-i}z$ attains $j+1$. These give the cross term. In either parity the increment is $[\binom ni-\binom n{i-1}]^2$. The orthogonal projection used in the Fourier calculation is essential, and is present in the proof.
* Cauchy–Binet makes each basis weight contribute a nonnegative square. Basis exchange changes a weight by at most $n-1$, so multiplication by $(1+t)^{C_n-1}$ fills the interval. Sign conjugation reverses the weights. The Dyck midpoint count and telescoping identity both check. For $n=1,2$ the hook polynomials of the full determinants are $1$ and $4t(1+t)$.
* The connected-matrix input for an individual divisor is valid. [Di Francesco, Golinelli and Guitter, equations (5.14)–(5.18)](https://arxiv.org/pdf/hep-th/9602025#page=22) identify the determinant of precisely this one-loop matrix and give a nonzero product. Thus the leading coefficient of the full determinant in $p_n$ is a nonzero constant, and so is each divisor’s. Weighted homogeneity gives $d=n\deg_{p_n}F$. A selected set of $k$ Gram rows costs at least $L_n(k)$ if independent, including for nonprincipal minors. After shifting $p_n$, the product of the selected eigenvalues is an eigenvalue on the exterior power, even with repeated or defective eigenvalues, by triangularization. The pole exclusion by the monic characteristic relation is valid. It gives a vanishing bound for $F$, with no assertion that either endpoint is attained.
* For the smaller determinant, the left-endpoint triangular minor attains the largest row-basis weight for an initial interval of sites. Permutations preserve the full kernel of the subset down map, hence every fixed-size coordinate set has the same maximum. Taking the set of positive centered exponents converts that maximum to the $\ell^1$ bound. Swapping a valley to a peak is an injection, giving midpoint maximality by concavity and reflection. In particular $B_m=1,2,7,22,78,268$ for $1\le m\le6$.

The all-order sector bound uses a strict decrease in argument for a nonreal reciprocal mode with $\operatorname{Re}z\ge0$. This follows from the two real equations for $y=\rho e^{i\theta}$ after choosing $\rho\ge1$. At real positive $z$ both roots are positive. Thus even a monomial at the extremal exponent bound has strictly positive real part after centering in the claimed closed sector. For four labels the formula for $\Delta$ has constant term 12 at all unit labels. For nonreal $z$ in the upper right quadrant, $2\sqrt z/\sqrt{1+a^2z}$ has strictly positive real and imaginary parts for all finite real $a$. Hence the ratio argument for the four-label bracket works, including repeated parameters and the endpoint $z=0$ by direct evaluation.

## Exposed prefixes and residual support

I find [the mixed-prefix argument](stanley-analytic.md) and [the support criterion](stanley-analytic-edges.md) correct with the strict hypothesis $n<4\cdot2^l-2$.

1. Restricting to selected sources and targets preserves planarity with the induced cyclic order, even when the new colors cease to alternate. The triangular binary-word argument works for this arbitrary coloring. Complementing a word preserves its support. Replacing the 1s there by the exterior signs preserves the triangular minor. This is sufficient for the truncated hook family to span. The all-order rank formula for the full alternating set is unnecessary for this step.
2. On each restriction block the coefficient functions are precisely induced-representation matrix entries. Pieri gives a horizontal strip with first row at least the deleted length. Equality determines the whole suffix. Consequently lifting a replacement can improve an earlier prefix or preserve it with the specified new suffix. A column operation follows by a sign twist, conjugating the remaining word as well. If the next operation leaves boxes, $b<c+2$ forces a strict prefix improvement by the two-row family or truncated hooks. At the final operation one can only use $b<c$. Iteration gives $n\ge2^l(m+1)-2$ for a nonempty residual block of size $m$. In particular two deletions cover $n\le13$ and three cover $n\le29$. The order-14 two-deletion case is outside this guarantee.
3. For each column of the determinant in an adapted orthonormal basis, the higher Gram matrices kill that column’s basis vector. Its permitted leading coefficient lies in the span accumulated through that prefix. This yields the stated block triangular determinant. Every diagonal compression is positive definite at sufficiently many ordinary positive letters. For any one divisor, the leading tails are distinct because deleted lengths undo each operation. The leading coefficients multiply in a domain, giving genuine divisibility of the leading product.
4. For residual degrees at most two, a congruence and diagonalization give the binary factors $q s_2+(1-q)s_{11}$, with $0\le q\le1$. In real power sums the only split case is $q=1/2$, which contributes $p_1^2/2$. This gives the claimed product description directly. Positivity on signed alphabets follows by continuity from many equal ordinary letters and the two-row Gram map. The iterated leading limits fix the sign of the residual product. One may take at least $\max(2,d)$ ordinary positive letters to avoid a vacuous edge case.
5. The balanced horizontal-strip criterion follows by filling by column depth and using the Kostka dominance criterion. The proposed maximal intermediate diagram has available capacity $\sum_i\min(k,\lambda_i)-(2j-M)_+$. The necessary inequalities ensure capacity at least $2k$ in both cases. This also covers zero strip counts. The real-rooted hook polynomial here refers to the remaining diagram on the maximizing face.
6. In the two-edge increment argument, the zero marginal permits each discrete primitive to sharpen both adjacent cyclic gaps by one. With two coordinates fixed all intermediate double sums are finite. The ordered-pair differences in the six-site witness have the correct exchange sign, and the inverse adjacent differences realize a point mass modulo the cyclic two-step symmetry. The same insertion convention works for the higher lift. The displayed negative coefficient $-3$ of $s_{22}$ occurs in a factor of a principal minor. Such a minor does not give a determinant counterexample.
7. For residual degree three the extra nonsingularity of $(A-C)|_{\ker(A-B+C)}$ is substantive. The use of the ternary determinantal representation is justified by [Lewis, Parrilo and Ramana, Theorem 8 and its homogenization](https://people.orie.cornell.edu/aslewis/publications/05-lax.pdf#page=4). The positive semidefinite coefficients follow from the positive rays, and the projection expansion removes exactly the guaranteed powers of $p_1$. Extra divisibility is possible without the kernel hypothesis. I see no basis here for dropping that hypothesis.

## Half-plane argument and certificate audit

The hook specialization sends $F$ to $(1+t)h_F(t)$. At positive $t$ the specialized matrix is positive definite by the exterior basis. Adding two ordinary positive letters and shrinking them to zero fixes the sign of $F$, since the endpoint determinant is nonzero. Thus the specialized divisor cannot vanish identically.

For the determinant reduction one can diagonalize the pair of forms for $t>0$. The full product over all even active subsets is invariant under permutation of the mode labels, including exchanging each reciprocal pair. After removing the powers of $t$ it is a Laurent identity, valid also where the diagonalization itself may degenerate. The remaining factors are bounded at finite nonzero $t$. This justifies using the smaller determinants at complex arguments. Complementary minors for the full-column-rank up map $J$ give exactly the claimed kernel determinant. The support signs in a fixed row of $V$ are constant on the nonzero entries, which explains why the generator’s unsigned loop products compute the signed Gram matrix.

For order 12 the quadratic conjugation swaps the first and last parameters. For orders 13 and 14 the real cyclotomic basis is integral for the stated coefficients and the trace pairing in the draft is correct. In order 14 the lift of a real exponent to an odd exponent modulo 14 gives the indicated permutation. Normalization by half the Catalan number is used only when it is even. Simultaneously reversing all singles then gives an identical normalized determinant, so retaining one representative is legitimate. In the odd case all choices are required and used. The independent-inversion symmetry and the centered degree bound control the polynomial degree. The Hadamard bound at all unit labels and Cauchy’s estimate give sufficient CRT heights for every embedding. The extra interpolation point is a diagnostic.

I checked the C++ integer ranges, reciprocal reduction, Gaussian pivoting, mask traversal and Newton interpolation. Products of reduced residues are below $2^{60}$, so the reciprocal quotient underestimates by less than one before taking floors. The correction suffices. Successive moduli are distinct primes. The sign witnesses give exactly the full degree counts of simple interlacing positive roots of the real and imaginary components. Hence the argument increase along the imaginary axis exhausts the degree. Finally $\operatorname{Re}(2+t+t^{-1})\ge2$ for nonzero $t$ in the closed right half-plane. Pairing complex conjugates in a real polynomial with all nonzero roots strictly left yields positive factors of degrees one and two, and therefore no interior coefficient gap.

I rebuilt the three modular generators from source in a separate directory. The order-12 and order-13 streams matched the saved files byte for byte. The order-14 run was split into $m=1,\ldots,4$ and $m=5,6$ for comparison by prime and pattern. Both parts matched exactly, including all 78 large-block patterns.

My separate [audit.py](stanley-review/audit.py) reads the original modular streams and dyadic witnesses. It enumerates masks and derives the bounds again, checks each prime by trial division, inverts the embedding matrix by finite-field Gaussian elimination, and performs reverse-order CRT updates. It evaluates integer basis coordinates at each witness first, then bounds the resulting linear form using 600-bit dyadic intervals from the explicit minimal polynomials. No original Python verification code is imported. This separates witness validation from the common implementation used by the original order-13 and order-14 review scripts.

| Order | Polynomials | Sum of degrees | Strict sign pairs |
|---:|---:|---:|---:|
| 12 | 161 | 5,588 | 5,427 |
| 13 | 364 | 14,942 | 14,578 |
| 14 | 728 | 38,452 | 37,724 |
| Total | 1,253 | 58,982 | 57,729 |

All passed. I also reran the signed-minor checker through order seven, the Dyck formula through 150, the two-edge checks through eight, and all 132,634 support tests through degree 20. Modular rank observations are consistency checks. The upper rank bounds come from the proofs.

## Completing the root claim in smaller orders

The two- and four-label arguments handle $m\le2$ in all orders. For $7\le n\le11$ I checked every remaining pattern with $m\ge3$ independently of the earlier irreducibility archive. I used $u=(1+t)^2/(nt)$, $c_i=n\cot^2(\pi i/n)$ and the same reciprocal-sum equations. For a selected mode $1\le k<n/2$ the order of $w=e^{2\pi i k/n}$ is some $d>2$ dividing $n$. The product $d=\prod_{j=1}^{d-1}(1-w^j)$ contains two factors divisible by $1-w$. Thus $n(2+w+w^{-1})/(2-w-w^{-1})$ is integral. Conjugation permutes the indices by units modulo $n$, identifying signs.

Take the product over **all** $b=2^s$ choices of singles, and over the $o$ distinct digit patterns in the Galois orbit. When $n$ is even the additional unit label is used exactly for odd digit sum. The product is invariant under each reciprocal inversion and all Galois automorphisms, so it lies in $\mathbb Z[u]$. The aggregate shift of the centered exponents cancels on each double or across opposite choices for each single. Therefore the degree per pattern is at most $bB_m$, and the degree of the orbit product is at most $obB_m$. On $|u|=1$ the modulus of each label and its reciprocal is less than $3+n(n/\pi)^2<256$. Cauchy–Binet, Hadamard and the degree estimate bound the integer coefficients by $2^{ob(mC_m+8B_m)}$.

The separate C++ code uses primes $p\equiv1\pmod n$, explicitly tests the order of the generating root in the base field, and finds split quadratic roots by Tonelli–Shanks. It enumerates balanced parentheses, constructs subset-row supports, and accumulates the compressed matrix entrywise. It uses ordinary remainder operations and Lagrange interpolation per pattern, then multiplies the conjugate polynomials. The Python check independently enumerates the orbits, verifies the CRT bound, and finds and verifies strictly increasing dyadic signs. All results are exact.

| Order | Patterns with $m\ge3$ | Orbit products | Sum of degrees | Maximum degree |
|---:|---:|---:|---:|---:|
| 7 | 1 | 1 | 7 | 7 |
| 8 | 4 | 3 | 46 | 26 |
| 9 | 11 | 5 | 206 | 78 |
| 10 | 31 | 17 | 738 | 100 |
| 11 | 61 | 13 | 2,418 | 500 |

## Reproduction and safeguards

From the directory containing this report, use a C++17 compiler and Python 3.9 or later with assertions enabled. My run used Python 3.13.7.

```sh
cd stanley-review
clang++ -O3 -std=c++17 small.cpp -o small
./small > small.mod
python3 -B small.py < small.mod
python3 -B audit.py
```

The last command expects the three original pairs of modular streams and witness files one directory above. To regenerate those, use the commands in [the order-12 note](stanley-analytic-hurwitz.md) and [the extension](stanley-analytic-hurwitz-extension.md) on copies. Do not use Python optimization or compile with `NDEBUG`. The order-12 primary Python script prints a failure list and still writes the witness file, so a zero exit status alone is insufficient. Verify counts and run the complete checker. The saved single-prime ratio samples are useful diagnostics and play no role in the root proof. The older order-11 irreducibility certificates were outside this audit and are unnecessary for the hook conclusion.
