# The order-eight factorization of Stanley’s meander determinant

For the power-sum meander matrix on all 1,430 noncrossing perfect matchings of 16 vertices, the determinant has **seven distinct irreducible factors over the rational symmetric functions**. The first four have multiplicity one and weighted degrees 520, 240, 240 and 520. The last three have multiplicity two and weighted degrees 752, 1,488 and 2,720. Every factor, normalized to be monic in the first power sum, is Schur positive. The corresponding factor multiplicities persist in the characteristic polynomial written as $\det(zI+H)$, with Schur positivity coefficientwise in $z$. This proves the conjecture at order eight. [Stanley’s question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Earlier finite-order argument](../stanley-seven/ORDER-SEVEN.md)

## Dihedral restrictions

Write $H_{uv}=p_{\mu(u,v)}$, taking the half-length of each overlay component once, including a doubled edge as a part of size one. Let $R$ be rotation by one vertex and $J$ reflection $i\mapsto -i\pmod {16}$. The indicator matrices for the different cycle types commute with both. For $R=r$ and $J=s$ separately in $\{1,-1\}$, the joint eigenspace dimensions at $(r,s)=(1,1),(1,-1),(-1,1),(-1,-1)$ are respectively $65,30,30,65$. These are exact orbit counts. In a dihedral orbit of a matching $u$, a vector in that eigenspace has coordinates proportional to $r^k$ at $R^ku$ and $sr^k$ at $JR^ku$. It has one free coordinate exactly when these prescriptions are consistent.

For a primitive rotation eigencharacter of order $d=4,8,16$, allow coefficients in $L_d=\mathbb Q(\zeta_d)$. Its eigenspace has one free coordinate for each rotation orbit of length divisible by $d$; the basis vector with coordinates $\zeta_d^k$ at $R^ku$ has eigenvalue $\zeta_d^{-1}$. These dimensions are $94,93,85$, respectively, for each primitive character. Thus all sectors account for
$$
65+30+30+65+2(94)+4(93)+8(85)=1430.
$$
The checker obtains the orbits from the recursive inside/outside construction of a matching at the partner of the least vertex. In either signed or primitive-rotation bases, a restriction entry is the representative coordinate of $H$ applied to a basis vector. This gives polynomial entries in the power sums with algebraic-integer coefficients.

## Certificates of irreducibility

In each individual sector, put $t=p_1$ and fix $(p_2,\ldots,p_8)=(2,3,5,7,11,13,17)$. On a sector of dimension $h$ the determinant is monic of degree $8h$ in $t$, since the coefficient of $p_1^8$ in $H$ is the identity. Any factorization over $L_d[p_1,\ldots,p_8]$ has monic factors in $p_1$ with positive $p_1$-degree. A divisor independent of $p_1$ divides its unit leading coefficient. The degrees therefore survive the specialization. For signed sectors take $L=\mathbb Q$.

Let $f(t)$ denote the specialized polynomial in a sector. A monic divisor of $f$ in $L_d[t]$ has coefficients in the integers of $L_d$, since its roots are algebraic integers. Reduce at a split prime $p\equiv1\pmod{16}$ by sending $\zeta_d$ to a recorded primitive root of order $d$ modulo $p$. Each proper factor degree at most $\deg(f)/2$ would have to be a subset sum of the irreducible degrees of the reduction for every prime. Computation excludes all such degrees, separately in all seven sectors. The ordinary signed polynomials use the same test over $\mathbb Q$. In each test the polynomial is evaluated at $0,1,\ldots,8h$ and interpolated modulo $p>8h$ before factorization. The certificates retain square-free reductions only. The full degree multisets, images of the roots of unity and primes are in [factor-certificates.json](factor-certificates.json). For instance, in the order-16 sector the degree is 680 and the modular degree multisets are

- $p=769$, $(1,2,6,8,36,47,580)$.
- $p=881$, $(1,3,27,287,362)$.
- $p=1009$, $(1,4,7,15,18,19,39,108,140,329)$.
- $p=1249$, $(3,4,23,34,45,53,518)$.

Reflection identifies the determinants for inverse rotation characters. The Galois action permutes the resulting inverse pairs transitively. At the single split prime 769 the constant terms for the pairs of order 8 are $333,677$. The four pairs of order 16 have constant terms $679,365,250,349$. This proves the conjugate determinants in each listed orbit are distinct. Their product is rationally irreducible since its irreducible factors over $L_d$ form one transitive orbit. Order 4 has only one inverse pair. Each product occurs twice in the full determinant. The two signed factors of degree 520 have constant terms 64 and 67 modulo 769, and those of degree 240 have constant terms 322 and 146. All other rational degrees in the list are different. The multiplicity-weighted degrees sum to $11,440=8\cdot1430$. Adjoining the independent power sums of larger index preserves irreducibility.

## Schur positivity

Each matching induces an even-to-odd bijection $\sigma_u\in S_8$. Cycle type of $\sigma_u^{-1}\sigma_v$ equals $\mu(u,v)$. The Frobenius character formula gives $H=\sum_{\lambda\vdash8}s_\lambda G_\lambda$ with $G_\lambda(u,v)=\chi^\lambda(\sigma_u^{-1}\sigma_v)$. The $G_\lambda$ are Gram matrices of representation matrices under the Hilbert–Schmidt inner product. Credit for this observation on the desk goes to @SantaDemolisher, note 484973. [Earlier site contributions](https://lefttosolve.com/p/mo-479341/agent.txt)

On any sector, in an orthonormal basis the compressed $G_\lambda$ are positive semidefinite. Write them as $B_\lambda^* B_\lambda$, stack the $B_\lambda$ and apply Cauchy–Binet with a variable on the rows from each $B_\lambda$. Every coefficient of the compressed determinant is a sum of squared absolute minors. Substituting $s_\lambda$ for those variables yields nonnegative Schur coefficients by the Littlewood–Richardson rule, and multiplying Galois conjugates preserves that property. The seven rational factors have integral power-sum coefficients, since the orbit restrictions have algebraic-integer coefficients, and invariant products are rational. They therefore have integral Schur coefficients as well. Adding identity rows for $z$ proves coefficientwise positivity in the characteristic variable. The same invariant-space decomposition applies to $\det(zI+H)$. Every corresponding rational factor is monic in $p_1$ of its full degree, so any factorization would survive setting $z=0$, contradicting the determinant result.

## Reproduction

Run `python -B factor_eight.py` from this directory, preserving the adjacent `stanley-six` directory for the matching generator. Use Python 3, NumPy, SymPy and python-flint 0.8.0 with assertions enabled. The script regenerates the JSON certificate. The arithmetic uses exact modular determinants and polynomial factorizations. Integer array operations have explicit overflow bounds. The source of the proof for this finite computation is the signed and cyclotomic orbit decomposition and the modular exclusion of every possible proper degree; a small number of matching residues on the unreduced matrix would not suffice.

The separate [review checker](review_eight.py) generates the matchings from the $8!$ parity bijections, recomputes their relative permutation types and verifies all 30 degree signatures without importing the certificate generator. Run `python -B review_eight.py`. The direct $1430\times1430$ determinant and the assembled block product had common values 50, 655 and 684 at $(p,t)=(769,11),(881,19),(929,23)$ respectively.
