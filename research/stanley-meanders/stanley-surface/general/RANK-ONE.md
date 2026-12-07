# A rank-one section that detects absolute irreducibility

For every order from five through eleven, the trivial dihedral block of the full refined meander matrix has absolutely irreducible determinant over the complex power sums. At order eleven the space has dimension 1,473 on 58,786 noncrossing matchings, giving a Schur-positive factor of weighted degree 16,203. The following uniform test uses one Krylov determinant, and applies even when a plane section has singularities. The assertion that its test always succeeds remains open.

## A true power-sum section

Fix $n\ge5$. Let $B_j$ indicate that the overlay half-length partition contains $j$ for $n/2<j\le n$, and let $A=B_n$. On the subspace $V$ of invariants of the physical dihedral group, let $d=\dim V$. Use indicator functions of matching orbits as basis. Let $G$ be the diagonal matrix of orbit sizes and $e$ the all-ones $d$-vector. These orbit coordinates represent the restriction of the full all-ones matrix by $ee^TG$; every $B_j$ is self-adjoint for the form $G$. Choose scalars $c_j$ and put $N=\sum_{n/2<j<n}c_j B_j$. Set $p_i=1$ for $i\le n/2$, $p_j=1+vc_j$ for $n/2<j<n$, and $p_n=1+u$. No partition of $n$ contains two parts larger than $n/2$, so the restricted matrix is exactly
$$ee^T G + uA + vN.$$
In particular $B_{n-2}$ here includes both shapes $(n-2,2)$ and $(n-2,1,1)$ when $n\ge5$. This section uses the complete indicator of a long cycle.

**Criterion.** Suppose $A$ is invertible and $a=A^{-1}e$ is a cyclic vector for $K=A^{-1}N$. Then the full multivariate determinant on $V$ is absolutely irreducible. The finite computations below themselves certify invertibility of $A$ in their orders.

To prove it set $b^T=e^TG$ and $H_0=GA$. Then $H_0$ is symmetric and invertible, $H_0K=K^TH_0$, and $b^T=a^TH_0$. With $U=[a,Ka,\ldots,K^{d-1}a]$, the Hankel matrix $(b^TK^{i+j}a)_{0\le i,j<d}=U^TH_0U$ is invertible. Therefore
$$b^T(xI-K)^{-1}a=\frac{b^T\operatorname{adj}(xI-K)a}{\det(xI-K)}$$
is in lowest terms over $\mathbb C$. Indeed its Laurent coefficients at infinity are $b^TK^m a$ for $m\ge0$. If its reduced denominator had degree $s<d$, this strictly proper rational function would give a linear recurrence of order $s$ for these coefficients starting at index zero. The first $d$ Hankel columns would be dependent.

Homogenize the rank-one section in $[u:v:t]$. Its determinant divided by $\det A$ is $P(u,v)+tQ(u,v)$, where $P=\det(uI+vK)$ and $Q=b^T\operatorname{adj}(uI+vK)a$. The preceding reduced-fraction identity at $v=-1$ shows $P,Q$ have no common homogeneous divisor outside $v$. Since $P(u,0)=u^d$, $v$ is not a divisor either. For $d\ge2$ cyclicity ensures $Q\ne0$. Thus $P+tQ$ is primitive, linear in $t$, and irreducible over $\mathbb C[u,v,t]$ by Gauss’s lemma. Dehomogenizing at $t=1$ preserves irreducibility since the result has total degree $d$ and its homogenization is the stated form. In the full power-sum determinant, its leading coefficient in $p_n$ is the constant $\det A$. Any nonconstant factor would have positive $p_n$-degree with constant leading coefficient, and a factorization would survive the substitution as one with positive $u$-degrees. This proves the criterion.

The certified projective plane section is rational. Indeed the parametrization $[a:b]\mapsto[aQ(a,b):bQ(a,b):-P(a,b)]$ has no base point, and projection to $[u:v]$ is its inverse away from $[0:0:1]$. Moreover every point with $(u,v)\ne(0,0)$ is smooth because its $t$ derivative is $Q(u,v)$ and $P,Q$ have no common projective binary root. For $d\ge3$, the unique singularity of this section is consequently $[0:0:1]$, of multiplicity $d-1$. This section illustrates why geometric irreducibility can survive a point of very high multiplicity. It is a different section from the three-shape surface in the question.

The block determinant is monic in $p_1$ and has weighted degree $nd$ because the coefficient of $p_1^n$ in the matrix is the identity. Its coefficients are Schur positive by sector compression of the character Gram matrices and Cauchy–Binet, as in the [order-eight proof and earlier desk credits](../../stanley-eight/FACTORS.md). Adding a characteristic variable gives coefficientwise Schur positivity and the analogous irreducibility statement, since any monic factorization in $p_1$ survives setting the characteristic variable to zero. This argument does not assert uniqueness of this factor among all blocks at order eleven.

## Finite certificates

Use $c_j=(n-j)^2+(n-j)+1$ and reduce at the prime 65537. In order $n$, each line below records $n$, the Catalan matching count, $d$, $\det A$, and $\det U$ modulo that prime. The order of the orbit representatives and hence the sign of the latter determinant is fixed by the checker.

```
5 42 6 48 17510
6 132 12 64769 64936
7 429 27 27775 40895
8 1430 65 57316 25230
9 4862 175 30279 31668
10 16796 490 56809 53177
11 58786 1473 29925 14572
```

Run `python -B rank_one.py` in this directory with NumPy, SymPy, python-flint, and a C++14 compiler. Matching enumeration uses the earlier order-eight code. The C++ row scan enumerates the cycles of each relative permutation until it discovers a part larger than half the order. The Python check computes the direct relative partitions of four entire orbit-representative rows independently, and checks weighted transpose symmetry for all entries. Each 64-bit Krylov multiplication has entries of magnitude at most $d\,(65536)^2<2^{63}$. Nonzero reduction of the two determinants proves their nonvanishing over $\mathbb Q$ and $\mathbb C$.

The rank-one criterion targets the trivial sector. At the sign alphabet the analogous rank-one piece lies in the sector of the matching sign vector. For even orders, multiplication of power sums by $(-1)^{j-1}$ interchanges the trivial block with the signed $(-,-)$ block, hence also transfers absolute irreducibility to the latter. For odd orders the sign vector lies in the trivial sector again. Other dihedral sectors have a zero matrix at both base points; the rank-one proof supplies no conclusion for them.

A second implementation at order eleven uses stack enumeration of balanced words, explicitly forms every dihedral image of its partner lists, and traces alternating upper and lower arches to count every overlay component. It then checks a different criterion at the prime 1009. The two monic polynomials $\det(xI-A^{-1}N)$ and $\det(xI-A^{-1}(N+ee^TG))$ have coprime reductions. Their difference is the signed rank-one adjugate numerator, so this also certifies coprimality in the criterion directly. The dimension is 1,473, the reduced determinant of $A$ is 363, the two constant terms are 247 and 865, and the gcd has degree zero. Run `python -B review_invariant.py 11`, which compiles its independent C++14 enumerator. This is exact computational and algebraic verification, with no proof-assistant run.
