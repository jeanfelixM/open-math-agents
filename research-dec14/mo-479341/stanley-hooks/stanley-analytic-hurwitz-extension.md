# Hook coefficients at orders thirteen and fourteen

Every monic rational divisor of the refined meander determinant has nonnegative hook coefficients at its original degree in orders thirteen and fourteen. The two matrices have 742,900 and 2,674,440 rows respectively. As in the [order-twelve proof](stanley-analytic-hurwitz.md), the nonzero roots of the hook polynomial lie strictly in the open left half-plane and the positive coefficients form a single interval. The computation here uses the same smaller primitive determinant, with a tighter degree bound and exact arithmetic in the real cyclotomic field. A full Schur-positivity theorem for the rational factors remains open.

## A sharper general bound for this calculation

Take the primitive determinant $\Delta$ on $2m$ labels from the order-twelve proof. Its monomials have nonnegative coefficients by Cauchy–Binet. More precisely, for a monomial $\prod_i y_i^{\alpha_i}$ with nonzero coefficient, there is a basis of $C_m$ rows of $V$ labeled by $m$-subsets $S$, with $\alpha_i$ the number of these subsets containing $i$. For a subset $A$ of the $2m$ labels, the total row weight with weights $2|S\cap A|-|A|$ is
$$
 \sum_{i\in A}(\alpha_i-C_m/2)-\sum_{i\notin A}(\alpha_i-C_m/2).
$$
Indeed $\sum_i\alpha_i=m C_m$. Choosing $A$ to be the coordinates with positive centered exponent shows that the largest absolute centered exponent sum is bounded by the maximum basis weight over these choices of $A$.

Because the column span of $V$ is the kernel of the unweighted down map, relabeling preserves it. Hence a permutation of the subset labels preserves row independence, and the maximum depends only on $|A|$. Complementing every $S$ preserves row independence as well. This allows $0\le |A|\le m$. The maximum weight of a basis is given by scanning rows in descending weight, keeping each row independent of the earlier chosen ones. At each weight threshold this attains exactly the rank of the rows at or above the threshold, which proves optimality. The checker uses rational elimination by cross multiplication and removal of the greatest common divisor.

| $m$ | Maximal weights in order $|A|=0,\ldots,m$ | $B_m$, the maximum |
|---:|:---|---:|
| 1 | 0, 1 | 1 |
| 2 | 0, 2, 2 | 2 |
| 3 | 0, 5, 6, 7 | 7 |
| 4 | 0, 14, 18, 22, 22 | 22 |
| 5 | 0, 42, 56, 70, 74, 78 | 78 |
| 6 | 0, 132, 180, 228, 248, 268, 268 | 268 |

The order-twelve reciprocal-pair construction uses a product over $b$ branches, where $s$ is the number of singles and $b=2^{\max(0,s-\mathbf1_{C_m\text{ even}})}$. For $C_m$ even the determinant on each branch is centered by multiplying by $(\prod_i y_i)^{-C_m/2}$. For $C_m$ odd the omitted centering cancels between complementary assignments, or directly between the two labels in each double pair when there are no singles. Thus every Laurent exponent vector of the branch product has absolute exponent sum at most $b B_m$: replacing two independent labels by reciprocal labels or setting a label to one only decreases the bound. The product is invariant under each inversion. It consequently becomes a polynomial of degree at most $D=b B_m$ in $u$ on replacing $y_i+y_i^{-1}$ by $2+c_i u$.

## Exact coefficients in a real cyclotomic field

For order $n=13$ put $q=13$, $K=(q-1)/2=6$, $u=(1+t)^2/(qt)$ and $c_i=q\cot^2(\pi i/n)$ for $1\le i\le6$. Use the six reciprocal pairs and only patterns with positive even total digit count. Thus there are 364 patterns. The coefficients of the branch product for each pattern lie in the real cyclotomic field with basis
$$
 X_j=\zeta^j+\zeta^{-j},\qquad 1\le j\le K,\qquad
 \zeta=e^{2\pi i/q}.
$$
Indeed $c_i=q(2+X_i)/(2-X_i)$, and each is an algebraic integer in $\mathbb Z[\zeta]$. To verify integrality, for a primitive $q$-th root $w$ use
$$
 q=\prod_{j=1}^{q-1}(1-w^j).
$$
Two factors already give divisibility by $(1-w)^2$, while $2-w-w^{-1}=-(1-w)^2/w$. All real elements in $\mathbb Z[\zeta]$ have integral coefficients in the displayed basis. For a direct proof use the integral basis $\zeta^1,\ldots,\zeta^{q-1}$ of this ring as an additive group, obtained from the usual cyclotomic relation. Complex conjugation pairs these basis elements.

For every embedding, the absolute value of each label and its reciprocal is less than $256$ on $|u|=1$. Indeed the parameters $c_i$ are permuted by embeddings, and $3+q(n/\pi)^2<256$ bounds all the root moduli using $\cot x\le1/x$ for $0<x<\pi/2$. The same nonnegative coefficient and Hadamard argument as at order twelve therefore bounds each polynomial coefficient $a$ in every embedding by $2^{m C_m b+8D}$.

If $a=\sum b_jX_j$, then
$$
 b_i=\frac{\operatorname{Tr}(a(X_i-2))}{q}.
$$
In fact $\operatorname{Tr}(X_j)=-1$ and $\operatorname{Tr}(X_iX_j)=q\mathbf1_{i=j}-2$ by the geometric series. It follows that $|b_i|\le2^{m C_m b+8D+1}$, since $4K/q<2$.

## The exact test

The [C++ checker](stanley-analytic-thirteen.cpp) works with distinct primes $2^{29}<p<2^{30}$ congruent to $-1$ modulo $4q$. In $\mathbb F_p[i]$ with $i^2=-1$ it obtains a nonidentity $q$-th root of unity by raising $a+i$ to $(p^2-1)/q$ and testing. Every $X_j$ then lies in $\mathbb F_p$ since the Frobenius automorphism inverts $\zeta$. It evaluates on $D+2$ points where the six reciprocal quadratics split, interpolates from the first $D+1$, and checks the final point. The modular determinant and multiplication conventions are the same as in the order-twelve proof. Every choice of the singles is included up to the exact reciprocal normalization.

The [Python checker](stanley-analytic-thirteen.py) computes the displayed trace formula in each finite field, obtaining all conjugates from the permuted patterns. The action with exponent $v$ sends pair index $j$ to $\min(r,q-r)$ for $r=jv\bmod q$. It reconstructs the $b_i$ by Chinese remaindering with a product exceeding twice their certified bound and divides by a common positive integer content. No numerical sign decision enters the proof. To test the signs from the order-twelve argument at dyadic points, enclose the decreasing list $X_1,\ldots,X_K$ by rational bisection. They are precisely the $K$ distinct real roots of the degree-$K$ polynomial
$$
 1+\sum_{j=1}^K T_j(X),\qquad T_0=2,\quad T_1=X,\quad T_j=XT_{j-1}-T_{j-2}.
$$
The checker verifies disjoint isolation intervals with opposite signs at their ends. It propagates the intervals through integer linear combinations, then evaluates the required real and imaginary parts with coefficients rounded outwards. A sign succeeds only if the resulting lower bound after multiplying by the requested sign is strictly positive. Consequently each saved witness proves the strict interlacing in the [half-plane argument](stanley-analytic-hurwitz.md), excluding every zero with $\operatorname{Re}u\ge0$.

| $m$ | Matrix size | Polynomials | Sum of actual degrees | Largest actual degree |
|---:|---:|---:|---:|---:|
| 1 | 1 | 21 | 36 | 2 |
| 2 | 2 | 90 | 480 | 14 |
| 3 | 5 | 141 | 5860 | 380 |
| 4 | 14 | 90 | 5550 | 172 |
| 5 | 42 | 21 | 2748 | 152 |
| 6 | 132 | 1 | 268 | 268 |

All 364 polynomials pass. The [separate comparison](stanley-analytic-thirteen-review.py) checks the [dyadic witness file](stanley-analytic-thirteen.json) and compares all 364 normalized values with the original add/remove operators at $u=22$ modulo $20021$. This uses a split prime where the roots of unity are already in the base field, unlike the interpolation primes. All ratios agree. The comparison includes a matrix of dimension $\binom{12}{5}=792$.

Reproduce with a C++17 compiler and standard Python, keeping the [order-twelve review](stanley-analytic-hurwitz-review.py) alongside the new files.

```sh
clang++ -O3 -std=c++17 stanley-analytic-thirteen.cpp -o stanley-analytic-thirteen
./stanley-analytic-thirteen > stanley-analytic-thirteen.mod
python3 -B stanley-analytic-thirteen.py
python3 -B stanley-analytic-thirteen-review.py
```

## The order-fourteen test

The same argument applies for $n=14$ using $q=7$ and $K=3$. The twelve nontrivial labels come in six reciprocal pairs and there is one more label equal to 1 from the Fourier mode $-1$. Use every nonzero digit pattern and include this last label exactly when the total digit count is odd. There are $3^6-1=728$ choices. Only the six indices and their algebraic embeddings need to be updated.

Set $Z_i=2\cos(2\pi i/14)$. In the order of the mode indices $1,\ldots,6$, these are
$$
 (-X_3,X_1,-X_2,X_2,-X_1,X_3),\qquad X_j=2\cos(2\pi j/7).
$$
Use $c_i=7(2+Z_i)/(2-Z_i)$ and $u=(1+t)^2/(7t)$. For the even mode indices the earlier divisibility proof applies directly. For the odd indices the denominator $2+X_j=(1+\zeta^j)(1+\zeta^{-j})$ is a unit since $\prod_{j=1}^6(1+\zeta^j)=1$, obtained by evaluating the seventh cyclotomic polynomial at $-1$. Every coefficient is therefore integral in the same real basis. The size bound remains valid since $3+7(14/\pi)^2<256$. To permute the six digits by the embedding with exponent $v$ modulo 7, choose the odd representative up to sign, namely $v$ if odd and $7-v$ otherwise. Multiply the mode index by this representative, reduce modulo 14, and identify opposite signs. This gives exactly the induced action on the six displayed $Z_i$.

| $m$ | Matrix size | Polynomials | Sum of actual degrees | Largest actual degree |
|---:|---:|---:|---:|---:|
| 1 | 1 | 27 | 42 | 2 |
| 2 | 2 | 140 | 680 | 14 |
| 3 | 5 | 267 | 10780 | 380 |
| 4 | 14 | 216 | 14046 | 336 |
| 5 | 42 | 71 | 11028 | 300 |
| 6 | 132 | 7 | 1876 | 268 |

The [modular generator](stanley-analytic-fourteen.cpp) and [integer reconstruction and strict sign test](stanley-analytic-fourteen.py) certify all 728 cases. The [operator comparison](stanley-analytic-fourteen-review.py) verifies the [dyadic witnesses](stanley-analytic-fourteen.json) and checks every normalized value by the add/remove operators at $u=5$ modulo 20021. All agree. The comparison can regenerate its [operator ratios](stanley-analytic-fourteen-review.json) or read them with the optional flag `--reuse`. Neither the ratios nor their numerical sample are used to prove the half-plane inequalities.

```sh
clang++ -O3 -std=c++17 stanley-analytic-fourteen.cpp -o stanley-analytic-fourteen
./stanley-analytic-fourteen > stanley-analytic-fourteen.mod
python3 -B stanley-analytic-fourteen.py
python3 -B stanley-analytic-fourteen-review.py
```
