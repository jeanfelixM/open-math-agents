# Every hook coefficient of every determinant divisor at order twelve

For [Stanley’s refined meander matrix](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) on $C_{12}=208012$ matchings, let $F$ be any nonconstant rational divisor of the determinant, normalized to be monic in $p_1$, of weighted degree $d$. Then
$$
 h_F(t)=\sum_{k=0}^{d-1}[s_{(d-k,1^k)}]F\,t^k
$$
has every nonzero root in the **open left half-plane**. Its coefficients are nonnegative and are strictly positive from the least to the greatest nonzero exponent. This is a result at the original degree of each factor. No irreducible factorization at order twelve, or sign statement for arbitrary non-hook coefficients there, is required or established.

The proof combines the [all-order exterior description](../stanley-eight/all-order-hook.md) with a new smaller determinant and an exact half-plane check. Complex roots occur in other orders, so a real-rootedness requirement is stronger than needed.

## 1. Reduction to finite determinants

The one-ordinary, one-odd-letter substitution $p_j=1-(-t)^j$ sends $F$ to $(1+t)h_F(t)$ by one-letter branching and its dual. At positive real $t$ the specialized matrix is positive definite by the signed binary orientation minor, or by the exterior formula. To check the sign of a monic divisor, adjoin two ordinary positive letters and let them shrink to zero. With these letters present the two-row Gram map is injective, so while varying $t$ from zero the matrix stays positive definite. The ordinary specialization has positive sign by continuity from $M$ copies of $1/M$ as $M$ tends to infinity. Positive definiteness at the signed endpoint ensures a strictly positive limit.

Put $z=(1+t)^2/t$. The exterior description in the linked note, applied at $n=12$, gives the following test for a singularity away from $t=0,-1$. Take the eleven parameters consisting of
$$
 y_k,y_k^{-1}\quad(1\le k\le5),\qquad 1,\qquad
 y_k+y_k^{-1}=2+\cot^2(\pi k/12)z.
$$
Some even subset of size $2m\in\{2,4,6,8,10\}$ of these eleven labels must give a singular operator on the $(m-1)$-subsets of its labels. The operator adds one label and then removes a label with the indicated weight. To recall why this test is exhaustive, the matching vectors are a basis of the primitive middle exterior power on two copies of the zero-sum subspace. The complementary minor formula replaces the determinant by one on the space two degrees lower, given by contraction followed in matrix product order by exterior multiplication. In a simultaneous Darboux basis, each pair is empty, single or full. Fixing the singles leaves exactly this add-then-remove operator on the other pairs. The common nonzero multiplier $t^{-1}$ of all its parameters has been dropped here. This computation for positive $t$ continues algebraically, with all parameters locally bounded and nonzero at each finite $t\ne0$. All omitted determinant prefactors are nonzero constants and powers of $t$ and $1+t$.

Here is a smaller test for each such operator. On $2m$ labels write $J$ for the matrix of the unweighted up operator from $(m-1)$-subsets to $m$-subsets. Put $D_i=\operatorname{diag}(\prod_{j\in S} y_j)_{|S|=i}$, using $y_j$ for the chosen labels, including reciprocals. The add-then-remove operator is
$$
 D_{m-1}^{-1}J^T D_m J.
$$
The matrix $J$ has full column rank. Indeed the commutator of down and up on level $r$ is $(2m-2r)I$, by counting additions and deletions. The positive scalar at $r=m-1$ gives injectivity by taking inner products.

A basis of $\ker J^T$ is indexed by noncrossing perfect matchings $L$ on the $2m$ labels. A column $v_L$ supports exactly the subsets choosing one endpoint from each chord. Give the entry the sign $(-1)^{\#\text{selected odd endpoints}}$ on positions indexed from 0. For a fixed $(m-1)$-subset, the two completions cancel whenever there are any, since the endpoints of the missing chord have opposite parity. The lexicographically least supporting subsets are distinct, giving independence. The count equals
$$ C_m=\binom{2m}m-\binom{2m}{m-1}=\dim\ker J^T. $$
Write $V$ for the matrix of the columns. By the complementary minor identity, $J^T D_m J$ is singular precisely when $V^TD_m^{-1}V$ is singular. Complementing each $m$-subset multiplies all corresponding entries of $V$ by the constant $(-1)^m$. Thus
$$ V^T D_m^{-1}V=(\prod_j y_j)^{-1}V^T D_m V. $$
It suffices to check
$$ \Delta(y)=\det(V^TD_m V). $$
This uses determinants of sizes $1,2,5,14,42$ instead of matrices indexed by every matching of order twelve. An entry for $L,L'$ is a product over overlay loops of the sum of the two monomials selecting alternate endpoints on the loop, since the two occurrence signs cancel.

The polynomial $\Delta$ is symmetric in its $2m$ arguments. A permutation of labels preserves $\ker J^T$ and acts on it by a linear map of determinant $\pm1$, which leaves the compressed determinant unchanged. Every exponent in $\Delta$ is at most $C_m$, and complementing the selected subsets gives
$$
 \Delta(y^{-1})=(\prod_j y_j)^{-C_m}\Delta(y).
$$

## 2. Integer orbit polynomials and a certified height bound

Set $u=z/3$. The five equations now take the form $y_j+y_j^{-1}=2+c_j u$ for the algebraic integers
$$ c=(21+12\sqrt3,9,3,1,21-12\sqrt3). $$
Each choice is specified by five digits $a_i\in\{0,1,2\}$ counting how many elements of the $i$th reciprocal pair to take. Include the label 1 if and only if $k=\sum_i a_i$ is odd, and omit the all-zero pattern. Then $m=\lceil k/2\rceil$. Conjugation of $\sqrt3$ exchanges positions one and five, so keep $a_1\le a_5$, with $c_*=1+\mathbf1_{a_1\ne a_5}$ distinct conjugate patterns. There are exactly 161 representatives.

Let $s$ count the digits 1 and $C=C_m$. If $C$ is odd multiply $\Delta$ over all $2^s$ choices of the single labels. If $C$ is even use the normalized Laurent polynomial
$$ \Delta(y)\,(\prod_j y_j)^{-C/2} $$
instead. It is invariant under simultaneous inversion of every label, so with $s>0$ only one representative of each pair of globally opposite choices is needed. Write $b=2^{\max(0,s-\mathbf1_{C\text{ even}})}$ for the number of factors per pattern. Multiply also over the $c_*$ distinct conjugate patterns. The result $P_a(u)$ vanishes wherever any of its constituent determinants vanishes. No denominator introduced here can vanish at finite $u$ since a reciprocal pair has product 1.

The resulting Laurent polynomial is invariant under independent inversion of each $y_i$. It is therefore an integral polynomial in the sums $y_i+y_i^{-1}$, by the recurrence for $y_i^j+y_i^{-j}$. Substitution and conjugation give $P_a\in\mathbb Z[u]$. The degree bound is
$$ D=\frac{c_* b C k}{2}. $$
For a double label the maximum absolute Laurent exponent per determinant is $C$. For a single it is $C/2$ in the even normalized case. In the odd case half the choices use each direction, giving the same average bound.

On $|u|=1$ the absolute values of every label and its reciprocal are at most $3+|c_j|<45$. For example, a root of modulus at least one is bounded by the modulus of the sum plus one. Cauchy–Binet makes all coefficients of $\Delta$ nonnegative, with sum at most $2^{mC}$ by Hadamard’s determinant inequality at unit arguments. The Laurent product before substitution has nonnegative coefficients as well. The exponent bounds thus give
$$
 |P_a(u)|\le2^{mC b c_*}45^D\le2^{mC b c_*+6D}.
$$
By the Cauchy coefficient estimate the last bound holds for every integer coefficient.

## 3. Exact nonvanishing

For each representative the [C++ checker](stanley-analytic-hurwitz.cpp) works with primes $2^{29}<p<2^{30}$ congruent to 11 modulo 12. It checks primality by trial division and verifies all selected square roots. The coefficients $c_j$ split in the field. For $D+2$ distinct values of $u$ where every reciprocal quadratic splits, the checker computes the indicated determinants by Gaussian elimination and multiplies the normalized factors. It interpolates on $D+1$ points and checks the remaining point. The extra point is a diagnostic. The certified degree bound already suffices. Modular multiplication uses the high half of a 128-bit product with $\lfloor 2^{64}/p\rfloor$, which equals $\lfloor(2^{64}-1)/p\rfloor$ for these odd primes. This estimates the quotient from below with error less than one before taking floors, so a single corrective subtraction suffices. All field inputs and intermediate products are reduced modulo the current prime.

The [Python checker](stanley-analytic-hurwitz.py) reconstructs the integer coefficients by the Chinese remainder theorem with product of primes greater than twice the stated height bound. It divides by the positive content. For a polynomial $P$ of actual degree $d$ write
$$ P(i\sqrt x)=R(x)+i\sqrt x\,S(x) $$
with $R,S$ real integral polynomials. Both constant terms and the leading coefficient of $P$ are checked positive. For $j=1,\ldots,d-1$, the checker finds strictly increasing positive dyadic $x_j$ where the signs satisfy
$$ \operatorname{sgn}R(x_j)=(-1)^{\lfloor(j+1)/2\rfloor},\qquad
   \operatorname{sgn}S(x_j)=(-1)^{\lfloor j/2\rfloor}. $$
Each inequality is checked by exact integer evaluation. Starting at $x_0=0$, exactly one polynomial changes sign across each successive interval. There are $\lfloor d/2\rfloor$ sign changes for $R$ and $\lfloor(d-1)/2\rfloor$ for $S$. This exhausts their degrees. Their roots are simple, positive and strictly interlacing, starting with a root of $R$.

For completeness this is a direct half-plane certificate. As $y$ runs from zero to positive infinity, $P(iy)$ successively crosses the real and imaginary axes in increasing quadrant order and never hits zero. Its continuous argument tends to $d\pi/2$ by the positive leading coefficient. Conjugation gives total argument increase $d\pi$ from $-i\infty$ to $i\infty$. Closing the path by a large semicircle on the right contributes $-d\pi$ in the limit. The argument principle therefore gives no right-half-plane zeros, and the interlacing excludes imaginary-axis zeros.

| $m$ | Matrix size | Orbit polynomials | Sum of actual degrees | Largest actual degree |
|---:|---:|---:|---:|---:|
| 1 | 1 | 15 | 30 | 4 |
| 2 | 2 | 49 | 320 | 28 |
| 3 | 5 | 61 | 2930 | 200 |
| 4 | 14 | 31 | 1850 | 172 |
| 5 | 42 | 5 | 458 | 152 |

All 161 polynomials pass. If $t\ne0$ and $\operatorname{Re}t\ge0$, then
$$ \operatorname{Re}u=\frac13\big(2+\operatorname{Re}t+\operatorname{Re}t/|t|^2\big)\ge2/3. $$
Hence the original specialized determinant has no such root. Every specialized divisor inherits this property. A real polynomial positive on the positive axis with nonzero roots strictly in the left half-plane is a positive constant times a power of $t$, positive-coefficient linear factors, and positive-coefficient quadratic factors obtained by pairing nonreal conjugate roots. All coefficients between its first and last nonzero exponents are strictly positive. This proves the claimed hook result.

## Reproduction

Run in this directory with a C++17 compiler supporting a 128-bit integer type, and ordinary Python 3. No external libraries or precomputed coefficient data are required. The Python run regenerates the [dyadic sign witnesses](stanley-analytic-hurwitz.json).

```sh
clang++ -O3 -std=c++17 stanley-analytic-hurwitz.cpp -o stanley-analytic-hurwitz
./stanley-analytic-hurwitz > stanley-analytic-hurwitz.mod
python3 -B stanley-analytic-hurwitz.py
```

The [second checker](stanley-analytic-hurwitz-review.py) rereads the modular coefficient file and the dyadic witnesses. It recomputes the signed tests with the opposite Chinese remainder update and separately compares all 161 orbit ratios at $u=4$ modulo 10009 and $u=5$ modulo 12011. It uses the original add-then-remove operators of sizes up to 210, without the smaller matching basis. The complementary determinant computation gives the same ratio to the all-ones value. Indeed, the exponent of $\prod_j y_j$ from $\det D_m/\det D_{m-1}$ is $\binom{2m-1}{m-1}-\binom{2m-1}{m-2}=C_m$, exactly canceling the reciprocal Gram factor. Squaring both ratios allows the test to enumerate all choices even when the main calculation used one from each complementary pair. Both samples and all exact sign tests pass. Run `python3 -B stanley-analytic-hurwitz-review.py` after the main checker.
