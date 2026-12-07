# A vanishing band and a nonnegative layer at the original degree

Let $F$ be a nonconstant rational factor of the order-$n$ full power-sum meander determinant, $n\ge2$, normalized to be monic in $p_1$, and write $d=\deg F$ for its weighted degree. The connected-meander matrix is invertible, so $d=nk$ for the positive integer $k=\deg_{p_n}F$. Then at the **original degree**, without multiplying by $p_1$, one has
$$
 [s_\lambda]F=0\quad (d-\lambda_1<k-1),\qquad
 [s_\lambda]F=c_F f^{(\lambda_2,\lambda_3,\ldots)}
       \quad(d-\lambda_1=k-1)
$$
with $c_F\ge0$ independent of $\lambda$. Here $f^\nu$ counts standard Young tableaux of shape $\nu$, including $f^\varnothing=1$. The same statement holds near the first column by applying it to $\omega F$. The row and column constants may differ.

Moreover, among the monic irreducible factors, **all except possibly a single factor of multiplicity one** satisfy the stronger assertions with $k$ in place of $k-1$. There is an analogous refinement at the column edge, possibly with a different exception. The statement concerns the actual Schur coefficients in the indicated layers, including partitions with arbitrarily many rows and columns. [Nonsingularity source, Di Francesco, Golinelli and Guitter, §5.3](https://arxiv.org/pdf/hep-th/9602025#page=22) · [Earlier degree and ordinary two-letter results](../stanley-structure/STRUCTURE.md)

## Order of vanishing at the one-letter alphabet

Put $C=C_n$. Regarding $H$ as a polynomial in $p_n$, its leading coefficient matrix is the nonsingular connected-meander matrix. Thus $\det H$ has $p_n$-degree $C$ and constant nonzero leading coefficient. All factors have the same constant-leading property. A nonconstant factor has positive $p_n$-degree, and its pure leading term in $p_n$ shows $d=nk$ by weighted homogeneity. At $p_j=1$ for every $j$ the full matrix is the all-ones matrix of rank one. Translating $p_j=1+x_j$, its determinant has total vanishing order at least $C-1$: by multilinearity in columns, a term using more than one constant column vanishes.

For each irreducible factor $F_i$, let $h_i$ be its total order at this point and $k_i$ its $p_n$-degree. Because its leading $p_n$-coefficient is constant nonzero, the translated polynomial contains a pure $x_n^{k_i}$ term with nonzero coefficient, and $h_i\le k_i$. Orders and degrees add under multiplication, counting multiplicities $e_i$. It follows that
$$
 0\le \sum_i e_i(k_i-h_i)\le C-(C-1)=1.
$$
This proves $h_i\ge k_i-1$ and the exception statement. The same lower bound holds for every nonconstant divisor by taking the sum over its irreducible factors with multiplicities.

## Converting the order to individual Schur coefficients

Suppose $h$ is the total vanishing order of $F$ at $p_j=1$. Substitute the alphabet consisting of the ordinary letter $1$ together with the independent alphabet $sY$, thus $p_j=1+s^j p_j(Y)$. The coefficients in $s$ of degrees below $h$ vanish; the coefficient at degree $h$ is $c\,p_1(Y)^h$, since the only Taylor monomial of weight $h$ and total degree at least $h$ is $x_1^h$. This coefficient is allowed to be zero. Taking $Y$ to be the single letter 1 shows $c\ge0$: the monic factor $F(1,s)$ is strictly positive for $s>0$ by the ordinary two-letter sign argument in the linked proof. In particular its limit after dividing by $s^h$ is nonnegative.

The single-letter Schur branching rule gives
$$
 s_\lambda[1+sY]=\sum_{\lambda_1\ge\mu_1\ge\lambda_2\ge\mu_2\ge\cdots}s^{|\mu|}s_\mu(Y).
$$
The unique smallest $\mu$ in this sum is the tail $(\lambda_2,\lambda_3,\ldots)$ of size $d-\lambda_1$. For fixed $d$ different $\lambda$ have different tails. At each size below $h$, induction on that size and linear independence of the $s_\mu$ therefore force all these layer coefficients to vanish. At size $h$ there are no contributions from smaller tails, so the coefficients of $F$ there are exactly the corresponding Schur coefficients of $c\,p_1(Y)^h$. Repeatedly adding one box gives $[s_\mu]p_1^h=f^\mu$, which proves the assertions (with $c_F=0$ on any layer strictly below $h$). Finally $\omega H=DHD$, $D_{u,u}=\operatorname{sgn}\sigma_u$, because the relative permutation has sign $(-1)^{n-\ell(\mu)}$. Thus $\omega F$ is a monic full-determinant divisor of the same $p_n$-degree and its first-row statements give the column statements.
