# Exact shape support and hook polynomials on the exposed layers

Use [the mixed-prefix theorem](stanley-analytic.md) with $n<4\cdot2^l-2$. Let $G$ be the residual symmetric function on the lexicographically greatest prefix of any monic determinant divisor for any fixed word of $l$ row and column deletions. The theorem gives more than nonnegativity. There are integers $a,r\ge0$, a positive real scalar $c$ and real numbers $0\le q_i\le1$ such that
$$
 G=c\,p_1^a\prod_{i=1}^{r}\big(q_i s_2+(1-q_i)s_{11}\big).                     \tag{1}
$$
Indeed, the only nonconstant block determinants of the leading product involve a single $s_1$ or the two variables $s_2,s_{11}$. Normalize the sum of the two coefficient matrices of each binary pencil to the identity by congruence, then diagonalize. This gives linear factors of the displayed form. A factor with $q_i=1/2$ splits as $p_1^2/2$. Every other such factor is irreducible over the real power-sum ring, since up to scaling it equals $p_1^2+(2q_i-1)p_2$. Unique factorization and the sign of the leading coefficient prove (1).

## The hook string inside the layer

If $a+2r>0$, then
$$
 \sum_{j=0}^{a+2r-1} [s_{(a+2r-j,1^j)}]G\ t^j
 =c(1+t)^{a+r-1}\prod_{i=1}^r(q_i+(1-q_i)t).
$$
This follows by substituting $p_j=1-(-t)^j$ and dividing by $1+t$. Thus the hook polynomial inside every such layer is real-rooted with roots at most zero. Its nonzero coefficients have no internal gap, and are log-concave by Newton’s inequalities. These hook shapes are those of the **remaining** diagram after the fixed deletions.

## Which shapes occur?

Let $j_{\min}$ be the number of $q_i=1$ and $j_{\max}$ the number of $q_i>0$. A partition $\lambda$ of $a+2r$ has strictly positive Schur coefficient in $G$ exactly when some integer $j_{\min}\le j\le j_{\max}$, with $k=r-j$, satisfies all three inequalities
$$
 \sum_{i\le j}\lambda_i\ge2j,\qquad
 \sum_i\min(k,\lambda_i)\ge2k,\qquad
 \sum_{i>j}(\lambda_i-k)_+\le a.                             \tag{2}
$$
Only the endpoints and the counts in (1) are needed to determine this support.

Expand the product in (1). The terms with positive scalar are exactly $p_1^a h_2^j e_2^k$ for the stated range of $j$. By Pieri, one must form a diagram $\mu$ of size $2j$ by $j$ horizontal two-strips, enlarge it to $\eta$ by $k$ vertical two-strips, then add $a$ single boxes to get $\lambda$. One can take precisely the $\mu$ of length at most $j$. For $\eta/\mu$ of size $2k$ the vertical two-strip stage is possible exactly when $\eta_i-\mu_i\le k$ for all $i$.

Here is a justification of both balanced strip assertions. A skew diagram of size $2h$ can be formed by $h$ horizontal two-strips exactly when every column has at most $h$ boxes. Necessity follows immediately. For sufficiency, filling by depth from the top of each skew column gives a semistandard tableau with alphabet $1,\ldots,h$. The entries increase strictly down each column and weakly across each row because the removed column lengths decrease. The skew Schur function therefore has some ordinary Schur term of length at most $h$ by Littlewood–Richardson and specialization at $h$ unit letters. Every partition of $2h$ of length at most $h$ dominates $(2^h)$ by taking averages of initial segments. The Kostka criterion now gives positive weight $(2^h)$, hence a filling by $h$ horizontal two-strips. The empty case is immediate. Apply this to the straight shape $\mu$ and the transposed skew shape $(\eta/\mu)'$.

The first two inequalities in (2) are necessary from these length and strip constraints. Below row $j$, the shape $\mu$ has no boxes, so every box of $\lambda$ beyond column $k$ in those rows must be one of the final $a$ additions. This proves necessity of the third inequality.

For sufficiency choose $\mu$ within the first $j$ rows of $\lambda$ to contain as much as possible of the initial diagram $((\lambda_i-k)_+)_{i\le j}$. If this diagram has at least $2j$ boxes, take any subdiagram of size $2j$. Otherwise enlarge it inside the first $j$ rows to size $2j$ using the first inequality. Write $M=\sum_{i\le j}(\lambda_i-k)_+$. The largest possible intermediate diagram after allowing at most $k$ added boxes per row has parts $\min(\lambda_i,\mu_i+k)$. It is a partition. The available number of boxes outside $\mu$ in this diagram equals
$$
 \sum_i\min(k,\lambda_i)-(2j-M)_+.
$$
If $M\ge2j$, the second inequality gives at least $2k$ available boxes. Otherwise this number equals $|\lambda|-2j-\sum_{i>j}(\lambda_i-k)_+$, at least $2k$ by the third inequality. Hence one can choose an intermediate $\eta$ of size $2j+2k$ between $\mu$ and this largest diagram, then add the remaining single boxes. The two-strip criterion proves sufficiency.

The [direct Pieri checker](stanley-analytic-support.py) tests (2) against independent box-by-box strip enumeration for 132,634 choices of degree, exponents and partition through degree 20. The support description is exact at all degrees in (1).
