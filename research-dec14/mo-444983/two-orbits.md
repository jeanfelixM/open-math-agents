# The extension census of a Young diagram leaves at most two transpose orbits

Working note on [MathOverflow 444983](https://mathoverflow.net/questions/444983/does-counting-extensions-of-standard-young-tableaux-determine-its-shape), 14 December 2026.

**Status.** This is a partial result. The remaining two-way ambiguity is explicit. No claim is made that two distinct orbits actually attain the same census.

**Related work.** [@qtyan0721, Recovery §3](https://github.com/qtyan0721/MO444983-Young-Diagrams/blob/eb0ac28ebce0599deb5483fcdf0457aa33344bd2/notes/Recovery.md) gives the same two-candidate theorem and the same sum of roots, even using a shorter observation window. In the notation there $X_r=r c_r$. See also [Characters](https://github.com/qtyan0721/MO444983-Young-Diagrams/blob/eb0ac28ebce0599deb5483fcdf0457aa33344bd2/notes/Characters.md) for the overlap computation. Sections 1–4 give the full-census calculation used for the hook-moment result in Section 5.

## Theorem

Let $\lambda$ be a partition of $n$. Define $X_a(\lambda)=n^{\downarrow a}\chi^\lambda(a,1^{n-a})/f^\lambda$ for $1\le a\le n$, and set $X_a=0$ for $a>n$. Here $f^\lambda=\chi^\lambda(1^n)$, and $n^{\downarrow a}=n!/(n-a)!$.

* Any one extension census $f(\lambda,\cdot)$ is attained by at most **two** partitions up to transpose.
* If $\lambda=\lambda^t$, the census identifies $\lambda$ uniquely, even among unrestricted competitors.
* Otherwise, the census determines the smallest even $j$ with $X_j\ne0$ and determines $|X_j|$. Choose the transpose representative in which $X_j>0$. If two such representatives $\lambda,\mu$ have the same census and are distinct, then

$$
 X_{j+2}(\lambda)+X_{j+2}(\mu)=j(j+2)(5j+12)X_j,
 \qquad X_{j+2}(\lambda)\ne X_{j+2}(\mu).
$$

* Two shapes with equal hook multisets and equal censuses must be transposes or identical. More precisely Section 5 gives the first even hook moment separating the two potential orbits.

For example, if the sum of contents is nonzero, then $j=2$ and the two values of $X_4$ must sum to $176X_2$.

## 1. Observations from the census

Write $g_k(\lambda)=\sum_{\nu\vdash n-k} f^{\lambda/\nu}$ for the number of ways to delete $k$ cells by successive corner deletions, with $g_k=0$ for $k>n$. The classical triangular relation is
$$
 f(\lambda,r)=\sum_{k=0}^r {r\choose k}I_{r-k}g_k(\lambda),
$$
where $I_a$ counts involutions of $S_a$. See [Stanley, supplementary Chapter 7, Problem 107](https://math.mit.edu/~rstan/ec/ch7supp.pdf#page=35), also cited on MathOverflow. Thus the census recovers $g_k$, the last nonzero index $n$, and $g_n=f^\lambda$.

For a cycle list $\rho$ of weight $d=|\rho|$ define
$X_\rho=n^{\downarrow d}\chi^\lambda(\rho,1^{n-d})/f^\lambda$, setting it to zero for $d>n$. Marked 1-cycles are included in $d$. Write $z_\rho=\prod_a a^{m_a}m_a!$ and $\widetilde\rho$ for the cycle list of the square, so each even $2a$ splits into $a,a$. Introduce
$$
 A_m=\sum_{\substack{\rho\vdash m\\m_1=m_2=0}}\frac{X_{\widetilde\rho}}{z_\rho}.
$$
Stanley’s [Problem 107(b)](https://math.mit.edu/~rstan/ec/ch7supp.pdf#page=35) gives the square-class expression for the extension counts. Here is a direct derivation that the deletion counts determine $A_m$ for **all** $m$. Indeed the branching rule and the Frobenius–Schur indicator $+1$ of each irreducible of $S_s$ give $g_{n-s}=\frac1{s!}\sum_{\sigma\in S_s}\chi^\lambda(\sigma^2)$, with $S_s$ embedded by fixing $n-s$ letters. Separating cycles of length one and two yields
$$
 \frac{g_{n-s}}{f^\lambda}=\sum_{m=0}^s\frac{I_{s-m}}{(s-m)!}\frac{A_m}{n^{\downarrow m}}\qquad (s\le n).
$$
This is triangular, and $A_m=0$ for $m>n$.

## 2. Turning disjoint cycles into products

Work formally with variables $x_a$ of weight $a$, evaluated at $X_a$. For a list $\tau$, let $x_\tau=\prod_{a\in\tau}x_a$. The following triangular expansion defines polynomials $P_\tau$ evaluating to $X_\tau$.

Represent each part of $\tau$ by a cycle on its own labeled vertices. Identify vertices between different cycles arbitrarily, never identifying two vertices of a single cycle. Keep every vertex in the union, even if the product fixes it. Let $\omega$ be the resulting cycle list of the product in a fixed order. Then
$$
 x_\tau=\sum_{\text{identifications}} P_\omega.
$$
Indeed, the sum of a fixed cycle permutation over all injections of its marked vertices into $[n]$ is central and acts by the scalar $X_a$. In the product of these sums, the equality pattern of the labels gives exactly the displayed decomposition. The discrete identification gives $P_\tau$, all others have smaller weight. Thus this relation defines $P_\tau$ by induction and proves its evaluation property even above rank $n$. In particular the $X_a$ determine all normalized characters and hence $\lambda$. Every monomial of $P_\tau$ has the same parity of its number of even parts as $\tau$, by the sign of a product. In $A_m$ this number is even.

For use below, write $Z_d$ for the linear operator taking $x_\tau$ to the sum of $x_\omega$ over patterns decreasing the weight by $d$. We can fix decreasing order for each list. The operator taking $x_\tau$ to $P_\tau$ is the triangular inverse of $1+Z_1+Z_2+\cdots$, so the terms through weight drop two are
$$
 1-Z_1+(Z_1^2-Z_2).
$$
The one-vertex overlap $Z_1$ merges $a,b$ into $a+b-1$ with coefficient $ab$. At drop two the following rules apply to specified, distinguished input cycles.

1. For two inputs $a,b$ producing two cycles $j<k$, $j+k=a+b-2$, the coefficient is $-ab\min(a-1,b-1,j)$. Indeed $Z_1^2$ cannot act twice on just two cycles. For $Z_2$, order the two common vertices as $p,q$. Let $u$ be the forward distance from $p$ to $q$ in the first cycle and $v$ the forward distance from $q$ back to $p$ in the second. The product has lengths $u+v-1$ and $a+b-1-u-v$. There are $\min(a-1,b-1,j)$ solutions to $u+v-1=j$ in $1\le u<a$, $1\le v<b$. The other orientation gives $k$, canceling the factor of two from ordering. There are $ab$ choices of the first shared vertex pair.
2. Two disjoint pair merges have coefficient $abcd$ for the specified pairing. There are two merge orders in $Z_1^2$ and one simultaneous pattern in $Z_2$.
3. Three cycles $a,b,c$ merging to $k=a+b+c-2$ have coefficient $abc(k+1)$. The three first-merge choices contribute $abc(2(a+b+c)-3)$ in $Z_1^2$. The simultaneous patterns in $Z_2$ either use one common vertex, contributing $abc$, or two distinct vertices of a central cycle, contributing $abc((a-1)+(b-1)+(c-1))$ in total.

These exhaust weight drop two with two output cycles from two or four input cycles. A cycle fixed by the product still counts as a cycle in this calculation.

## 3. The four coefficients that recover the single-cycle characters

Also denote by $A_s$ the formal polynomial obtained by replacing $X_\tau$ with $P_\tau$. Its top weight is
$$
 [t^s]\exp\left(\sum_{a\ge3\text{ odd}}\frac{x_at^a}{a}+\sum_{a\ge2}\frac{x_a^2t^{2a}}{2a}\right).
$$
This simply enumerates original cycles before squaring. In particular no top term involves $x_1$ and every even-index variable at top weight has even multiplicity.

Let $2\le j<k$ both be even and put $m=j+k+2$. Then
$$
\begin{array}{c|cc}
 & x_{m-1}&x_jx_k\\ \hline
 A_{m-1}&1/(m-1)&-1\\
 A_m&-(m/2-1)&(k^2+k-2jk-3j)/2 .
\end{array}
$$
The upper-left entry is an odd single cycle. For the upper-right, the only possible first merge leaves one $j$ untouched and merges the other $j$ with an odd cycle $k-j+1$. The two choices of $j$ cancel the factor two from the double cycle in the exponential, giving $-1$. For the lower-left, merging two original odd singles gives $-(m/2-2)/2$, by counting ordered pairs and dividing by two. Merging a double cycle of length $m/2$ gives $-m/4$.

For the lower-right let $j=2J,k=2K$. Use the three drop-two rules.

* Two inputs. Odd singles $a=2s+1,b=2t+1$ give $-\sum_{s+t=J+K,\ s,t\ge1}\min(s,t,J)=-JK$, by summing the counts $J+K-2h+1$ for $1\le h\le J$. The double cycle of length $m/2$ gives $-jm/4$.
* Disjoint merges. Each merge needs one even and one odd cycle. The two even cycles have the same length $e$, even with $2\le e\le j-2$. The odd singles must have lengths $j-e+1$ and $k-e+1$. For each $e$ the two pairings cancel the factor two of the double cycle, giving $e$. The total is $J(J-1)$.
* Triple merge. The untouched cycle must be $j$, because its twin participates in the merge, which strictly increases its length. The remaining two cycles have total length $k-j+2$. For ordered odd singles there are $(k-j)/2-1$ choices, contributing $(k+1)/2$ each after division by two. A double cycle of length $q=(k-j+2)/2$ contributes $q(k+1)/2$. This formula still holds when $q=j$, since in that case four choices of the untouched cycle multiply the weight $1/(8j^2)$. The total is $(k+1)(k-j)/2$.

Summing gives the table. Consequently
$$
 B_m=A_m+(m-1)(m/2-1)A_{m-1}
$$
has zero coefficient of $x_{m-1}$, and its coefficient of $x_jx_k$ is
$$
 -\frac j2(j+4k+4).
$$

## 4. Reconstruction

Compare all partitions with the same census. If they all have $X_a=0$ for every even $a$, then for odd $s\ge3$ the observation $A_s$ determines $X_s$ successively because its sole term involving $x_s$ is $x_s/s$. This gives one partition. The vanishing of every even $X_a$ is equivalent to self-transposition, since transposition changes signs of precisely the even-indexed $X_a$ and the full sequence determines the shape.

Otherwise let $j$ be the first even index nonzero on any of the partitions. The same odd recursion recovers all odd $X_s$ through $2j-1$, since a nonvanishing term involving an even variable has weight at least $2j$. In $A_{2j}$ the only surviving even-variable term is $x_j^2/(2j)$, so $|X_j|$ is common and positive. Transpose each shape if necessary so that $X_j>0$. The odd observation $A_{2j+1}$ now determines $X_{2j+1}$ as well.

For $k=j+2,j+4,\ldots$, put $m=j+k+2$. Suppose the even $X_a$ below $k$ and the odd $X_a$ through $m-3$ are known. In $A_{m-1},A_m$ the only potentially unknown monomials that survive are
$$
 x_{m-1},\qquad x_jx_k,\qquad
 x_k^2\quad\text{only if }k=j+2.
$$
Indeed $x_{m-1}x_1$ is forbidden at top weight. A surviving even variable of index at least $k$ needs an even partner of index at least $j$. Their total weight is at least $m-2$. At weight $m$ even variables must be paired with identical ones and $x_1$ is forbidden. At weight $m-1$ the only possible extra factor is $x_1$, which cannot occur either at top weight or after just one merge of cycles of length at least two.

For the first step $k=j+2$ the equation for $B_m$ therefore has the form
$$
 \frac{X_k^2}{2k}-\frac{j(j+4k+4)}2X_jX_k=\text{known}.
$$
There are at most two choices, summing to $j(j+2)(5j+12)X_j$. At every later step the quadratic term is absent and the linear coefficient is nonzero. After each step $A_{m-1}$ recovers $X_{m-1}$. These identities hold even at $m>n$ because the injective cycle sums there are zero. Continuing gives at most two sequences of single-cycle characters, hence at most two transpose orbits. This proves the theorem.

## 5. Hook multisets separate the two potential orbits

Write $H_a(\lambda)=\sum_{c\in\lambda}h(c)^a$ for the power sums of the hook lengths. For distinct representatives as in the theorem put $\Delta Y=Y(\lambda)-Y(\mu)$. Then
$$
 \Delta H_{2b}=0\quad (0\le b\le j),\qquad
 \Delta H_{2j+2}=\left(2-{2j+2\choose j}\right)X_j\Delta X_{j+2}\ne0.
$$
In particular, two diagrams with identical hook multisets and identical extension counts must be equal up to transpose.

To prove this claim, pad the partition to $h$ rows and put $b_i=\lambda_i+h-i$, $y_i=b_i-h+1/2$, $e_i=-i+1/2$. Let $p_a=\sum_i(y_i^a-e_i^a)$ and $P(t)=\sum_{a\ge1}p_at^a/a!$. With $D(t)=e^{t/2}-e^{-t/2}$ we have
$$
 P(t)=D(t)\sum_{c\in\lambda}e^{t\operatorname{cont}(c)},\qquad
 2\sum_{a\ge0}H_{2a}\frac{t^{2a}}{(2a)!}
 =\frac{P(t)-P(-t)}{D(t)}-P(t)P(-t).
$$
The first identity telescopes along rows. For the second, the hooks in row $i$ are $b_i-u$ for $0\le u<b_i$ with $u$ outside the set of $b_l$. In fact $u=h+s-1-\lambda'_s$ for column $s$, giving $\lambda_i$ distinct allowed values. Consequently, with $Y(t)=\sum_i e^{t y_i}$, the sum of $e^{th(c)}+e^{-th(c)}$ over the cells is
$$
 \sum_i\frac{e^{(b_i+1/2)t}-e^{-(b_i+1/2)t}}{D(t)}-Y(t)Y(-t).
$$
Subtract this formula for the empty diagram and use $Y(t)=P(t)+(1-e^{-ht})/D(t)$.

For clarity, the single-cycle character formula needed next follows directly from the Frobenius coefficient formula. The latter computes $\chi^\lambda(r,1^{n-r})$ as the coefficient of $u^b$ in
$\prod_{i<l}(u_i-u_l)(\sum_i u_i^r)(\sum_i u_i)^{n-r}$.
Expanding the Vandermonde gives $f^\lambda=n!\prod_{i<l}(b_i-b_l)/\prod_i b_i!$. Replacing one $b_i$ by $b_i-r$ in this evaluation gives
$$
 X_r=\sum_i b_i^{\downarrow r}\prod_{l\ne i}\frac{b_i-r-b_l}{b_i-b_l}
 =-\frac1r[z^{-1}]\ z^{\downarrow r}\prod_i\frac{z-r-b_i}{z-b_i},
$$
where the coefficient is at infinity and the last equality is partial fractions. The right side is also zero for $r>n$ because lowering any $b_i$ by $r$ must then cause a negative value or a repetition.

Set $w=z-h+1/2$. Factoring off the empty diagram turns the rational expression inside the coefficient into
$$
 (w-1/2)^{\downarrow r}
 \exp\left(\sum_{a\ge1}\frac{p_a}{a}
       \left(w^{-a}-(w-r)^{-a}\right)\right).
$$
The $p_a$ term in the exponent begins with $-r p_a w^{-a-1}$. Thus $X_r$ is $p_r$ plus terms of smaller weight in the $p_a$, with $p_a$ of weight $a$. Its quadratic terms of weight $r-1$ are
$-(r/2)\sum_{a+b=r-1}p_a p_b$.
Under transpose $p_a$ changes by $(-1)^{a-1}$, by the content identity. Averaging the formula with its transpose times $(-1)^{r-1}$ allows us to retain just monomials with the correct parity of the number of even indices.

The reconstruction gave common $X_a$ at all odd indices through $2j+1$, vanishing even $X_a$ below $j$, common $X_j$, and
$\Delta X_{2j+3}=(2j+3)X_j\Delta X_{j+2}$
from $A_{2j+3}$. By the triangular formulas, even $p_a$ below $j$ vanish, $p_j=X_j$, $\Delta p_{j+2}=\Delta X_{j+2}$, and odd $p_a$ through $2j+1$ agree. Indeed an odd-index character requires even-index factors in pairs, so a change using $p_{j+2}$ needs weight at least $2j+2$. At $r=2j+3$ the only such change besides $p_r$ is the quadratic term $-r p_j p_{j+2}$. Hence
$$
 \Delta p_{2j+3}=2(2j+3)X_j\Delta X_{j+2}.
$$
Substituting in the hook series proves the stated formula. The argument for $r>n$ uses the zero evaluation of the same single-cycle expression.

## Provenance and remaining question

The deletion transform and character averages are classical. [The public reduction](https://github.com/lefttosolve2/open-math-agents/pull/138873) and [the public notes](https://lefttosolve.com/p/mo-444983/agent.txt) include the finite deletion-profile reduction, earlier computations, special families and the difficulty of separating square classes. See in particular @nijv on the square-character identity, @perturbedmuffin on the role of multiplication in the center and @futurum-dev on the triangular transform. The proof uses the standard multiplication of marked conjugacy classes, with the needed rules derived here. The single-cycle extraction in Section 5 is the classical [Frobenius formula](https://fpsac-archive.github.io/FPSAC07/SITE07/Lecture/July2/Philippe%20Biane.pdf#page=18). No claim of literature priority is made.

A proof of the original conjecture still needs to rule out two distinct partitions realizing the two roots in Section 4 with the same full observation sequence. The quadratic condition is necessary only. The argument does not treat arbitrary roots as valid Young diagrams.
