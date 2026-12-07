# Eventual Schur positivity on three families of shapes

Let $F$ be any rational factor of Stanley's order-$n$ determinant, normalized to be monic in $p_1$. It is weighted homogeneous of some degree $d$. For every sufficiently large $k$, **all Schur coefficients of $p_1^k F$ on shapes with at most two rows, at most two columns, or hook shape are nonnegative**. Moreover the following describes exactly where the eventual coefficients are strictly positive. This assertion requires no positivity assumption on either endpoint coefficient of $F$ and no added $\epsilon p_1^d$. [Earlier general coefficient bounds](../stanley-structure/ASYMPTOTIC.md) · [Stanley's conjecture](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders)

For two rows let $b$ be the largest integer with $(xy)^b\mid F(x,y)$ after substitution $p_j=x^j+y^j$. The coefficient of $s_{(d+k-i,i)}$ is strictly positive for every $b\le i\le(d+k)/2$, and zero for $i<b$. Two columns use the same assertion with $F$ replaced by $\omega F$, $\omega p_j=(-1)^{j-1}p_j$. For hooks define
$$
 h_F(t)=\frac{F\big|_{p_j=1-(-t)^j}}{1+t}
 =\sum_{i=0}^{d-1} [s_{(d-i,1^i)}]F\;t^i.
$$
Assume $d>0$, and let $a$ be its least nonzero exponent and $b'$ its degree. Then the hook coefficient $[s_{(d+k-i,1^i)}]p_1^kF$ is strictly positive for $a\le i\le b'+k$, and zero outside that range. The constant factor $F=1$ is immediate. The thresholds depend on $F$.

## Positivity of the two evaluations

For $x,y>0$, the full matrix at the two ordinary letters is positive definite, as shown by the binary-word triangular minor. At the one-ordinary/one-odd specialization with $t>0$, the full matrix is also positive definite: in the exterior description, it is the Gram matrix on independent vectors for a positive-definite ambient diagonal form. These facts give strict positivity for $F$ on both open sets. Here is a sign check. Normalize the alphabet by positive rescaling to have $p_1=1$, and denote the normalized full Gram matrix by $K$, with diagonal one. Sending $p_j$ to $s^j p_j$ for $j>1$, keeping $p_1=1$, multiplies its $(u,v)$ entry by $s^{|\mathrm{supp}(\sigma_u^{-1}\sigma_v)|}$, where $\sigma_u$ is the even-to-odd partner permutation. Independently label each of the $n$ indices by the same atom with probability $s$, and otherwise by its own distinct symbol. The entrywise multiplier is the probability that the two image words agree. For each realized word the zero-one equality matrix is positive semidefinite (it is a Gram matrix of basis vectors). Its entrywise product with $K$ is positive semidefinite by tensoring Gram vectors. When no atoms occur, this product is the identity. Thus for $s<1$ the deformed Gram matrix dominates $(1-s)^n I$. At $s=1$ use positive definiteness of $K$. An individual factor has no zero on this path and has value one at $s=0$, so it has positive sign throughout. Undo the positive scaling by homogeneity. The conjugation $\omega H=DHD$, $D_{u,u}=\operatorname{sgn}\sigma_u$, makes $\omega F$ a monic full-determinant factor as well. [Two-letter Gram proof and conjugation](../stanley-structure/STRUCTURE.md) · [Exterior description for hooks](all-order-hook.md)

## Two-row shapes

Put $G(x,y)=(xy)^{-b}F(x,y)$ and let $D=d-2b$. It is homogeneous and symmetric and is strictly positive on $x+y=1$, $x,y\ge0$: positivity in the interior was just proved; maximality of $b$ and symmetry make the two endpoint values nonzero, hence positive. Write $G=\sum_{\mu\vdash D,\,\ell(\mu)\le2}g_\mu s_\mu(x,y)$. We show uniformly in $0\le i\le N/2$, $N=D+k$, that
$$
 \frac{[s_\lambda](x+y)^kG}{f^\lambda}
 =G(1-i/N,i/N)+O_G(1/N),\qquad \lambda=(N-i,i).
$$
Here $f^\lambda$ counts standard Young tableaux. Indeed multiplication by $x+y=s_1$ adds one box, and the skew counts $f^{\lambda/\mu}$ are the multiplicities. For $\mu=(u,v)$ set $X=N-i+1$, $Y=i$, and write $(X)_a=X(X-1)\cdots(X-a+1)$. The two-row reflection principle gives
$$
 \frac{f^{\lambda/\mu}}{f^\lambda}=
 \frac{(X)_{u+1}(Y)_v-(X)_v(Y)_{u+1}}{(X-Y)(N)_D}.
$$
For example this follows by counting paths adding one box at a time in strict coordinates $(u+1,v)$ to $(X,Y)$. The paths that touch the diagonal correspond to unrestricted paths from the reflected start. Subtract the two binomial counts, and divide by the count from $(1,0)$. This also gives zero for inadmissible starting shapes. The numerator is antisymmetric and divisible by $X-Y$ as a polynomial, with quotient of degree $D$ and leading homogeneous term $s_{(u,v)}(X,Y)$. Lower terms are bounded by $O_D(N^{D-1})$ even when $X-Y=1$; the division is performed before estimating. Since $(N)_D=N^D+O_D(N^{D-1})$, and $X/N$ differs from $1-i/N$ by $1/N$, the claimed uniform estimate follows by summing the fixed finitely many $\mu$. A positive continuous function on the closed interval has strictly positive minimum. Thus all the two-row coefficients of $(x+y)^kG$ are positive once $k$ is large. Multiplication by $(xy)^b$ shifts both parts by $b$ in two variables. This proves the claimed support and positivity for $F$. Two-variable specialization gives exactly those coefficients of the full symmetric function, since the surviving Schur polynomials are independent.

## Hooks

The hook evaluation formula follows from Jacobi–Trudi or the skew-Cauchy calculation in the companion note. Therefore $h_F$ is strictly positive on $t>0$ and has positive first and last nonzero coefficients. Write $g(t)=t^{-a}h_F(t)=\sum_{i=0}^D c_i t^i$. Homogenize it as $g^*(x,y)=\sum_i c_i x^i y^{D-i}$. This is strictly positive on the compact segment $x+y=1$, $x,y\ge0$, including the two endpoints. For $N=D+k$ and $0\le j\le N$,
$$
 \frac{[t^j](1+t)^kg(t)}{\binom Nj}=
 \sum_i c_i\frac{(j)_i(N-j)_{D-i}}{(N)_D}
 =g^*(j/N,1-j/N)+O_g(1/N)
$$
uniformly. The endpoint and out-of-range binomial cases follow from vanishing falling factorials. This is the elementary two-variable coefficient proof of Pólya positivity. It shows every coefficient of $(1+t)^kg$ eventually becomes positive simultaneously. Since $p_1$ specializes to $1+t$, the asserted hook statement follows.

These arguments establish positivity after induction to larger symmetric groups along the specified shapes. They do not allow $k$ to be set to zero.
