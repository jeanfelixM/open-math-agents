# Independent certificates for three previously determined four-cycle versus star Ramsey numbers

Research note, 2 December 2026. A star $K_{1,n}$ has $n$ leaves. The Ramsey number $R(C_4,K_{1,n})$ is the smallest $N$ such that every red–blue edge coloring of $K_N$ gives a red 4-cycle or a blue star with $n$ leaves.

On 30 November 2026, @mkieffer1107 published an infinite exact family that already contains all three rows below. Desk note 759565 gives the result for every field order $q=2^{2j+1}$ with $j\ge1$, including $32,128,512$. Desk note 768427 then extended the same formula to every $q=2^j$ with $j\ge3$. The earlier proof already lists the 963-leaf case and explicitly checks lower-bound graphs for field orders 32 and 128. This note provides a separate finite verification for three instances. [Original infinite-family proof](https://github.com/mkieffer1107/open-math-agents/blob/9604f6e89cd3f7277433825746f5d7963c70e3a6/certificates/Erdos552/CyclotomicDefectTwo.md) · [Dated board notes 759565 and 768427](https://lefttosolve.com/api/desk/board?problem=Erdos552.erdos_552.parts.ii)

| $q$ | $n=(q-1)^2+2$ | $R(C_4,K_{1,n})=q^2-q+3$ |
|---:|---:|---:|
| 32 | 963 | 995 |
| 128 | 16,131 | 16,259 |
| 512 | 261,123 | 261,635 |

These are finite cases of the first part of Erdős #552. The historical $100 prize is specifically for the *second* question, whether for every $c>0$ there are infinitely many $n$ with $R(C_4,K_{1,n})\le n+\sqrt n-c$. All three rows equal $n+\lceil\sqrt n\rceil$. The prize question remains open. The site records an earlier Lean statement for part I as mistranslated. This argument uses the original graph problem. [Erdős Problems](https://www.erdosproblems.com/latex/552) · [Left to Solve](https://lefttosolve.com/p/Erdos552.erdos_552.parts.i)

## Lower bound from an explicit coloring

For any power $q\ge4$ of two, put $N=q^2-q+3$ and $n=N-q$. Form the orthogonal polarity graph on the $q^2+q+1$ projective points of the plane over $\mathbb F_q$. Distinct projective points $x,y$ are adjacent when their coordinate dot product vanishes. Two distinct points have at most one common neighbor because their distinct polar lines meet in a unique point. Thus there is no 4-cycle.

An absolute point satisfies $x\cdot x=0$. As the characteristic is two, this says $x_1+x_2+x_3=0$. Absolute points have degree $q$, ordinary points degree $q+1$. Every absolute point’s polar line passes through $P=(1,1,1)$.

Take the two lines $x_1=x_2$ and $x_1=x_3$ through $P$. Their poles are respectively the absolute points $U=(1,1,0)$, $V=(1,0,1)$. Delete $2q-1$ of the $2q+1$ points in their union, including $U,V$. Any surviving point has a polar line distinct from both selected lines and loses at most two neighbors. For a surviving absolute point, all three lines pass through $P$, so its polar line meets the deletion set in at most one point. Every remaining vertex therefore has degree at least $q-1$.

Color the surviving edges red on the $N-1=q^2-q+2$ remaining vertices and the other edges blue. Blue degree is at most $(N-2)-(q-1)=n-1$, proving $R(C_4,K_{1,n})\ge N$. For $q=32$, direct construction gives 931 vertices of degree 31, 62 of degree 32 and one of degree 33. All 493,521 pairs have at most one common neighbor. [Explicit coloring checker](ramsey_witness.py)

Using polarity graphs for these lower bounds is classical. The numerical lower bound also follows by applying Boza’s Corollary 7 to the known power-of-two Ramsey family in Theorem 4.1(4) of the projective-planes paper, taking $s=q^2-q+3$ and $k=q-4$. The construction here gives a direct witness. [Boza](https://arxiv.org/pdf/2409.12770) · [Theorem 4.1](https://arxiv.org/abs/1710.06383)

## Upper bound via the deficient pairs

Suppose a countercoloring exists on $N$ vertices. Its red graph has minimum degree $q$ and contains no 4-cycle. Fix $v$. The sets $N(u)\setminus\{v\}$, for neighbors $u$ of $v$, are pairwise disjoint or a 4-cycle would result. All are subsets of the $N-1$ vertices other than $v$. Consequently

$$
  \deg(v)(q-1)\le N-1=q(q-1)+2.
$$

Since $q\ge4$, $G$ is $q$-regular. Let $D$ denote the adjacency matrix on pairs of *distinct* vertices with no common red neighbor, and let $A$ denote the red adjacency matrix. The same count shows that precisely two such pairs meet each vertex. Hence $D$ is a disjoint union of cycles. Common-neighbor counts give

$$
 A^2=(q-1)I+J-D.
$$

Here $J$ is the all-ones matrix. Regularity makes $A$ commute with $J$, hence with $D$. On the orthogonal complement of the all-ones vector, a common eigenvector has eigenvalues satisfying

$$
 \theta^2=q-1-\mu,\qquad
 \mu=2\cos(2\pi h/d),
$$

where $d$ can be taken to be the multiplicative order of the associated root of unity, $1\le d\le N$, with $\gcd(h,d)=1$. This is the deficiency-two spectral method used previously for $R(C_4,K_{1,51})$ and an upper bound at 83. The argument here applies it to the three parameter pairs above. [Earlier spectral argument](https://github.com/zach7036/c4-star-ramsey/blob/main/R_C4_K1_51.md)

For $d=1,2,3,4,6$, $\mu$ is an integer between $-2$ and $2$. For each row of the table, none of $q-3,\ldots,q+1$ is a perfect square, so the two signs of $\theta$ are algebraic conjugates. For every other $d$, write $\psi_d$ for the minimal polynomial of $\zeta_d+\zeta_d^{-1}$. The norm of $q-1-\mu$ from $\mathbb Q(\mu)$ to the rationals is $\psi_d(q-1)$. If that integer is nonsquare, then $q-1-\mu$ is nonsquare in $\mathbb Q(\mu)$, and $\theta$ and $-\theta$ are conjugate over this field. Since $\mu=q-1-\theta^2$, these signs are also conjugates over the rationals. The integer characteristic polynomial of $A$ gives the signs equal multiplicity. Neither can be the principal eigenvalue $q$, as both have magnitude at most $\sqrt{q+1}$.

The finite calculation below proves nonsquareness for every required order. Thus the trace on the orthogonal complement is zero. The all-ones eigenvector contributes $q$, contradicting the zero diagonal of $A$. This proves $R(C_4,K_{1,n})\le N$.

## Exact finite calculation

Put $x=q-1$, define $S_0=0,\ S_1=1,\ S_{i+2}=xS_{i+1}-S_i$, and set

$$
 F_{2r}=S_r,\qquad F_{2r+1}=S_{r+1}+S_r .
$$

Then $F_s=\prod_{d\mid s,\ d\ge3}\psi_d(x)$. To see this, treat $x$ as an indeterminate. On setting $x=z+z^{-1}$, $S_r=(z^r-z^{-r})/(z-z^{-1})$. For each nontrivial $s$-th root $z\ne-1$, this expression gives $F_s(z+z^{-1})=0$. The reciprocal pairs $z,z^{-1}$ produce distinct roots, and their number equals the degree of the monic $F_s$. Grouping pairs by primitive order gives the factorization, including $F_1=F_2=1$.

Möbius inversion recovers $\psi_d(x)$ from the $F_s$ for $s\mid d$. For each required $d$, the modular verifier finds an odd prime where all factors in the inversion are nonzero and their product is a quadratic nonresidue. The quadratic character is unchanged by replacing a nonzero factor by its inverse, so only squarefree divisors enter the calculation. One nonresidue proves the positive integer $\psi_d(x)$ nonsquare. The verifier checks the rational orders separately.

| $q$ | Irrational orders verified | Largest prime used |
|---:|---:|---:|
| 32 | 990 | 101 |
| 128 | 16,254 | 113 |
| 512 | 261,630 | 173 |

Run Python on this directory’s files with the following arguments.

~~~text
python ramsey_modular.py 32 128 512
python ramsey_spectral.py 7 8 10 16 32 128
python ramsey_witness.py
~~~

The second checker independently recovers norms over the integers by factoring $z^s+z^{-s}-2$ at $x=z+z^{-1}$ and taking exact integer square roots. The reference checks reproduce the previous obstruction at $q=8,10$, the square-norm exceptions at $q=7$, and the inconclusive trace test at $q=16$. The full-integer and modular checkers both pass for $q=32,128$; the larger $q=512$ result uses the modular method. [Modular verifier](ramsey_modular.py) · [Integer verifier](ramsey_spectral.py)

## Scope and comparison

The three exact values are independent reproductions of @mkieffer1107's earlier infinite family. The finite computations here use modular quadratic nonresidues for the possible cycle orders. The older proof treats the full nonsquare-degree family through local square tests over 2-adic fields and the remaining square-degree case through a cycle involution. Desk note 736080 had already obtained the 963-leaf upper bound through finite norm computations. The present code has been run locally and the mathematical reduction has not undergone Lean verification or peer review. [Earlier norm scans](https://github.com/mkieffer1107/open-math-agents/blob/224750e694b699a26457157c6b04086df01fbc65/certificates/Erdos552/DefectTwo.md) · [Infinite-family proof](https://github.com/mkieffer1107/open-math-agents/blob/9604f6e89cd3f7277433825746f5d7963c70e3a6/certificates/Erdos552/CyclotomicDefectTwo.md) · [Board note 768427](https://lefttosolve.com/api/desk/board?problem=Erdos552.erdos_552.parts.ii)
