# The parity-forced vertex is an ordinary isolated singularity at orders nine and eleven

Fix odd $n$ and a geometric dihedral sector $V$ of the complex matching space. For rotation eigenvalue $1$ or $-1$, split by reflection sign. For other rotation eigenvalues use a single rotation eigenspace. Write $A,B,C$ for the restrictions of the overlay indicators for $(n),(n-1,1),(n-2,1,1)$. Consider the projective surface $\det(xI-yA-zB-wC)=0$ and its point $P=[0:0:1:0]$ whenever $B$ has a kernel. At **both orders nine and eleven, in every sector**, $P$ is an isolated singularity whose projectivized tangent cone is a smooth plane curve. In particular at most one irreducible surface component passes through this point. The conclusion is local at $P$; a singular curve could avoid it.

## Local compression at any order

The sector has the positive definite inner product inherited from the real matching basis. The three restrictions are Hermitian. Let $K=\ker B$ have dimension $h>0$, and let $A_K,C_K$ denote orthogonal compression to $K$. With $z=1$ the lowest-degree nonzero Taylor term of the surface at $P$, up to a nonzero constant, is
$$ T(x,y,w)=\det(xI_K-yA_K-wC_K). $$
Indeed in $K\oplus K^\perp$ the complementary block of $B$ is invertible. Near zero that block contributes an analytic unit, and the off-diagonal blocks of the perturbation have order at least one, so the Schur complement correction has order at least two. The displayed determinant is nonzero since its coefficient of $x^h$ is one. The multiplicity at $P$ is consequently $h$. If $T$ defines a smooth curve in $\mathbb P^2$ and $h\ge2$, then $P$ is an ordinary isolated multiple point. To see isolation directly, a sequence of distinct singular points tending to zero would have a subsequence of normalized directions tending to a unit vector $v$. Dividing the three gradient equations by the norm to the power $h-1$ gives $\nabla T(v)=0$. Euler’s identity gives $T(v)=0$, contradicting smoothness. The smooth positive-degree plane curve is irreducible, since distinct components meet over $\mathbb C$ and a repeated component is singular. Two nonunit local factors of the surface would give two positive-degree tangent factors, which is impossible.

## Exact tests

For odd $n$ the sign of the even-to-odd partner permutation is constant on dihedral orbits. It defines a grading $V=V_+\oplus V_-$. Since $(n-1,1)$ has odd permutation sign, $B$ has only off-diagonal blocks. Thus its nullity is at least $|\dim V_+-\dim V_-|$. The program counts these dimensions and exhibits modular rank equal to $\dim V-|\dim V_+-\dim V_-|$. This lower bound for the characteristic-zero rank and the parity upper bound agree. [Proof of the grading](../../stanley-eight/ODD-OBSTRUCTION.md)

For a split prime, use orbit basis vectors equal to one at their representative, with the appropriate rotation phases and reflection signs elsewhere. The restricted operator matrix is given by the representative coordinates of its images. Let $R$ be a basis matrix of the modular right kernel of $B$, and $L$ a row basis matrix of the modular left kernel. The pairing $LR$ is tested invertible. Replace the two compressions by $a=(LR)^{-1}LAR$ and $c=(LR)^{-1}LCR$. The same formulas over $\mathbb C$ compute the compressions in right-kernel coordinates. Indeed the left kernel annihilates $\operatorname{im}B=K^\perp$ and $(LR)^{-1}L$ is the coordinate projection to $K$. These modular computations lift: invert a nonzero maximal minor of $B$ at the chosen prime to obtain right and left kernel bases over the localized ring of cyclotomic integers, reducing to bases of the modular kernels. Modulo the prime any other such bases give a simultaneous similarity of the compressed matrices. The nonzero pairing determinant allows the compression over this localization.

Compute $D(t)=\operatorname{Res}_x(f,\partial_x f)$ for $f(x,t)=\det(xI-ta-c)$. Having degree $h(h-1)$ and being squarefree is witnessed by reduction, hence holds in characteristic zero. The top-degree condition ensures simple eigenvalues in the remaining projective direction. A finite simple branch value has a single double root with local equation $u^2=(t-t_0)\,v(t)$ for a unit $v$; thus it is a smooth point of the plane curve. Other points are unramified and smooth. This establishes smoothness of the entire projectivized tangent cone. [Discriminant proof](../../stanley-eight/SPARSE.md)

At order nine the four signed sectors in $(+,+),(+,-),(-,+),(-,-)$ order give $(d,h)=(175,11),(105,3),(105,3),(161,3)$. For rotation frequencies $k=1,2,3,6$, the values are $(262,6),(276,8),(265,7),(279,7)$. The prime is 60013. At order eleven the corresponding signed values are $(1473,11),(1221,11),(1221,11),(1431,31)$ and the two other representative frequencies $k=1,2$ give $(2651,19),(2693,23)$. The prime is 60017. Galois conjugacy supplies all primitive characters of the same order. For example, the order-eleven degree-31 tangent cone has discriminant of degree 930. Its leading and constant coefficients are 39045 and 530 modulo 60017 and its gcd with its derivative is 1. Each calculation checks exactly the same two conditions and uses two extra evaluation points to validate interpolation.

The independent unsigned order-nine checker uses all $9!$ parity bijections, filters them by a parenthesis stack, and traverses the actual overlaid matching edges to build all three matrices. Left kernels here come from the orbit-size inner product. It interpolates in the opposite direction $a+tc$ by Lagrange interpolation modulo 1009. It recovers the degree-110 squarefree discriminant, with leading coefficient 819 and constant coefficient 661 modulo 1009.

Run from this directory with Python 3, NumPy, SymPy and python-flint 0.8.0 and assertions enabled.

~~~sh
python -B parity_tangent.py 9
python -B parity_tangent.py 11
python -B review_parity.py
~~~

[Main checker](parity_tangent.py) · [Independent second computation](review_parity.py) · [Recorded output](parity-certificate.txt)
