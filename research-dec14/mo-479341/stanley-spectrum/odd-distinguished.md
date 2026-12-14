# The row and column factors coincide in every odd order

This note uses the notation of [the distinguished factor](../stanley-surface/DISTINGUISHED-FACTOR.md) and its companion [the signed inverse](../stanley-surface/general/SIGNED-INVERSE.md). The latter supplies the primitive exterior model and its inverse pairing. The continuation argument below is new to this calculation.

Let $n\ge3$ be odd. For Stanley's refined meander matrix $H$, let $A=T_{(n)}$ be its connected matrix, and let $F_*$ be the rational irreducible factor, monic in $p_1$, of $\det H$ singled out by the one-letter rank-one specialization. With $\omega(p_j)=(-1)^{j-1}p_j$, we have
$$
                      \boxed{\omega(F_*)=F_*}.
$$
Thus the factor exceptional in the first-row order of vanishing is exactly the one exceptional for the first column. In particular its Schur coefficients, of either sign, obey $[s_{\lambda'}]F_*=[s_{\lambda}]F_*$. The two exceptional factors are distinct in even orders by the earlier sign-sector argument. The order-one assertion is immediate. This result leaves the sign of the interior coefficients open.

## A path of roots

Write $s\in[0,1]$, $x=1-s$, $y=-s$ and $H_s=H(p_j=x^j-y^j)$. In particular $x-y=1$. At $s=0$ this is $ee^T$ for the all-ones vector $e$, and at $s=1$ it is $vv^T$ for the vector of signs of the matching permutations. The perturbation $H_s+uA$ is a true power-sum specialization, changing just $p_n$ by $u$. Its determinant at either endpoint is
$$
                  \det(A)u^{C_n-1}(u+T_n),
             \qquad T_n=2(2^n-1)/(n+1).
$$
Here $C_n$ is the Catalan number. Indeed $e^TA^{-1}e=T_n$ by the cited inverse pairing and $v^TA^{-1}v=T_n$ since $n$ is odd. It suffices to find a nonvanishing real analytic function $\lambda(s)$ on this interval such that
$$
      \lambda(s)\in\operatorname{Spec}((nA)^{-1}H_s).
      \tag{1}
$$
In fact the analytic product of the finitely many determinant factors at $u=-n\lambda(s)$ vanishes identically. At $s=0$ there is exactly one vanishing factor $F_*$ since the nonzero root is simple. It must vanish along the entire path by the identity theorem, including $s=1$, where the unique factor is $\omega(F_*)$. Monicity removes the scalar. Our proof of (1) constructs a simple eigenvalue in a fixed invariant subspace. Other subspaces may have the same eigenvalue at interior parameters without affecting the argument.

## Recalling the compressed operator

Let $r=n-1$ and $W$ be the sum-zero space in $\mathbb R^n$. Put $E=W_e\oplus W_o$, $g=\operatorname{diag}(I,-I)$, and denote by $D$ the compression to $W$ of the skew matrix $\operatorname{sgn}(j-i)$. On $E$ the symplectic form is
$$
  \Omega=\begin{pmatrix}D&-D-I\\-D+I&D\end{pmatrix}.
$$
For each matching permutation $P$ (on $W$) form the graph wedge $w_P=\bigwedge_{a=1}^r(f_a+Pf_a)$, in a fixed orthonormal basis of $W$. As proved in the inverse-pairing note, these wedges are a basis of $\mathcal P=\ker\iota_\Omega\subset\bigwedge^r E$, with their $g$-Gram matrix equal to $nA$. The $g$-orthogonal projection $\Pi$ onto $\mathcal P$ is also the orthogonal projection in any auxiliary inner product making a Darboux basis orthonormal. Both projections have kernel the image of multiplication by the Darboux bivector. Indeed $g\Omega g=\Omega^{-1}$, so the two adjoints of contraction agree up to sign.

Write $T_s=x I_{W_e}\oplus y I_{W_o}$. On graph wedges its exterior matrix coefficient for the $g$-pairing is $\det_W(xI-y P^TQ)$. On the whole permutation space the corresponding determinant is $\prod_C(x^{|C|}-y^{|C|})$, and removing the constant line divides by $x-y=1$. Therefore
$$
                   K_s=\Pi\bigwedge^r T_s\big|_{\mathcal P}
$$
has matrix $(nA)^{-1}H_s$ in this basis.

## Four-dimensional spaces and five local vectors

In a real Fourier basis $D$ is a direct sum of two-dimensional blocks $cJ$ for $c=\cot(\pi j/n)>0$, $1\le j\le(n-1)/2$, and $J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$. Odd order means that there is no leftover mode. On one such plane in each copy of $W$ put $h=\sqrt{1+c^2}$. Rotate the odd plane to make the mixed block $-cJ-I$ equal to $hI$ (the required matrix is $(-cJ-I)^T/h$). The skew form on this four-space now has diagonal blocks $cJ$ and mixed blocks $hI,-hI$. Set
$$
 L_0=\begin{pmatrix}0&J\\-J&0\end{pmatrix},\qquad
 Q=\exp(\theta L_0/2),\qquad \cosh\theta=h,\quad \sinh\theta=c .
$$
Here $L_0^2=I$, $L_0=L_0^T$, and the rotated form equals
$\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)(hI-cL_0)$.
Consequently $Q$ is a Darboux change of basis by congruence. In the new coordinates $a_1,a_2,b_1,b_2$ with $\Omega(a_i,b_j)=\delta_{ij}$ the matrix of $T_s$ is
$$
 \begin{pmatrix}
  (\alpha+\beta h)I&dJ\\ dJ&(\alpha-\beta h)I
 \end{pmatrix},
 \qquad
 \alpha=(x+y)/2,\quad \beta=(x-y)/2=1/2,\quad d=\beta c.
 \tag{2}
$$
This follows by conjugating $\operatorname{diag}(I,-I)$ by $Q$. Set $\tau=xy=\alpha^2-\beta^2\le0$.

For this four-space, with wedges implicit in products of vectors, define five orthonormal vectors in its full exterior algebra in the Darboux auxiliary metric,
$$
 f=(a_1a_2+b_1b_2)/\sqrt2,\quad
 g_0=(a_1a_2-b_1b_2)/\sqrt2,\quad
 z_-=1,\quad z=(a_1b_1+a_2b_2)/\sqrt2,\quad
 z_+=(a_1b_1+a_2b_2)^2/2.
$$
Write $V=\langle z_-,z,z_+\rangle$. In degrees $0,2,4$ multiply the local exterior operator by $\tau,1,1/\tau$, respectively, initially for $0<s<1$. These factors multiply to one on the total middle degree, where the number of degree-zero cells equals the number of degree-four cells. The normalized operator is polynomial there and extends to the endpoints since its degree-four entry is $\tau^2/\tau=\tau$.

The five-dimensional subspace is invariant under the normalized local operator. In the order $(f,g_0,V)$, its matrix is
$$
 M=
 \begin{pmatrix}
 F&G&Pz^T\\ G&H_0&Rz^T\\ -Pz&-Rz&\tau I_V-2d^2zz^T
 \end{pmatrix},                                                    \tag{3}
$$
where
$$
 F=\alpha^2+\beta^2(h^2+c^2),\quad H_0=\alpha^2+\beta^2,
 \quad G=2\alpha\beta h,\quad P=2\beta h d,\quad R=2\alpha d .
$$
For a sign check put $a=\alpha+\beta h$, $b=\alpha-\beta h$. The coefficient of $z$ in the image of $a_1a_2$ is $-\sqrt2 ad$ and that in the image of $b_1b_2$ is $\sqrt2 bd$. Their reverse coefficients have opposite signs. The coefficient from $z$ to itself is $ab-d^2=\tau-2d^2$.

## Projecting by rotations

Complexify the auxiliary Euclidean spaces using their induced Hermitian metrics. Exterior multiplication by the Darboux bivector $a_1b_1+a_2b_2$ kills both $f,g_0$ and takes
$z_-\mapsto\sqrt2 z\mapsto 2z_+\mapsto0$. Its adjoint, contraction, reverses that chain. Thus $f,g_0$ are trivial representations of the Lefschetz $\mathrm{SU}(2)$, and $V$ is the vector representation of $\mathrm{SO}(3)$ via the double cover. Explicitly the complex orthonormal basis
$$
               z,\qquad (z_--z_+)/\sqrt2,\qquad
                 i(z_-+z_+)/\sqrt2
$$
identifies the invariant metric tensor with
$\delta=z\otimes z-z_-\otimes z_+-z_+\otimes z_-$.
For example the skew-Hermitian generators given by the difference and $i$ times the sum of raising and lowering act by real rotations in this basis. On the tensor product of the cells the global raising and lowering operators are sums of the local ones. Every invariant has weight zero, i.e. total middle degree. Conversely a vector of that degree killed by contraction is also killed by raising, by the zero commutator on the middle degree and adjointness. Hence on this tensor product $\Pi$ in middle degree is the average over simultaneous rotations. All that is needed here is invariance of the indicated local subspace under both raising and lowering. The global orthogonal projection restricts to the corresponding projection on this tensor product.

Use a formal diagram for each assignment of scalar labels $f$ or $g_0$ to some cells, with the remaining cells partitioned into disjoint pairs, each pair carrying the tensor $\delta$. All these tensors are invariant. Let $\mathcal U$ be their span, fixed independently of $s$. We do not assume independence. The transfer $K_s$ on these tensors applies (3) at each cell and averages over the rotations. This operation preserves $\mathcal U$. To see what it does, expand the vector-to-vector block into $\tau I$ and $-2d^2zz^T$. On an input pair, a contraction with $z^T$ at one end leaves $z$ at the other end, and contractions at both ends leave the scalar one. Two identity operations leave the pair intact. The remaining free output vector legs are copies of $z$. The rotational average of an odd number of them vanishes. The average of $2j$ is
$$
         \frac{1}{(2j+1)!!}\sum_{\text{pairings}}\delta^{\otimes j},
$$
where the factors are put in the indicated positions. For a proof, the scalar moment against $w^{\otimes 2j}$ is $\|w\|^{2j}/(2j+1)$ by uniform spherical measure in dimension three. The expression on the right gives the same moment by the count of pairings, and polarization proves the claim. This computes a matrix on formal diagrams intertwining with $K_s$ by the map taking the diagrams to their tensors.

## A simple positive eigenvalue through the midpoint

For $0\le s<1/2$ keep the displayed basis. For $1/2<s\le1$ replace $g_0$ by $-g_0$ at every site. In both cases $G,R$ in that basis have positive sign, as do $F,H_0,P$. In (3) each term with outgoing vector leg has a negative or zero prefactor, including each of the two vector-to-vector terms. The other prefactors are positive. As the surviving outputs have even numbers of vector legs, all coefficients in the formal diagram expansion are nonnegative. They are in fact strictly positive. To produce any prescribed output from any input, use the $-2d^2zz^T$ term at every vector-to-vector site. Every input pair then contracts to one and every desired output pairing occurs with strictly positive coefficient. The inequality $d>0$ at every site is used here.

Perron–Frobenius gives a simple strictly dominant positive eigenvalue on the formal diagrams. It survives the quotient onto $\mathcal U$: the tensor product of the local functionals taking both scalar labels to one and acting on vectors by $z^T$ takes value one on every diagram. Thus the positive eigenvector maps to a nonzero vector. In a quotient by an invariant kernel algebraic multiplicities cannot increase, so the eigenvalue is simple and strictly dominant in the actual invariant subspace.

At $s=1/2$ a site with $g_0$ must remain so, with coefficient $H_0=\beta^2$. Fixing the set of such sites splits the formal matrix into blocks. Each block is strictly positive by the same construction on its remaining sites, including the one-dimensional case. The block with no $g_0$ has strictly larger spectral radius than every other block. Indeed extending the diagrams of a block with nonempty fixed set $S$ by changing every $g_0$ there to $f$ gives a principal submatrix of the no-$g_0$ block equal to the original block multiplied by
$$
                      \prod_{j\in S} F_j/H_0 >1.
$$
The equality holds because sites carrying $f$ in the input and output contribute exactly their scalar $F_j$. The strict inequality uses $c_j>0$. Monotonicity of the spectral radius for nonnegative matrices gives the comparison. The same functional argument passes the dominant eigenvalue to $\mathcal U$.

In a fixed basis of $\mathcal U$ the matrix is polynomial in $s$, regardless of the signs used to certify positivity. At every point the strictly dominant eigenvalue is real, positive and simple. By the simple-root implicit function theorem these local analytic roots glue to the required function in (1). This proves the claimed identity of distinguished factors.

## Scope of the argument

This application only needs simplicity in the fixed subspace $\mathcal U$. In particular the proof does not claim that all roots of the full pencil are simple or that its dihedral invariant block is irreducible. The nonnegative matrix is on formal diagrams for this specific path. No inference about all the other Schur coefficients follows from that path alone.
