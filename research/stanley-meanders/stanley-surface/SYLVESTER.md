# Crossings between the sign spaces and a same-sign counterexample

The odd-order criterion in [the parity-plane proof](PARITY-PLANE.md) asks for the coefficient of $z^2$ to be nonzero at every singularity of the plane section. This uniform nonvanishing assertion is **false**, already in order five. The surface in that example has an isolated singularity. There is also a single cyclic-vector test for the couplings at all intersections *between* the two sign curves in a sector.

## Opposite signs

On a real signed sector one can use real orthonormal coordinates. On a nonreal rotation eigenspace the antiunitary involution consisting of ordinary complex conjugation followed by the reflection $J$ preserves the eigenspace, commutes with the three matrices and, at odd order, with the sign grading. Its real fixed space supplies real orthonormal coordinates as well. Split these coordinates into the two grades of dimensions $a,b>0$. Put
$$ L=A_+\otimes I_b-I_a\otimes A_-,\qquad M=C_+\otimes I_b-I_a\otimes C_-,\qquad h=\operatorname{vec}(B_{+-}), $$
using ordered index pairs $(i,j)$, so $(u\otimes v)^Th=u^TB_{+-}v$. Assume $L$ is invertible and $L^{-1}h$ is cyclic for $L^{-1}M$. Then all intersections of the two plane curves at $z=0$ have nonzero $z^2$ coefficient, even if an intersection is tangent.

Indeed $L$ invertible excludes a common eigenvalue on $w=0$. On $w=1$ write $t=y$. If $u,v$ are eigenvectors of $tA_++C_+,tA_-+C_-$ with the same eigenvalue $x$, then $a_0=u\otimes v$ satisfies $(tL+M)a_0=0$. By transpose symmetry, $a_0^TL$ is a nonzero left eigenvector of $L^{-1}M$. It cannot annihilate the cyclic input since it would annihilate every Krylov iterate and hence the whole space. Thus $u^TB_{+-}v\ne0$ for every nonzero pair of such eigenvectors. Both eigenspaces have dimension one; otherwise one could choose a nonzero kernel vector annihilating the displayed linear form. The two symmetric adjugates are nonzero multiples of $uu^T,vv^T$, and their trace pairing with the off-diagonal blocks is a nonzero multiple of $(u^TB_{+-}v)^2$. No Hermitian norm argument at a complex intersection is required. This test confines the unexamined plane singularities to the individual sign curves away from the opposite curve. It is sufficient and can require a different projection if $L$ is singular.

In signed orbit coordinates with Gram matrices $D_\pm$ of orbit sizes the product inner product is $D_+\otimes D_-$. The input $h$ has coordinate array $B_{+-}D_-^{-1}$, since pairing its coordinates with $u\otimes v$ gives $u^T D_+B_{+-}v$. Lifting a nonzero determinant of the Krylov matrix from a split prime gives cyclicity in characteristic zero. The [exact checker](sylvester_test.py) yields ranks 8 of 8 and 4 of 4 for the two nonempty signed order-five sectors, and 182 of 182, 12 of 12 and 117 of 117 in the order-seven $(+,+),(+,-),(-,-)$ sectors. The displayed leading direction was inconclusive in the fourth order-seven sector.

## Same sign

At order five, on $(R,J)=(-1,-1)$, put $q=z^2$. Direct matching enumeration gives the exact equation $F=f_+f_-+qg+5q^2$, where
$$ f_+=(x+y)^2-5w^2,\quad f_-=x^2+6xy+4y^2-wx+12wy-11w^2, $$
$$ g=-5(-9w+3x+14y)(-2w+x+y). $$
At $[x:y:z:w]=[-1:1:0:0]$, $f_+$ is a node, $f_-=-1$, and $g=0$. Thus even a successful opposite-sign cyclicity test does not make the nonvanishing sufficient condition uniform. One can verify isolation at this point without invoking the global order-five certificate. Set $y=1,u=x+1,v=w$. The quadratic Taylor polynomial in $(u,v,q)$ of $F$ is
$$ -u^2+5v^2+q(-55u+110v)+5q^2. $$
The implicit function theorem solves $F_u=F_v=0$ for $u(q)=-55q/2+O(q^2)$ and $v(q)=-11q+O(q^2)$. Substitution gives $625q^2/4+O(q^3)$. This is nonzero for all sufficiently small nonzero $q$, so there are no other surface singular points near the node.

More generally, at an ordinary node of the parity-plane section one can solve the two plane gradient equations in $q$, by its nonsingular plane Hessian. The resulting analytic scalar $K(q)$ is identically zero exactly when there is a singular curve through that point: a singular point must satisfy those two plane gradient equations; conversely, along the solved curve the transverse derivative is $2zK'(z^2)$. Establishing isolation uniformly requires controlling this scalar and higher-corank points. Knowing the geometric irreducibility of the surface does not decide either question.
