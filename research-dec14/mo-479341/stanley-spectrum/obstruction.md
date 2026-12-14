# Stable character pencils with invertible connected coefficient can still split badly

Here is a limit of a general proof strategy. It is not a counterexample for the noncrossing matching matrix.

In degree four write $u=p_1^4$, $v=p_1^2 p_2$, $w=p_2^2$, $x=p_1p_3$, $z=p_4$. First regard these five coordinates as linear forms in independent Schur variables by the character table of $S_4$. Consider the two by two matrix
$$
 M=(3u-w+4x+4z)I+
 \begin{pmatrix}u-w&2v\\2v&w-u\end{pmatrix}.
$$
The following rows give its three coordinates in the two scalar matrices $I,\operatorname{diag}(1,-1)$ and the symmetric exchange matrix.
$$
 \begin{array}{c|rrr}
 \lambda &3u-w+4x+4z&u-w&2v\\\hline
 4&10&0&2\\
 31&6&4&2\\
 22&0&0&0\\
 211&14&4&-2\\
 1111&2&0&-2
 \end{array}
$$
In each row the first entry is at least the Euclidean norm of the last two. Thus every Schur coefficient matrix is positive semidefinite. The $u$ coefficient is $\operatorname{diag}(4,2)$, which can be made the identity by congruence, and the connected coefficient of $z$ is the invertible $4I$. In independent Schur variables the determinant is real stable by positive definiteness of the matrix imaginary part on upper half-planes. It is even absolutely irreducible, being a quadratic of rank three.

After power-sum specialization, $v^2=uw$ gives
$$
            \det M=8(u+x+z)(u-w+2x+2z).
$$
Both factors are monic integral in $p_1$ and irreducible over $\mathbb C$ by linearity in $p_4$ with nonzero constant leading coefficient. The second has coefficient $-2$ at $s_{22}$. A direct sum with $\omega M$ restores the convention that the sign involution conjugates the matrix by a constant orthogonal involution.

The two-letter specialization of the second factor is $2(t+1)^2(2t^2-t+2)$ at $(t,1)$. The quadratic roots satisfy $t+t^{-1}=1/2$, impossible for a root of unity by algebraic integrality. The genuine two-letter determinant theorem excludes this example. Hence the obstruction only rules out arguments from stability, top-weight and connected invertibility, integral monicity and sign symmetry alone. Additional structure specific to the noncrossing family is necessary for that approach.
