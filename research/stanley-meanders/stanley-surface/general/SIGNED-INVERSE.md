# The ordinary and signed sums of the inverse connected matrix

Let $A_{uv}$ indicate a connected overlay of noncrossing perfect matchings on $2n$ labelled cyclic sites. Write $e_u=1$, and $s_u=\operatorname{sgn}(\sigma_u)$, where $2j$ is matched to $2\sigma_u(j)+1$. For every $n\ge2$,
$$ e^TA^{-1}e=\frac{2(2^n-1)}{n+1},\qquad
 e^TA^{-1}s=\begin{cases}2/(n+1)&n\text{ odd},\\0&n\text{ even},\end{cases}\qquad
 s^TA^{-1}s=(-1)^{n-1}e^TA^{-1}e.$$
For odd $n$, $A$ preserves the positive and negative matching-sign subspaces. The sums of all entries of the two inverse restrictions there are $(2^n-1+1)/(n+1)$ and $(2^n-1-1)/(n+1)$, respectively. These are bilinear identities for the actual inverse. The mixed sum alone makes no assertion about equality of factor labels at two specializations.

## Primitive wedges and the inverse Gram pairing

Put $r=n-1$, $W=\{x\in\mathbb R^n:\sum x_i=0\}$ and $E=W_e\oplus W_o$, the even and odd copies with identical numerical vertex indices. The indefinite inner product on $E$ has matrix $g=\operatorname{diag}(I,-I)$ in corresponding Euclidean orthonormal frames. Denote by $[\cdot,\cdot]_g$ its induced determinant pairing on every exterior power. Let $U=f_1\wedge\cdots\wedge f_r$ be an arbitrary oriented Euclidean unit volume on $W_e$; choose independently an oriented Euclidean unit volume $V$ of $W_o$. The sign $\eta=\pm1$ is the pairing of $V$ with the identical-index copy of $U$, using the Euclidean metric. Let $P_u f_j$ be the image in $W_o$ under the matching's permutation of the coordinates, taking the $j$th standard coordinate vector to the $\sigma_u(j)$th one. Define
$$w_u=\bigwedge_{a=1}^r(f_a+P_u f_a).$$
The determinant of $I-P_u^TP_v$ on $W_e$ is $n$ for a single $n$-cycle and zero for any other cycle type: in the first case its characteristic factor at $1$ is $(1+x+\cdots+x^{n-1})|_{x=1}$, and in the second case there is a fixed vector in $W_e$. Thus
$$[w_u,w_v]_g=nA_{uv},\qquad [U,w_u]_g=1,\qquad [V,w_u]_g=(-1)^r\eta s_u.$$
Here $\det P_u$ on $W$ relative to identical frames is $s_u$ because the full permutation fixes the constant line.

On the full $2n$ sites put $\Omega_{ij}=(-1)^{i+j}\operatorname{sgn}(j-i)$, restricted henceforth to $E$. Each graph wedge $w_u$ is annihilated by $\Lambda=\iota_\Omega$, contraction with this two-form. Indeed its graph space is contained in the span of $e_i+e_j$ over the chords of $u$. Two chord vectors pair to zero for disjoint or nested chords by cancellation of the opposite endpoint parities in the displayed formula for $\Omega$. The wedges $w_u$ are linearly independent. Wedging with the fixed even-plus-odd constant vector extends them to multiples of the corresponding wedges of all $n$ original chord vectors, one per chord. Arrays of the supporting coordinate subsets of these extended wedges have distinct lexicographically least elements, consisting of the left endpoints. These sets recover the matching by the parenthesis stack. Sorting them produces a triangular minor with nonzero diagonal. [Earlier exterior construction](../../stanley-eight/all-order-hook.md)

Write $D$ for the orthogonal compression to $W$ of the $n$-by-$n$ matrix $\operatorname{sgn}(j-i)$, using identical-index coordinates on both copies. Comparing even and odd site indices gives
$$\Omega=\begin{pmatrix}D&-D-I\\-D+I&D\end{pmatrix},\qquad (g\Omega)^2=I.$$
In particular $\Omega$ is nondegenerate. In a Darboux basis with $\Omega(a_i,b_i)=1$ let $L$ be exterior multiplication by $\sum_{i=1}^r a_i\wedge b_i$; its coefficient bivector is $-\Omega^{-1}$. On degree $j$, the commutator $[\Lambda,L]=(r-j)I$ follows by testing the four cases of an empty, singly or doubly occupied pair $a_i,b_i$ in each basis monomial. In the auxiliary Euclidean metric making this Darboux basis orthonormal, $L$ and $\Lambda$ are adjoints. Hence $L$ is injective on degree $j<r$, since $\|Lx\|^2=\|\Lambda x\|^2+(r-j)\|x\|^2$. Its transpose $\Lambda$ at degree $r$ is therefore onto degree $r-2$ (zero target if $r=1$). The primitive middle space $\mathcal P=\ker\Lambda$ has dimension $\binom{2r}{r}-\binom{2r}{r-2}=C_n$. The independent graph wedges form its basis.

Now take the adjoint of $\Lambda$ in the actual indefinite metric $g$. This is exterior multiplication $L_g$ by the bivector having matrix $g\Omega g$ in the block Euclidean coordinates, since the adjoint raises the two indices with $g^{-1}=g$. From $(g\Omega)^2=I$ we get $g\Omega g=\Omega^{-1}$ and $L_g=-L$. The $g$-self-adjoint projection onto $\mathcal P$ on middle degree is
$$\Pi=\sum_{j=0}^{\lfloor r/2\rfloor}\frac{L_g^j\Lambda^j}{j!(j+1)!} .$$
Indeed replacing $L_g$ by $-L$ gives the alternating sum. On a vector of degree $r-2j$, the commutator with $L^j$ is $j(j+1)L^{j-1}$. Hence consecutive terms cancel in $\Lambda\Pi$ and $\Lambda\Pi=0$. On $\ker\Lambda$ the map is the identity. Each summand is self-adjoint for $g$. This proves that $\mathcal P$ and its perpendicular complement form a nondegenerate direct sum. In particular its Gram matrix $nA$ in the given basis is invertible. This also supplies an elementary nonsingularity proof for the connected matrix used here.

For arbitrary middle wedges $X,Y$, write $z_X=([w_u,X]_g)_u$. Expanding the projection into the graph basis yields
$$[X,\Pi Y]_g=z_X^T(nA)^{-1}z_Y=\sum_{j=0}^{\lfloor r/2\rfloor}\frac{[\Lambda^j X,\Lambda^jY]_g}{j!(j+1)!}.$$
The factor $n$ on the left Gram matrix comes from $[w_u,w_v]_g=nA_{uv}$; hence the ordinary inverse sum is $n[U,\Pi U]_g$ and the mixed inverse sum is $n(-1)^r\eta[U,\Pi V]_g$.

## Evaluating the two contractions

The restriction of $\Omega$ to either copy of $W$ has the same skew matrix $D$ in identical frames. For $z^n=1$, $z\ne1$, the projected vector $(1,z,\ldots,z^{n-1})$ has $D$-eigenvalue $(1+z)/(1-z)$: the unprojected sum in row $i$ is $z^i(1+z)/(1-z)-2/(1-z)$, and the constant term is removed. Thus in an orthogonal real basis $D$ has two-dimensional skew pairs of singular values $|\cot(\pi k/n)|$, $1\le k<n/2$, and a zero direction when $n$ is even. Set $c_k=\cot^2(\pi k/n)$. Expanding the contractions of the entire even volume in that basis, each $j$-set of pairs is removed in $j!$ orders with the same sign. The residual wedges are orthogonal unit vectors with positive $g$-norm. Consequently
$$\frac{[\Lambda^j U,\Lambda^j U]_g}{(j!)^2}=e_j((c_k)_k),$$
where $e_j$ on the right is the elementary symmetric polynomial. The generating polynomial of these numbers is
$$\prod_{1\le k<n/2}(1+c_k x)=\frac{(1+\sqrt x)^n-(1-\sqrt x)^n}{2n\sqrt x}.$$
Indeed both sides are polynomials of degree $\lfloor(n-1)/2\rfloor$ of constant term 1; setting $\sqrt x=i\tan(\pi k/n)$ gives all their distinct common roots. Integrating over $0\le x\le1$ with $z=\sqrt x$ therefore gives
$$n[U,\Pi U]_g=n\sum_j\frac{e_j((c_k)_k)}{j+1}=
\int_0^1((1+z)^n-(1-z)^n)\,dz=\frac{2(2^n-1)}{n+1}.$$

For the mixed pairing $\Lambda^j U$ and $\Lambda^j V$ have respectively only even and only odd factors. If $r-2j>0$, their $g$-pairing is zero. When $r=2m$ the final scalar contractions give
$$ \frac{[\Lambda^m U,\Lambda^m V]_g}{(m!)^2}=\eta\det D=\eta\prod_k c_k=\frac{\eta}{n}.$$
Here the two Pfaffians have relative sign $\eta$; the top coefficient of the generating polynomial is $1/n$ for $n$ odd. Multiplying by $n(-1)^r\eta/(m+1)$ proves the mixed formula. Changes of either oriented volume independently multiply both $\eta$ and the mixed scalar by the same sign, so all four orientation choices give the same answer. The third identity follows from $SAS=(-1)^{n-1}A$ for $S_{u,u}=s_u$. For odd $n$, applying the ordinary and mixed formulas to $(e\pm s)/2$ gives the stated inverse sums on the two sign subspaces.
