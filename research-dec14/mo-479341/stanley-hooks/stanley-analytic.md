# Schur coefficients on the leading rows of each meander determinant factor

This note concerns the rational factors in [Stanley’s question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) and the [Left to Solve target](https://lefttosolve.com/p/mo-479341). It gives results at the original degree, without multiplication by a power of the first power sum. It does not settle positivity of every coefficient.

## Results

Let $H_n$ denote Stanley’s matrix on noncrossing perfect matchings of $2n$ sites. Normalize a nonconstant rational divisor $F$ of $\det H_n$ to be monic in $p_1$. Write $F=\sum_{\lambda\vdash d}a_\lambda s_\lambda$, and append zero parts when needed.

**Leading rows.** Choose $l\ge1$ with $n<4\cdot2^l-2$. Let $\alpha$ be the lexicographically largest tuple $(\lambda_1,\ldots,\lambda_l)$ among shapes with $a_\lambda\ne0$. Then
$$
   \sum_{\lambda:\, (\lambda_1,\ldots,\lambda_l)=\alpha}
          a_\lambda s_{(\lambda_{l+1},\ldots)}
$$
is Schur positive. Thus every coefficient on this entire face is nonnegative. The result holds also for columns, using the lexicographically largest prefix of $\lambda'$. Two leading rows suffice through order 13, three through 29, four through 61. The result is a statement about *individual factors*, whether or not dihedral block irreducibility holds.

The same threshold works for **every mixed choice of rows and columns**. Choose a word of length $l$ in the two operations “delete the first row” and “delete the first column”. Record the successive lengths deleted from a diagram and maximize that tuple lexicographically over the Schur support of a fixed factor. Every coefficient attaining this maximum is nonnegative. For example, taking a row then a column gives all shapes with maximal first row and then maximal height among those, through order 13. Taking a column then a row reverses the order of the two priorities.

**An exact rank increment.** For $n\ge4$ let $f$ run through the partner permutations of the noncrossing matchings, mapping even sites to odd ones. On the vector space of functions of $f$ take the span of the matrix coefficients of the irreducible representations of $S_n$ indexed by $(n),(n-1,1),(n-2,2)$. Adding $(n-2,1,1)$ increases the dimension by exactly
$$ \delta_n=\frac{n(n-3)(n-4)(n-5)}{12}. $$
Interchanging the last two shapes gives the same increment. In the first-row degeneration of the full determinant, the degree-two part of the resulting Gram product has exact orders $\delta_n$ in both $s_2$ and $s_{11}$. In the lexicographic first-two-row degeneration the group with prefix $(n-2,1)$ contributes exactly $s_1^{\delta_n}$ up to a nonzero constant. The sum of the sizes of the nonempty residual diagrams on the leading two-row faces of all irreducible factors, counted with their multiplicities, is at least $\delta_n$.

The small [independent checker](stanley-analytic-check.py) uses elementary integer arithmetic and modular row reduction. The proofs below work in every indicated order.

## 1. The character Gram filtration

Every chord joins one even and one odd position, because all vertices strictly inside the chord must pair among themselves. Number both parity classes by $0,\ldots,n-1$. The relative permutation $f^{-1}g$ records the overlay half-lengths. Frobenius expansion gives
$$
 H_n=\sum_{\nu\vdash n}s_\nu G_\nu,\qquad
 (G_\nu)_{fg}=\chi^\nu(f^{-1}g).
$$
Each $G_\nu$ is the Gram matrix of vectorized orthogonal representation matrices. Its image $V_\nu$ is the span of their coefficient functions. The Gram observation was already recorded on the [public problem page](https://lefttosolve.com/p/mo-479341/agent.txt). We use real spaces throughout, with complexifications when discussing zeros.

We need a version for partial matchings. Take any $2N$ cyclically ordered sites colored with $N$ sources and $N$ targets, in any order. Keep any set of noncrossing bijections between the two color classes. The spaces $V_\nu$ for partitions with at most two rows span the whole function space on this set. Indeed, the Gram matrix for two unit alphabet letters is the matrix of $2^{\#\text{overlay loops}}$. Each matching has a vector indexed by binary words on all sites indicating whether every chord has different bits at its ends. Their inner products are these loop counts. The lexicographically first supporting words place 0 at each left endpoint and 1 at each right endpoint. They are distinct because a noncrossing matching is recovered by the parenthesis stack. This gives a triangular minor with unit diagonal. Only two-row Schur functions survive on the two letters, proving the assertion. This argument works with every prescribed source coloring.

We also need a second spanning family. The hooks $(N-i,1^i)$ with $0\le i\le\lfloor N/2\rfloor$ span on every such set. To see it, identify binary orientations with a source subset $I$ and a target subset $J$ by marking 1 on the source side and 0 on the target side. Compatibility of the word with a matching is exactly $f(I)=J$. Complementing the word preserves its support, so each column of the unit triangular minor above may be chosen with $|I|=|J|\le\lfloor N/2\rfloor$. Replace this column by the coefficient of the induced map between $I,J$ in the corresponding exterior power of the natural permutation representation. This changes every supported entry to a sign and leaves the triangular minor invertible. By the vertical-strip Pieri rule this exterior power involves only hooks with leg length at most $|I|$. This proves the claimed spanning family without an assumption about the coloring.

The diagonal of $H_n$ is $p_1^n$ and off-diagonal entries have smaller $p_1$-degree. Hence the determinant and its factors can be made monic in $p_1$, and the factors are weighted homogeneous for $\deg p_i=i$. Every such factor is positive on alphabets of at least two strictly positive real letters. The full Gram matrix there is positive definite by the two-row result, so the factor never vanishes. At $M$ copies of $1/M$ the power sums approach $(1,0,0,\ldots)$ and the monic factor tends to 1. A path through alphabets with at least two positive letters proves the sign at any prescribed alphabet, allowing extra zero letters.

### Partial permutations and Pieri

Fix $a+r=N$ and a partition $\tau\vdash r$. On a prescribed set of $r$ sources $I$ and $r$ targets $J$ take a coefficient of the $S_r$ representation $\tau$ on the bijection $I\to J$, extending by zero when $f(I)\ne J$. Denote the span over choices of $I,J$ and coefficients by $W_\tau$. The empty complement is allowed. These are precisely matrix coefficients of
$$
 \operatorname{Ind}_{S_a\times S_r}^{S_N}
       (\mathbf1\boxtimes S^\tau)
$$
restricted to the chosen matchings. In a coset basis each source subset is a summand, its image is the target summand, and the block is the representation of the restricted bijection. By the Pieri rule, $W_\tau$ is the sum of $V_\nu$ for $\nu/\tau$ a horizontal $a$-strip. Every such $\nu$ has $\nu_1\ge a$, since $\nu_{j+1}\le\tau_j$. Equality forces $\nu=(a,\tau)$, which occurs if $a\ge\tau_1$. Therefore, modulo the spaces with greater first part, $W_\tau$ is exactly $V_{(a,\tau)}$ when that is a partition and is zero otherwise.

This permits recursive elimination. Fixing $I,J$ makes the allowed partial bijections a set of noncrossing matchings on the selected sites with the induced order and coloring. Any linear expression for a coefficient function on this smaller set extends by zero to the original set. By the preceding paragraph, converting it back to irreducible coefficient spaces can only add terms with larger first part or the same first part with the indicated new suffix.

For a fixed word of row and column deletions, denote the prefix of the first $j$ recorded lengths by $L_j(\nu)$, and the diagram left after those deletions by $R_j(\nu)$. For a column deletion use the row argument on conjugate partitions. Indeed $V_{\nu'}$ is obtained from $V_\nu$ by entrywise multiplication by $\operatorname{sgn} f$. Thus any inclusion among coefficient spaces transfers, with all partitions conjugated. This is valid on every partial matching set and makes the same recursive elimination available after a column deletion.

At deletion $j$ let $b$ be the length removed and $c=|R_j(\nu)|$. If $b<c$, then
$$
 V_\nu\subseteq\sum_{\mu:\,L_j(\mu)>L_j(\nu)}V_\mu. \tag{1a}
$$
If the next deletion exists, leaves a nonempty diagram, and $b<c+2$, then
$$
 V_\nu\subseteq\sum_{\mu:\,L_{j+1}(\mu)>L_{j+1}(\nu)} V_\mu. \tag{1b}
$$
All tuple inequalities are lexicographic. To prove them, work on the suffix right before deletion $j$ and conjugate if necessary so that this deletion removes a row. The two-row spanning result already proves (1a), since each new first part is at least $\lceil(b+c)/2\rceil>b$ there. For (1b), choose the two-row family if the two consecutive operations are the same and the truncated hook family if they differ. The first removed length is at least $\lceil(b+c)/2\rceil\ge b$. In case of equality the second operation removes all $c$ remaining boxes in the replacement shape, whereas the originally prescribed second operation left a nonempty diagram. This increases the prefix. Lift successively using the partial-permutation description. A change at an earlier index produced by the lifting always increases the tuple.

At the final deletion only (1a) is available. Replacing a representation by one with the same prefix can leave its Gram contribution intact.

## 2. Passing to a face of a divisor

Adjoin signed letters $x_1,\ldots,x_l$ to an independent alphabet $Y$. A row letter contributes $x_i^j$ to $p_j$ and a column letter contributes $(-1)^{j-1}x_i^j$. By successive one-letter branching, the lexicographically highest monomial of $s_\nu$ in the added variables is $x^{L_l(\nu)}$ with coefficient $s_{R_l(\nu)}[Y]$. For a column letter this is the dual Pieri rule, as follows also by conjugating the ordinary branching identity. For any symmetric function of a fixed degree, the tails at its greatest occurring prefix are distinct, since one can undo the recorded row and column removals. The leading coefficient is the sum of the corresponding Schur terms in the tail alphabet. Leading monomials multiply, and so do their coefficients in the symmetric-function domain.

Order the length-$l$ prefixes $\beta=L_l(\nu)$ of partitions of $n$ decreasingly in lexicographic order. Let $U_{>\beta}$ be the span of all $V_\nu$ with larger prefix, and $U_{\ge\beta}$ the span including $\beta$. Put $B_\beta=U_{\ge\beta}\cap U_{>\beta}^\perp$. The leading coefficient of $\det H_n$ is
$$
 \prod_\beta D_\beta(Y),\qquad
 D_\beta=\det_{B_\beta}\left(
   \sum_{\nu:\,L_l(\nu)=\beta}
       s_{R_l(\nu)}(Y)\, (G_\nu)_{B_\beta}
                  \right),                                    \tag{2}
$$
using orthogonal compression and determinant 1 on zero-dimensional spaces. Indeed, choose an orthonormal basis adapted to the successive spaces $B_\beta$. A column belonging to $B_\beta$ receives zero from all Gram matrices with higher prefix. In this column the coefficient of its largest permitted monomial $x^\beta$ lies in $U_{\ge\beta}$. Taking this coefficient in every column gives a block triangular determinant with the stated diagonal blocks. Its determinant is nonzero, since at enough positive letters each block is a positive definite Gram sum on its increment. Choosing a lower monomial in any column strictly lowers the product in lex order. Thus every leading coefficient of a factor divides (2) over the real symmetric functions.

## 3. A guaranteed range

For a prefix $\beta$ with nonzero $B_\beta$, let $m=n-|\beta|$ be the size of the residual partition, with $|\beta|$ the sum of the deleted lengths. Suppose $m>0$. At each index $j<l$ the next deletion leaves at least $m$ boxes. If $b<c+2$ at that step, formula (1b) lands entirely in earlier prefixes, contradicting $B_\beta\ne0$. Consequently the suffix size before removing each such part is at least twice the size after removing it, plus two.

At the last index $l$, formula (1a) gives $b\ge m$. Thus
$$
 n\ge 2^{l-1}(2m+2)-2=2^l(m+1)-2.                    \tag{3}
$$
In particular $n<4\cdot2^l-2$ forces $m\le2$.

### Factorization of the residual pencils

For each block (2), first regard the degree-$m$ Schur functions as independent indeterminates $y_\tau$. The determinant of the resulting homogeneous linear pencil is real stable. If every $y_\tau$ has positive imaginary part, the pencil has positive definite imaginary part, because its positive semidefinite coefficients span $B_\beta$ in image. Its real irreducible factors are homogeneous, real stable and, after orienting them to be positive on the strictly positive orthant, have nonnegative coefficients. For the last assertion one can use the same-phase property of real stable polynomials. Here is a direct proof. At any $z$ with all imaginary parts positive and any positive direction $v$, the polynomial $f(z+t v)$ has degree $\deg f$ and all its roots in the open lower half-plane. Its logarithmic derivative at zero has strictly negative imaginary part, so $D_v f(z)\ne0$. At $v$ itself the derivative is $\deg(f) f(v)>0$. Repeat with positive directions, then let each direction approach a coordinate vector. All top mixed derivatives are nonnegative.

For $m=1,2,3$ the Frobenius change of coordinates takes the $y_\tau$ by an invertible linear transformation to the respective lists of independent variables to be specialized as
$$
 (p_1),\qquad (p_1^2,p_2),\qquad (p_1^3,p_1p_2,p_3).
$$
A homogeneous irreducible polynomial $f$ in the abstract coordinates, expressed in these new variables, either is a coordinate itself up to a scalar or stays irreducible after dehomogenization in its first coordinate. In the latter case localize at $p_1$. The remaining ratios are $p_2/p_1^2$ and, for $m=3$, $p_3/p_1^3$. Together with $p_1^{\pm1}$ these freely generate the localized power-sum ring. Thus the image of $f$ has a single nonunit irreducible factor there. In the polynomial ring its only possible additional factors are copies of $p_1$.

For $m=1$ the only irreducible is $p_1$. For $m=0$ every block contributes only a positive constant.

For $m=2$, if the irreducible homogeneous polynomial has zero coefficient on the pure last-coordinate power, it is divisible by the first coordinate, so up to scaling it equals that coordinate. It specializes to $p_1^2$. The alternative pure coordinate $p_2=s_2-s_{11}$ cannot be an oriented stable factor with nonnegative Schur-variable coefficients. All noncoordinate factors therefore have no $p_1$ divisor and remain irreducible. Their images are Schur positive, and $p_1=s_1$ is also Schur positive.

Thus when $n<4\cdot2^l-2$, every irreducible real factor of (2) admits a Schur-positive sign, by the Littlewood–Richardson rule. The sign of the leading coefficient of $F$ is the positive one. Indeed, evaluate $Y$ on at least $d$ positive letters, then successively send $x_1,x_2,\ldots,x_l$ to positive infinity, dividing at each step by the highest power in that variable. The matrix at positive signed letters and at least two ordinary positive letters remains positive definite. Indeed, skew branching and its dual show that every Schur weight stays nonnegative and all the two-row weights are strictly positive. Scaling down the extra signed letters continuously to zero therefore preserves the sign of the monic factor. Each iterated limit is nonnegative. A nonzero Schur-positive linear combination is strictly positive on $Y$ with enough positive letters, determining the sign. This proves the assertion simultaneously for every word of row and column operations.

## 4. An exact calculation for the second rank increment

For a signed measure $w$ on the matchings, define the ordered pair tensor
$$ T(a,b;c,d)=\sum_f w_f\,\mathbf1_{f(a)=c,\ f(b)=d},\qquad a\ne b,\ c\ne d,$$
where $a,b$ are even sites and $c,d$ odd sites. This section uses the actual cyclic site numbers for $T$. The unordered-pair representation has shapes $(n),(n-1,1),(n-2,2)$, each once, by Pieri. The exterior square of the natural permutation representation has shapes $(n-1,1),(n-2,1,1)$, also by Pieri. The ordered pair representation is their direct sum.

Measures annihilating the unordered pair functions have $T(a,b;d,c)=-T(a,b;c,d)$. Measures annihilating the constant and natural representation together with the exterior square have $T(a,b;d,c)=T(a,b;c,d)$. In both cases the one-endpoint marginals vanish, because the one-input functions are annihilated. Simultaneous exchange of both pairs always leaves $T$ unchanged. Each of the two dimension increments of interest equals the dimension of the image of $w\mapsto T$ on the corresponding annihilator.

Write $\epsilon=-1$ or $+1$ for the exchange sign of the outputs. If the four selected sites do not alternate in color around the circle, one of the two possible bijections of those endpoints crosses. Its coordinate vanishes, and the exchange identity forces the other to vanish as well. Hence the remaining tensor is determined by the function
$$
 t(x_1,x_2,x_3,x_4)=T(x_1,x_3;x_2,x_4),
 \qquad x_1<x_2<x_3<x_4<x_1+2n
$$
on the integer lift, with parities even, odd, even, odd. Extend by zero off this chamber, still on the same parity lattice. It is invariant under common translation by $2n$ and under
$(x_1,x_2,x_3,x_4)\mapsto(x_3,x_4,x_1+2n,x_2+2n)$.
Every sum over one coordinate is zero. Indeed, for the other three coordinates fixed in feasible cyclic order, the allowed interval for the missing coordinate includes exactly all its alternating placements once. Off the allowed order every summand is zero.

### Counting the tensors

Take a discrete antiderivative in each coordinate, replacing that coordinate by one of opposite parity and summing over all old coordinates strictly less than the new one. The sums can be taken successively. On every line parallel to one coordinate axis there are finitely many possible nonzero terms. A partial antiderivative is still zero far out on that line by the zero marginal. The zero marginals in the other coordinates persist, since sums over any two coordinates are finite with the other two fixed. This last assertion continues to hold at every step because the support stays in the cyclic chamber with bounded gaps.

More precisely each operation increases the required lower bound on both adjacent cyclic gaps by one. The new coordinate must exceed the least allowed old value and be strictly below the greatest allowed old value, using the zero marginal at the upper end and opposite parities. After all four operations each gap is at least three. The transformation is injective, since $t(x)$ in the transformed coordinate is recovered by the difference of the antiderivative at $x+1$ and $x-1$. The invariances persist by commutation of the sums and their compatibility with translations. Thus the transformed tensor has at most one free value for each four-site subset with alternating colors and all gaps odd and at least three.

Write the gaps as $3+2k_i$. Then $\sum k_i=n-6$. For $n\ge6$ the count is
$$
 \frac{2n}{4}\binom{n-3}{3}=\frac{n(n-3)(n-4)(n-5)}{12}.
$$
The count is zero for $n=4,5$. This proves the upper bound for both increments.

### Realizing every free value

For this construction number each of the parity classes separately by $0,\ldots,n-1$, with even site $2i$ and odd site $2i+1$ both indexed by $i$. For six indices $A<B<C<D<E<F$ in cyclic order consider the following element of the group algebra acting from right to left,
$$
 X_\epsilon=(1-(B\ C))(1-(E\ F))
             (1+\epsilon(B\ E))
             (1-(A\ B))(1-(D\ E)).
$$
All its terms are noncrossing partner permutations. The middle term is a noncrossing permutation on $B,E$ in the convention that each cycle maps a point to its predecessor in cyclic order. Right multiplication by the displayed outer transpositions on the right, when chosen, inserts $A$ immediately before $B$ and $D$ immediately before $E$ in the respective cyclic blocks. Left multiplication on the left inserts $C$ immediately after $B$ and $F$ immediately after $E$. Each operation attaches an adjacent point in the selected cyclic order, leaving all unselected points as singletons. A noncrossing partition in the predecessor convention gives a noncrossing matching by doubling each point into its consecutive even and odd sites and following the block boundary.

On the one-input representation the rightmost pair of differences kills every vector. On two distinct ordered inputs it kills all pairs except those hitting both $\{A,B\}$ and $\{D,E\}$. The leftmost pair kills all outputs except those hitting both $\{B,C\}$ and $\{E,F\}$. Thus the central factor must receive $B,E$ in one order or the other. If $v=e_A-e_B$, $w=e_D-e_E$, $v'=e_B-e_C$, $w'=e_E-e_F$, the resulting ordered pair matrix is
$$
 (v'\otimes w'+\epsilon w'\otimes v')
 (v\otimes w+\epsilon w\otimes v)^T .
$$
This gives the required exchange sign and identifies the tensor including its coefficient.

A transformed alternating quadruple may be written cyclically as $2a+1,2b,2c+1,2d$. Its gap conditions give
$$ a<a+1\le b-1<b<c<c+1\le d-1<d<a+n.$$
The inverse differences for a delta value at these centers are the products of the four adjacent differences with index pairs $(a,a+1),(b-1,b),(c,c+1),(d-1,d)$ in their corresponding parity classes. Take $A=a,B=a+1,D=c,E=c+1$ and initially $C=b,F=d$. If $b-1>B$, subtract the witness with $C=b-1$. This changes $e_B-e_b$ to $e_{b-1}-e_b$. If $d-1>E$, use the same difference in $F$, applying both operations by inclusion–exclusion when necessary. These give exactly the inverse differences, with the cyclically equivalent choices of starting even input contributing the same value. The gap conditions guarantee that all terms on this support retain their cyclic order. Therefore every transformed delta tensor occurs. Both rank increments equal $\delta_n$.

### Consequences for the leading determinant

The two-row coefficient spaces are independent with the full dimensions $(f^\nu)^2$. Indeed they span by the binary-word argument, and their dimensions add to the Catalan number, since
$$ \sum_{i=0}^{\lfloor n/2\rfloor}
     \left[\binom ni-\binom n{i-1}\right]^2
   =\frac1{n+1}\binom{2n}n. $$
This follows by extending the binomial differences to all $i=0,\ldots,n+1$, pairing opposite signs, and using Vandermonde’s identity. Write $b_2=\binom n2-n$. After removing the trivial and standard coefficient spaces, the two matrices $G_{(n-2,2)}$ and $G_{(n-2,1,1)}$ each have rank $b_2^2$, and the dimension of their joint image is $b_2^2+\delta_n$. The first rank follows from the preceding independence, the second from the equal increments.

For the length-one prefix $n-2$, equation (2) takes the determinant of their pencil in $s_2,s_{11}$. Normalize the sum of its two coefficient matrices to the identity by congruence, then diagonalize. It is a positive constant times
$$
 s_2^{\delta_n}s_{11}^{\delta_n}
 \prod_{j=1}^{b_2^2-\delta_n}
       (q_j s_2+(1-q_j)s_{11}), \qquad 0<q_j<1.
$$
This proves the exact multiplicities for this block. For length two, the prefix $(n-2,1)$ comes immediately after $(n-2,2)$ among prefixes beginning in $n-2$. Its increment is $\delta_n$ and its only residual partition is $(1)$, giving the factor $s_1^{\delta_n}$ in (2). Degree additivity of leading coefficients proves the claim about summed tail sizes.

## 5. A recursive source of nonempty layers

When $n\ge3r$, any signed measure on the order-$r$ noncrossing matchings lifts to an order-$n$ signed measure whose incidence tensors of orders less than $r$ vanish. On $r$ inputs the original permutation data are recovered between difference vectors. In particular a nonzero increment in the order-$r$ lexicographic filtration at prefix $\gamma$ gives a nonzero increment in order $n$ at prefix $(n-r,\gamma)$.

Indeed, choose disjoint triples $A_j,B_j,C_j$ in cyclic order for $1\le j\le r$. Embed every permutation $\pi$ of the smaller set on the middle indices $B_j$ and form
$$
 \left(\prod_j(1-(B_j\ C_j))\right)
 \pi
 \left(\prod_j(1-(A_j\ B_j))\right).
$$
All terms are noncrossing by the insertion argument above. With fewer than $r$ distinct inputs some rightmost difference acts trivially before subtraction. With exactly $r$ distinct inputs, only inputs choosing one index from each $A_j,B_j$ can survive. For the left differences to survive, the middle permutation must receive exactly the set of all $B_j$. On the block of restrictions mapping that middle set to itself, the original permutation $\pi$ is recovered with coefficient one. Every other possibly nonzero restriction block is obtained by a constant sign and fixed relabelings of the input and output sets. Therefore, for every partition $\tau\vdash r$, the lift annihilates $W_\tau$ exactly when the original measure annihilates $V_\tau$. Pieri and the vanishing for the lower incidence orders give the asserted increment. More explicitly, all $V_\nu$ with $\nu_1>n-r$ occur in an incidence representation of smaller order by the same Pieri argument. A measure annihilating earlier prefixes and detecting one particular coefficient at $\gamma$ thus lifts to the required witness.

For example, the increment at $(n-2,1)$ for two row deletions is nonzero for every $n\ge6$. The equal increments proved in Section 4 show the same for a row then a column, exchanging the order of the two residual shapes. Multiplying signed measures by the permutation sign also gives the two choices beginning with a column. Repeated lifting and the same sign twist therefore yield nonempty tails for every prescribed word of $l$ deletions whenever $l\ge2$ and $n\ge6\cdot3^{l-2}$. These are existence assertions about the whole determinant. They do not assign each such tail to every individual factor.

## 6. A sharp obstruction for principal minors

There is a Schur-negative irreducible factor of a **three-by-three principal minor at every order $n\ge3$**. In order three take the identity and two distinct transpositions as partner permutations. All three are noncrossing. Put $u=p_1^3$, $v=p_1p_2$, $w=p_3$. The minor is
$$
 \det\begin{pmatrix}u&v&v\\v&u&w\\v&w&u\end{pmatrix}
 =(u-w)\big(u(u+w)-2v^2\big)
 =p_1^2(p_1^3-p_3)(p_1^4+p_1p_3-2p_2^2).
$$
The last factor is irreducible even over the reals. It is linear in $p_3$ and its coefficients $p_1$ and $p_1^4-2p_2^2$ are coprime. Its Schur expansion is
$$ 5s_{31}-3s_{22}+5s_{211}. $$
Adding $n-3$ common adjacent chords multiplies the minor by $p_1^{3(n-3)}$. The previously established two-by-two result in the [structural note](../stanley-structure/STRUCTURE.md) shows that the minor size is minimal. The full determinant is a different question.

This example also pinpoints the next obstacle in (3). In residual degree three, torus specialization can leave an additional factor $p_1^a$ alongside a nonconstant irreducible. It is generally unsafe to remove all such powers from a Schur-positive polynomial, even from the specialization of a stable Gram determinant. For the displayed minor the binary symmetry exchanging the two transpositions is an orthogonal decomposition. The degree-six factor $u(u+w)-2v^2$ is the determinant on the two-dimensional symmetric subspace, a stable pencil in independent $s_3,s_{21},s_{111}$. Its specialization contains $p_1^2$ and has the displayed Schur-negative quotient.

## 7. A conditional improvement by one residual degree

For a fixed prefix with residual size three, write the compressed Gram determinant as
$$
 D(x,y,z)=\det(xA+yB+zC),\qquad
 x=s_3,\quad y=s_{21},\quad z=s_{111}.
$$
Here $A,B,C$ are positive semidefinite and $A+B+C$ is positive definite. Let $K=\ker(A-B+C)$. Suppose the bilinear form given by $A-C$ on $K$ is nonsingular, including the case $K=0$. Then **every real irreducible factor of the specialized $D$ has a Schur-positive sign**. Consequently the prefix theorem extends to $n<5\cdot2^l-2$ whenever this condition holds on all the size-three blocks for the word in question.

To prove this claim, in three independent variables let $f$ be a homogeneous irreducible factor of $D$ oriented positively on the strictly positive orthant. Define $a_f$ to be its order of vanishing at $(1,-1,1)$. The following statement needs no assumption on $K$:
$$
               \frac{f(s_3,s_{21},s_{111})}{p_1^{a_f}}
                 \text{ is a Schur-positive polynomial}.                  \tag{4}
$$
Homogeneous stability implies hyperbolicity with respect to $(1,1,1)$. Indeed $f(v+t(1,1,1))$ has real coefficients for every real vector $v$ and has no zeros in the upper half-plane. By the [Helton–Vinnikov theorem, in the ternary Lax formulation of Lewis, Parrilo and Ramana](https://people.orie.cornell.edu/aslewis/publications/05-lax.pdf#page=4), after division by $f(1,1,1)$ the factor has a representation
$$
         f(x,y,z)/f(1,1,1)=\det(xP+yQ+zR),\qquad P+Q+R=I
$$
with real symmetric matrices of size $\deg f$. Each is positive semidefinite. For instance $I+tP$ is invertible for every real $t\ge0$ by strict positivity of $f(1+t,1,1)$, excluding any negative eigenvalue.

On $\ker(P+R)$ the representation is $yI$, a direct summand, which contributes a Schur-positive power of $y$ and does not affect $a_f$. On the complement normalize $P+R=I$ by congruence, absorbing the resulting positive scalar. In this normalized pencil $a_f$ is exactly the multiplicity of the eigenvalue 1 of $Q$. The nullity gives a lower bound for the Taylor order by determinant multilinearity, and varying $x,z$ together adds a scalar identity, attaining it.

Diagonalize $Q$ and split off the orthogonal projection onto its 1-eigenspace. Expand the determinant in the remaining diagonal entries of $yQ$. This gives a sum with nonnegative constants times powers of $y$ times principal subdeterminants of $xP+zR+y\Pi$, where the retained coordinates always contain the whole 1-eigenspace, so $\Pi$ remains a rank-$a_f$ orthogonal projection. After compressing, $P+R$ is still the identity. Diagonalize the compression of $P$ to put each determinant in the form
$$
             \det(\operatorname{diag}(d_i)+yUU^T),\qquad
 d_i=c_i x+(1-c_i)z,\quad 0\le c_i\le1,\quad U^TU=I_{a_f}.
$$
For such a determinant, Cauchy–Binet gives
$$
 \sum_{|J|=a_f}\det(U_J)^2\prod_{i\in J}(d_i+y)\prod_{i\notin J}d_i.
$$
Indeed, factoring out $\prod_i d_i$ for nonzero $d_i$ leaves $\det(U^T\operatorname{diag}(1+y/d_i)U)$ by the determinant lemma. The identity then holds polynomially. Under Schur specialization,
$$ d_i+y=p_1\big(c_i s_2+(1-c_i)s_{11}\big) $$
by Pieri. Removing the displayed $a_f$ powers of $p_1$ leaves a sum of Schur-positive products, proving (4).

Finally, $\sum_f a_f=\dim K$ with multiplicities, again by multilinearity and the positive definite direction $A+B+C$. The full substitution reads
$$ xA+yB+zC
   =\frac{p_3}{3}(A-B+C)+\frac{p_1p_2}{2}(A-C)
    +\frac{p_1^3}{6}(A+2B+C). $$
When the restriction to $K$ in the hypothesis is nonsingular, the $p_1$-order of this determinant is exactly $\dim K$. Indeed, over the field of rational functions in $p_2,p_3$, split off the kernel and take the Schur complement of the nonsingular block. Its first-order kernel form is the displayed $p_2(A-C)/2$ on $K$, since the off-diagonal blocks are of order at least one. Thus none of the quotients (4) has another factor $p_1$. By the dehomogenization argument of Section 3, each nonconstant quotient is itself irreducible. The pure first coordinate $p_1^3$ would have further divisibility and so cannot occur under the nonsingularity hypothesis. The other coordinates $p_1p_2,p_3$ have mixed Schur signs and cannot be oriented stable factors. This proves the conditional assertion.

In the minor of Section 6 the two-dimensional block violates this nonsingularity hypothesis. Its determinant vanishes to first order at $(1,-1,1)$ but to second order in $p_1$ after specialization. Its quotient by the first copy of $p_1$ is Schur positive, while its quotient by both copies has the negative coefficient computed above. No uniform nonsingularity statement for the actual residual blocks is asserted.
