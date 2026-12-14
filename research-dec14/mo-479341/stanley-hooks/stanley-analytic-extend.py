from pathlib import Path
p=Path(__file__).with_name('stanley-analytic.md')
s=p.read_text()
a=s.index('**An exact rank increment.**')
s=s[:a]+r'''The same threshold works for **every mixed choice of rows and columns**. Choose a word of length $l$ in the two operations “delete the first row” and “delete the first column”. Record the successive lengths deleted from a diagram and maximize that tuple lexicographically over the Schur support of a fixed factor. Every coefficient attaining this maximum is nonnegative. For example, taking a row then a column gives all shapes with maximal first row and then maximal height among those, through order 13. Taking a column then a row reverses the order of the two priorities.

'''+s[a:]
a=s.index('The diagonal of $H_n$')
s=s[:a]+r'''We also need a second spanning family. The hooks $(N-i,1^i)$ with $0\le i\le\lfloor N/2\rfloor$ span on every such set. To see it, identify binary orientations with a source subset $I$ and a target subset $J$ by marking 1 on the source side and 0 on the target side. Compatibility of the word with a matching is exactly $f(I)=J$. Complementing the word preserves its support, so each column of the unit triangular minor above may be chosen with $|I|=|J|\le\lfloor N/2\rfloor$. Replace this column by the coefficient of the induced map between $I,J$ in the corresponding exterior power of the natural permutation representation. This changes every supported entry to a sign and leaves the triangular minor invertible. By the vertical-strip Pieri rule this exterior power involves only hooks with leg length at most $|I|$. This proves the claimed spanning family without an assumption about the coloring.

'''+s[a:]
a=s.index('Consider the following test for a partition')
b=s.index('## 2. Passing to a face',a)
s=s[:a]+r'''For a fixed word of row and column deletions, denote the prefix of the first $j$ recorded lengths by $L_j(\nu)$, and the diagram left after those deletions by $R_j(\nu)$. For a column deletion use the row argument on conjugate partitions. Indeed $V_{\nu'}$ is obtained from $V_\nu$ by entrywise multiplication by $\operatorname{sgn} f$. Thus any inclusion among coefficient spaces transfers, with all partitions conjugated. This is valid on every partial matching set and makes the same recursive elimination available after a column deletion.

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

'''+s[b:]
a=s.index('Adjoin ordinary letters')
b=s.index('using orthogonal compression',a)
s=s[:a]+r'''Adjoin signed letters $x_1,\ldots,x_l$ to an independent alphabet $Y$. A row letter contributes $x_i^j$ to $p_j$ and a column letter contributes $(-1)^{j-1}x_i^j$. By successive one-letter branching, the lexicographically highest monomial of $s_\nu$ in the added variables is $x^{L_l(\nu)}$ with coefficient $s_{R_l(\nu)}[Y]$. For a column letter this is the dual Pieri rule, as follows also by conjugating the ordinary branching identity. For any symmetric function of a fixed degree, the tails at its greatest occurring prefix are distinct, since one can undo the recorded row and column removals. The leading coefficient is the sum of the corresponding Schur terms in the tail alphabet. Leading monomials multiply, and so do their coefficients in the symmetric-function domain.

Order the length-$l$ prefixes $\beta=L_l(\nu)$ of partitions of $n$ decreasingly in lexicographic order. Let $U_{>\beta}$ be the span of all $V_\nu$ with larger prefix, and $U_{\ge\beta}$ the span including $\beta$. Put $B_\beta=U_{\ge\beta}\cap U_{>\beta}^\perp$. The leading coefficient of $\det H_n$ is
$$
 \prod_\beta D_\beta(Y),\qquad
 D_\beta=\det_{B_\beta}\left(
   \sum_{\nu:\,L_l(\nu)=\beta}
       s_{R_l(\nu)}(Y)\, (G_\nu)_{B_\beta}
                  \right),                                    \tag{2}
$$
'''+s[b:]
a=s.index('For a prefix $\\beta$ with nonzero')
b=s.index('$$\n n\\ge',a)
s=s[:a]+r'''For a prefix $\beta$ with nonzero $B_\beta$, let $m=n-|\beta|$ be the size of the residual partition, with $|\beta|$ the sum of the deleted lengths. Suppose $m>0$. At each index $j<l$ the next deletion leaves at least $m$ boxes. If $b<c+2$ at that step, formula (1b) lands entirely in earlier prefixes, contradicting $B_\beta\ne0$. Consequently the suffix size before removing each such part is at least twice the size after removing it, plus two.

At the last index $l$, formula (1a) gives $b\ge m$. Thus
'''+s[b:]
a=s.index('Each such limit is nonnegative')
b=s.index('## 4.',a)
s=s[:a]+r'''The matrix at positive signed letters and at least two ordinary positive letters remains positive definite. Indeed, skew branching and its dual show that every Schur weight stays nonnegative and all the two-row weights are strictly positive. Scaling down the extra signed letters continuously to zero therefore preserves the sign of the monic factor. Each iterated limit is nonnegative. A nonzero Schur-positive linear combination is strictly positive on $Y$ with enough positive letters, determining the sign. This proves the assertion simultaneously for every word of row and column operations.

'''+s[b:]
s=s.replace('cyclicly','cyclically')
p.write_text(s)
