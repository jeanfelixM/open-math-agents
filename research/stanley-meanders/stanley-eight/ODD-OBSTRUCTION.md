# Odd orders obstruct a uniform smoothness proof for the two-shape plane slice

Let $A=T_{(n)}$, $B=T_{(n-1,1)}$, for $n\ge3$. At every **odd $n\ge 11$**, at least one signed or complex rotation sector $V$ has
$$
     \dim \ker(B|_V)\ \ge\ 
     \left\lceil C_{(n-1)/2}/(2n+2)\right\rceil \ \ge 2 .
$$
For such a sector the plane determinant $\det(xI+yA|_V+zB|_V)$ has a singularity at $[0:0:1]$. Thus the smoothness of order-eight plane sectors, even where it is certified exactly, cannot be a uniform property of this particular two-shape pencil. The argument leaves open irreducibility of a singular plane curve as well as irreducibility of the full block. Singularities already occur in certified orders five and seven.

**Sign grading.** Write $f_u$ for the even-to-odd permutation of matching $u$: $2i$ is paired to $2f_u(i)+1$. Set $S_{u,u}=\operatorname{sgn} f_u$. The product $(S T_\lambda S)_{uv}$ equals $(-1)^{n-\ell(\lambda)} (T_\lambda)_{uv}$, since the overlay type is the cycle type of $f_u^{-1}f_v$. A rotation by one replaces $f_u(i)$ by $f_u^{-1}(i-1)$ and reflection $j\mapsto-j$ gives $f_{Ju}(-i)=-f_u(i)-1$. Both multiply the sign by $(-1)^{n-1}$, so for odd $n$ the diagonal sign operator commutes with the dihedral action. Hence $S$ preserves each geometric multiplicity sector, including the two separate reflection signs at $R=\pm1$. In odd orders $B$ anticommutes with $S$. On a sector with sign multiplicities $a,b$ the matrix of $B$ has zero diagonal blocks, so its nullity is at least $|a-b|$.

**Trace count.** The noncrossing-partition description of the matching permutations puts a factor $(-1)^{j-1}$ on each block of size $j$. For clarity let $W(z)=1+\sum_{n\ge1}\operatorname{tr}(S|V_n)z^n$, where $V_n$ now denotes the whole matching space in order $n$. Decomposing at the block containing 0 gives
$$
 W=1+\sum_{j\ge1}(-1)^{j-1}(zW)^j=1+\frac{zW}{1+zW}.
$$
With $T=W-1$ this reduces to $T=z(1-T^2)$, hence $T=z C(-z^2)$ for the Catalan generating function $C$. Thus $|\operatorname{tr}S|=C_{(n-1)/2}$ for odd $n$. This is equivalently the alternating sum of the Narayana distribution.

Decompose into all rotation characters, splitting the two real characters into the two reflection signs. Counting inverse characters **separately** gives at most $2n+2$ summands. The triangle inequality implies the displayed bound on some sign-imbalance. At $n=11$ one has $C_5=42>24$. Increasing odd $n$ by two multiplies the Catalan number by $2(2m+1)/(m+2)$ for $m=(n-1)/2\ge5$, exceeding the relative increment in $2n+2$. This gives the bound for all larger odd orders.

Finally, if $\operatorname{rank} B|_V\le d-h$ where $d=\dim V$ and $h\ge2$, the determinant of $B|_V+xI+yA|_V$ has vanishing order at least $h$ at the origin: in its multilinear column expansion each nonzero term must take at least $h$ perturbed columns. This proves singularity of the plane curve.

For small odd orders, `python -B odd_sector_obstruction.py` counts both sign multiplicities directly on signed orbit bases. It gives $(a,b)=(4,2)$ on $(R,J)=(+,+)$ at order five, $(13,9)$ on $(-,-)$ at order seven, and $(93,82)$ on $(+,+)$ at order nine. All three are explicit earlier failures of plane smoothness.

At order eight the separate program [review_sparse.py](review_sparse.py) checks the absence of this obstruction in a stronger form for the dimension-30 $(+,-)$ sector. It uses independent parity-permutation enumeration, the prime 1009 and Newton interpolation at 871 negative integer arguments. The resultant of the monic characteristic polynomial of $B+tA$ with its $x$ derivative, as a polynomial of $t$, has degree 870, is squarefree, and has leading and constant coefficients 539 and 687 modulo 1009.
