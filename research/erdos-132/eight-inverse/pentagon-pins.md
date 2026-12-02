# Eight points in two rotated regular pentagons

**Proposition.** Let $U$ be the fifth roots of unity and let $|z|=1$, $z^{10}\ne1$. Write $A$ for any eight points of $U\cup zU$. Adding any point off their unit circle other than its centre creates at least nine distinct positive distances. This eliminates the three modulus-five families in the [eight-site classification](classification.md) outside the regular-decagon case.

The eight sites have seven distinct squared chord labels. Each pentagon with at least three remaining vertices realizes both of its internal chord lengths: three vertices cannot all be at the same positive distance, since a regular pentagon contains no equilateral triangle. The cross chords realize all five phase ratios in $zU$, since the sizes of the two occupied subsets sum to eight, exceeding five. Two of their squared lengths coincide only for $z^2\in U$, and coincidence with an internal chord requires $z\in U$. Thus at most one new label is allowed if the eight-distance budget is to survive.

A noncentral pin is at a given distance from at most two sites of the unit circle. It must therefore have at least six old-label hits among the eight anchors, with at least three in one pentagon. Exchange the roles of the pentagons if necessary, put that pentagon at $U$, and apply a rotation or reflection of the pentagon. In powers of $\omega=\exp(2\pi i/5)$ its three known-hit anchors have indices $i,j,k=(0,1,2)$ or $(0,1,3)$. A triple is determined by its two missing vertices, whose index gap is one or two.

## Exact elimination

Work in $K[z]$ for $K=\mathbb Q(\omega)$ and scale the seven old squared lengths by $z$. Their values are

$$
L_{d-1}=z(2-\omega^d-\omega^{-d}) \quad(d=1,2),
\qquad L_{2+j}=2z-z^2\omega^j-\omega^{-j}\quad(0\le j<5).
$$

Write $X=zp$ and $Y=z\bar p$ for the unknown pin. Assign old labels $a,b,c$ to the three sites, allowing repetition. Subtraction of their squared-distance equations gives

$$
(\omega^{-j}-\omega^{-i})X+(\omega^j-\omega^i)Y=L_a-L_b,\qquad
(\omega^{-k}-\omega^{-i})X+(\omega^k-\omega^i)Y=L_a-L_c .
$$

The determinant is nonzero since three vertices are noncollinear. The resulting polynomials $X,Y$ must satisfy the first distance equation

$$
F=(X-z\omega^i)(Y-z\omega^{-i})-zL_a=0 .
$$

For any remaining anchor $u$ from the full union of ten, an old hit means that one of seven polynomials vanishes. These polynomials are $(X-z\omega^t)(Y-z\omega^{-t})-zL_d$ for $u=\omega^t$, or $(X-z^2\omega^t)(Y-\omega^{-t})-zL_d$ for $u=z\omega^t$. At least three of the seven other anchors must hit. Using all ten relaxes the test and covers every placement of the two holes.

If $F$ is nonzero, its irreducible factors contain all candidate parameters. When $F$ vanishes identically, count the remaining rows with an identically zero label equation. If $b$ further nonidentity rows must hit out of $n$, at least one of any $n-b+1$ rows must hit. The product of all seven polynomials in each of those rows and then over those rows supplies a nonzero candidate polynomial. The calculation checks separately for the possibility of enough identity rows to give a generic candidate.

Remove multiplicities and factors forcing $z(z^{10}-1)X(XY-z^2)=0$. These conditions cover a forbidden value of $z$, the centre, or a point of the original circle. For each remaining irreducible factor $f$, count the rows whose product vanishes modulo $f$, and require at least three in total after the original known hits. Among $2\cdot7^3=686$ assignments there is no generic or exceptional survivor. This proves the proposition. If $z^{10}=1$, eight distinct vertices are possible only on a regular decagon.

From this manuscript’s directory, run the following command using Python with SymPy. The same file independently enumerates every nondegenerate phase and every pair of pin coordinates over $\mathbb F_{101}$ using the ten concrete vertices; the largest number of old-label hits there is four. That finite-field calculation checks the setup, while the characteristic-zero elimination supplies the uniform proof. [Exact calculation](pentagon-pins.py)

~~~sh
python -B pentagon-pins.py
~~~
