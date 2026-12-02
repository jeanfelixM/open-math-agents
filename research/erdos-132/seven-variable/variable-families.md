# Seven-site circular families and their off-circle extensions

**Theorem.** A planar set determining at most eight positive distances and having exactly seven sites on a specified circle has at most **thirteen sites**. Exactly four similarity classes attain thirteen. This combines the 46 variable-family calculations below with the [finite-host bound](../seven-regular/seven-hosts.md), which permits at most five sites off the circumference at primitive orders up to 32. In particular any seventeen-point counterexample to the finite part of Erdős #132 has at most six sites on every circle, using the [eight-site circular bound](../eight-result/eight-on-a-circle.md) and the separate argument for a circle with its centre.

The four examples have core

\[
 \{(\pm2,\pm1),(\pm1,\pm2)\}\setminus\{(2,1)\}
\]

with independently chosen signs inside each pair, and have the six further points

\[
            (\pm1,0),\quad(0,\pm1),\quad(3e,0),\quad(0,3f),\qquad e,f\in\{-1,1\}.
\]

Equivalently one can take a \(4\times4\) square grid, remove two adjacent corners, and remove one of the eight noncorner boundary sites. In the displayed integer coordinates all four sets have squared lengths \(2,4,8,10,16,18,20,26\), and precisely \(8,16,18,20,26\) occur at most thirteen times.

The [angular classification](../eight-inverse/seven-classification.md) lists its 46 families explicitly. Number the rows from 0 to 45 in their [listed order](../eight-inverse/seven-families.txt). In row \((d,T)\) the seven phases on the unit circle are \(v_i=z^{a_i}\omega^{b_i}\), for \((a_i,b_i)\in T\), with \(\omega=\exp(2\pi i/d)\) and \(|z|=1\). The squared distances already determined by these phases are the **old labels**. Assume the set has at most eight distances in total. Cases generating a regular host of order at most 32 are treated by a separate finite enumeration.

## Why three assigned distances suffice

The formal squared chords are \(2-z^j\omega^b-z^{-j}\omega^{-b}\). Their number \(k\) is six in two rows, seven in fourteen rows and eight in thirty rows. Two formally different values can specialize to the same value only if \(z^c\in\langle \omega\rangle\) for \(0<|c|\le 2w\), where \(w=\max a_i\). The generated group of all phases then has order at most \(2dw\), at most 20 in the list. Site collisions obey the same bound. Consequently \(k\) is fixed on the nonregular-host portion of each row.

A noncentral point can see a given distance from at most two of the seven sites. At least \(7-2(8-k)\ge3\) sites must therefore be hit at old labels. Three such labels, assigned to distinct sites, determine the point. The certificate considers enough triples to include one within every possible set of old hits. To do this it enumerates all subsets of the minimum required size, forms the orbit of each candidate triple under verified rotations and reflections of the indexed template, and selects triples until every subset contains a member of at least one selected orbit. It restores the whole symmetry orbit of each surviving point. The number of candidate old-hit assignments to any selected triple is exactly \(k^3\).

For the partial two-square template (row 35) the production run uses a sharper exact cover. Enumerate every set of old anchor hits of every allowable size. On its complement \(M\), two sites \(a,b\) have equal distances to a noncentral pin \(p\) precisely if \(ab=p/\bar p\). Thus every repeated pair in the complement uses the same phase product, and these pairs are disjoint. Retain the hit set only if some product occurs at least \(|M|-(8-k)\) times among these pairs, or the right side is nonpositive. Distinct formal products can coincide only at the already separated bounded hosts. This reduces 35 required anchored triples to 14.

## Complex-coordinate elimination

For \(d=3,4,5\) use the polynomial ring \(K[z]\), where \(K=\mathbb Q(\omega)\). With \(Z=z^w\), write \(P_i=Zv_i,\ Q_i=Z/v_i\), and scale every old label by \(Z\), giving polynomial labels \(L\). For three sites \(i,j,h\) with assigned scaled labels \(a,b,c\), set

\[
\begin{gathered}
A=Q_i-Q_j,\quad B=P_i-P_j,\quad C=Q_i-Q_h,\quad E=P_i-P_h,\quad D=AE-BC,\\
x=(b-a)E-(c-a)B,\qquad y=A(c-a)-C(b-a).
\end{gathered}
\]

Subtracting three norm equations gives the two coordinates \((p,\bar p)=(x/D,y/D)\). Three different circle points are noncollinear, so \(D\ne0\) at every admissible specialization. Substitution in the first equation gives

\[
 F=Z(xy+D^2)-D(xQ_i+yP_i+aD)=0 .
\]

The squared distances to the seven sites, after scaling by \(ZD\), are \(V_t=aD+x(Q_i-Q_t)+y(P_i-P_t)\); the old labels at this scaling are \(DL\). Remove zeros of \(zDxy(xy-D^2)\), since they force a vanishing denominator or a central or circular point. Remove roots satisfying \(z^m=1\) for a multiple \(m\) of \(d\) at most 32. Such roots give a finite regular host of order at most 32. The complex-coordinate formulas follow the [eight-site calculation](../eight-regular/triangles-squares.md).

## Real-coordinate elimination

For \(d=1,2\), write \(s=z+z^{-1}\in(-2,2)\). Define \(C_j=z^j+z^{-j}\) and \(S_j=(z^j-z^{-j})/(z-z^{-1})\); these are integer polynomials in \(s\) by the common recurrence \(f_{j+2}=sf_{j+1}-f_j\). Write \(c_i=(-1)^{b_i} C_{a_i}\), \(h_i=(-1)^{b_i} S_{a_i}\). For a real point \(p=(x,y)\), define \(Y=2\operatorname{Im}(z)y\), \(N=1+x^2+y^2\), and \(V=4-s^2\). Its squared distance to site \(i\) is \(N-c_i x-h_iY\). The identity

\[
                Vx^2+Y^2=V(N-1)
\]

gives the norm equation after three assigned old values have determined \(x,Y,N\) by linear algebra. The determinant is nonzero at every admissible specialization. The verifier clears its denominator, uses the complete palette tests below in \(\mathbb Q[s]\), and discards central, circular and small-host specializations as in the complex-coordinate case. It removes \(C_m-2=0\) only for multiples of \(d\) at most 32.

For fixed \(s\) the coordinates \((x,Y)\) determine the real point uniquely. Its squared distance to another pair of such coordinates is \((x-x')^2+(Y-Y')^2/V\). A rotation/reflection \(p\mapsto(-1)^b z^j p\) or \((-1)^b z^j\bar p\), with sign \(\epsilon=1\) or \(-1\), acts by

\[
 (x,Y)\longmapsto\frac{(-1)^b}{2}
 \big(C_jx-\epsilon S_jY,\ VS_jx+\epsilon C_jY\big).
\]

## Palette tests and simultaneous compatibility

Let \(e=8-k\). Take the distinct formal pin distances that are not identically old in the chosen scaling. From every \(e+1\) of them, either two must coincide or one must equal an old distance. This is equivalent to the vanishing of a product of the pairwise differences together with all differences from old values. Requiring these products for every \(e+1\) subset exactly expresses the palette condition. Starting from the squarefree part of the norm polynomial, take gcds with each product. When the norm equation is an identity, use the individual factors of the first required product as possible starting polys. A case where all constraints are identities is reported explicitly by the code. Polynomial remainders and comparisons use coefficient fields throughout.

For an irreducible remaining \(q\) in the complex variable, a unit-circle root implies that \(q\) is proportional to its coefficient-conjugate reciprocal. For a real-coordinate factor the substitution \(s=2(t-1)/(t+1)\) requires a positive \(t\), and factors whose transformed coefficients have one weak sign can be discarded. Both tests retain every admissible parameter; they may retain others. An actual root induces an embedding of the residue field in \(\mathbb C\), so exact equality and inequality of its elements are preserved simultaneously. Gather every distinct surviving point pair in that field, restore the actual template symmetries, include the centre, and enumerate subsets whose combined distances to the core and to one another give at most eight labels. Outside surviving factors there is no noncentral off-circle site.

The two executables are [real.py](real.py) for rows 0 through 28 and [variable.py](variable.py) for rows 29 through 45. Each accepts any list of zero-based row indices. Both use SymPy. To test all 35 anchor triples of the main two-square branch as a separate check, pass the additional flag --full when running variable.py on row 35.

## All 46 bounds and the equality cases

In the following table each list of bounds uses row order within the given range. A zero means no noncentral off-circle site is possible. A positive entry bounds the complete number of off-circle sites, including the centre if present, whenever a noncentral off-circle site is present. The finite-host branch has already been separated. The only parameter factors permitting more than two compatible sites are the single quadratic described below for row 0 and eight linear factors for row 35.

| Rows | Upper bounds |
|---|---|
| 0–21 | 3 on row 0, 1 on row 6, 0 on all others |
| 22–28 | 2, 2, 0, 0, 0, 0, 1 |
| 29–34 | 1, 1, 2, 1, 0, 0 |
| 35–40 | 6, 0, 0, 0, 0, 0 |
| 41–45 | 0, 0, 0, 0, 0 |

In row 35 there are 100 surviving coefficient-conjugate reciprocal irreducible factors. Eight are linear and allow six compatible sites; the other 92 allow at most two. To identify the maximizing angles, normalize the full square to \(\mu_4=\{1,i,-1,-i\}\), and the other three sites to \(z\{1,i,-1\}\). The integer core above lies in two fourfold rotation orbits; the ratio of \((2+i)/(2-i)\) is \((3+4i)/5\). Choosing an initial vertex of the full square, accounting for the hole in the other square, and reflecting the circle gives all eight distinct parameters \(z\in\mu_4\{(4+3i)/5,(4-3i)/5\}\). They are outside the finite hosts since these Gaussian rationals are not algebraic integers. The displayed equality constructions give six compatible points at each parameter, hence the eight linear factors are exhausted.

The [independent fixed-coordinate enumeration](square-sample.py) assigns three old lengths to every possible triple of core vertices, using ordinary rational arithmetic. It finds sixteen candidate off-circle points, including the centre. Checking the combined palettes leaves exactly the four indicated six-site selections. To compare them by similarity the checker normalizes every ordered choice of two distinct sites to \(0,1\), tries complex conjugation, and compares sorted full point sets. It obtains four distinct similarity classes. This comparison does not assume the seven-site circle is unique. The examples establish the sharp bound.

## Sharp subcase for seven consecutive powers

For row 0 the only polynomial permitting three simultaneous off-circle sites is \(s^2+2s-1\). Its only root in \((-2,2)\) is \(s=\sqrt2-1\). The corresponding step has infinite order, since the conjugate \(-\sqrt2-1\) is less than \(-2\), whereas every conjugate of a root-of-unity cosine sum is in \([-2,2]\). At that value a separate fixed-field computation over \(\mathbb Q(\sqrt2)\) enumerates all old-hit triples and finds ten potential off-circle sites including the centre. Precisely one three-element subset is compatible. Put \(t=\sqrt2\); in the real proof's coordinates \((x,Y)\) that triple is

\[
  (3-3t,5-4t),\quad (6-4t,8-5t),\quad (-7+5t,-11+6t).
\]

Thus the maximum with exactly those seven sites on the circle is ten in this family outside the finite hosts of order at most 32. [Independent field calculation](progression-sample.py)
