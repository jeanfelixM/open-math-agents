# Five collinear sites with six distinct lengths

**Theorem.** Suppose five sites on a line determine exactly six distances, and the full planar set determines at most eight distances. There are at most six sites off the line. In particular a 17-point counterexample to Erdős #132 cannot contain this five-site pattern: at order 17 a counterexample has at most eight distances and at most five collinear sites. [Six-site classification](../dec-finite/line-classification.md) · [Problem 132](https://www.erdosproblems.com/132)

The line shapes are obtained using the linear gap-branching argument in [the seven- and eight-length proof](seven-eight.md). Three isolated normalized rational shapes have exactly six distances. There are also six one-parameter branches, listed below. A row is the tuple of five positions after scaling. Retain the positive parameters $t$ for which the positions are strictly increasing and the old lengths are distinct. Overlap between rows is allowed.

| Five positions | Distinct generic candidate positions | Exceptional irreducible parameter factors | Maximum positions sharing a palette |
|---|---:|---:|---:|
| $0,t,2t,1+2t,1+3t$ | 36 | 183 | 3 |
| $0,t,1+t,1+2t,1+3t$ | 36 | 183 | 3 |
| $0,t,1+t,2+t,2+2t$ | 16 | 180 | 3 |
| $0,1,t,1+t,1+2t$ | 36 | 298 | 3 |
| $0,1,1+t,2+t,2+2t$ | 36 | 189 | 3 |
| $0,1+t,1+2t,2+2t,2+3t$ | 36 | 104 | 3 |

Let $O$ denote the six old squared lengths and $A$ the five horizontal coordinates. Every off-line pin $(x,y)$ must see at least one old length on the line. Otherwise the two available new squared lengths could each account for at most two of the five anchors. If it sees at least two old lengths, choose two of their anchors, $a,b$, with squared lengths $U,V$. Then

$$
x=\frac{U-V+b^2-a^2}{2(b-a)},\qquad h=y^2=U-(x-a)^2.
$$

If it sees only one old length, the remaining four anchor hits use the two new squared lengths. At least one pair is equidistant from the pin, so $x=(a+b)/2$ for two distinct anchors. The old squared length $U$ at an anchor $c$ then gives $h=U-(x-c)^2$. These two constructions cover every pin, and yield finitely many rational functions $(x,h)$ over $\mathbb Q(t)$. A position with $h=0$ can be discarded. For every other one the set of old and new measured squared lengths to the anchors is

$$
V=\{(x-a)^2+h:a\in A\}.
$$

For generic $t$, meaning outside a finite set of algebraic specializations, a position is eligible when $|V\setminus O|\le2$. Several positions can coexist only if the union of their new-label sets has size at most two. Enumerate the unions of the eligible new-label sets that fit in this allowance, and for each count the positions whose new labels are contained in it. The largest count is one on each of the six branches in the generic case. Both signs of the ordinate remain possible.

**Exceptional parameters.** A generically ineligible position with $e=|V\setminus O|>2$ becomes eligible only if some of the following rational functions coincide: an extra with an old value, or two extras. Each equality requires the numerator of a computed nonzero difference to vanish. Factor the numerators over $\mathbb Q$. At a parameter with irreducible minimal polynomial $f$, at least $e-2$ equality pairs are needed to reduce $e$ to two. This follows by merging the corresponding classes of a finite equivalence relation, one pair at a time. Retain potential positions by reducing their actual squared lengths in $\mathbb Q[t]/(f)$ and testing their distinct values there.

The remaining exceptional events involve two functions among all generic candidate palettes and $O$. Factor all those pairwise differences as well. This includes changes in which generic positions can share one new label. At each retained irreducible factor, count all eligible specialized positions and impose one common budget of two extra squared lengths. There is no need to test equalities *between* previously ineligible positions as separate parameter events: if any becomes eligible its factor has already been retained in the first step, and that specialization counts all new-label coincidences directly.

Poles of the candidate coordinates can occur only where two chosen anchors coincide. Such a value is outside the hypothesis. Discard factors merging anchors or two old squared lengths. Polynomials whose nonzero coefficients have one sign have no positive root. Every other retained factor is checked in its quotient field, so the count applies to all of its real roots simultaneously. Ignoring negative squared heights and nonreal conjugates throughout can only enlarge the upper bound. The maximum is three positions in each row, and thus at most six actual off-line sites. For isolated rational cores $(0,1,2,3,6)$, $(0,1,2,4,6)$, and $(0,2,3,4,7)$, direct rational enumeration gives respectively four, four, and two as upper bounds for the number of off-line sites. Together the branches and isolated cases prove the theorem.

From this manuscript’s directory, run the following command with Python and SymPy. The calculation was checked using Python 3.12.1 and SymPy 1.12. The script reuses the neighbouring gap and palette enumeration helpers. [Exact verifier](six_lengths.py)

~~~powershell
python -B six_lengths.py
~~~
