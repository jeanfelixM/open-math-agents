# Seventeen points with five on a line

Let \(X\) be a finite set of at least 17 distinct points in the Euclidean plane. Suppose \(X\) has at most eight distinct positive distances and at least five collinear points.

**Classification.** Up to similarity there are exactly **23** possibilities of order 17, **four** of order 18, and **one** of order 19. There are none of greater order. In each case the five collinear points form an arithmetic progression. Taking their spacing as one, the complete squared-distance spectrum is

\[
                \{1,3,4,7,9,12,13,16\}.
\]

The squared distances \(9,12,13,16\) are exactly those occurring on at most \(|X|\) unordered pairs. In particular every configuration in the classification has **four** rare distances.

### Why these cases exhaust real configurations

Choose any five of the collinear points and count the distinct lengths between them. There are at least four, since the four other points have distinct distances from an end of the row. There are at most eight by hypothesis. A sixth collinear point already forces a noncollinear eight-distance set to have at most 12 points. A wholly collinear set of 17 points has at least 16 distances. [Six-collinear theorem](../dec-finite/line-classification.md)

| Lengths determined by the row | Consequence for the whole configuration |
|---|---|
| 4 | The row is an arithmetic progression. Exact extension gives the 23, four and one cases in the theorem. [Proof and two checkers](../five-ap/five-term.md) |
| 5 | The row is one of three shapes, each contained in a seven-term progression. No extension attains 17 points. [Proof](../five-ap/five-old.md) |
| 6 | Six families depending on a real parameter and three isolated shapes cover all possibilities after scaling. A common allowance of just two extra squared distances leaves at most six off-line points. [Proof](../five-shapes/six.md) |
| 7 or 8 | Branching on equal differences gives one-parameter families and a remaining two-parameter case containing a symmetric four-point subset. Resultants and exact specialization leave at most eight off-line points. [Proof](../five-shapes/seven-eight.md) |

Two independent programs enumerate the arithmetic-progression extensions. Both obtain 117, 16 and one configurations with a fixed normalized progression. Quotienting by similarity gives the counts above. Each surviving configuration contains an eleven-point subset with at most six distances, so its appearance is consistent with the earlier desk classification under that different hypothesis. Erdős and Fishburn had already exhibited the 19-point hexagon. The new implication is that **any five collinear points** force this list in the stated size range. [Earlier desk enumeration](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=919790) · [Erdős and Fishburn, Fig. 4 and Table 3](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Erdos2.pdf#page=9)

### The two sets that cannot be extended

![The two maximal sets. Five equally spaced sites are highlighted in each.](maximal-configurations.png)

Every 17-point type extends to 18 points. Exactly one of the four 18-point types admits no additional point at eight distances. The other three extend to the 19-point hexagon. These are all the inclusion-maximal types in the classified range. In the figure each gray segment joins nearest neighbors, and the highlighted sites show one five-point progression in each set. [Coordinates and maximality check](../five-ap/audit.py) · [Figure and direct multiplicity check](figure.py)

### Consequence for Erdős #132

Seventeen points give only \(\binom{17}{2}=136\) unordered pairs. Nine different lengths with at most one rare length would require at least \(1+8\cdot18=145\) pairs. Consequently a counterexample must have at most eight lengths. The classification gives four rare lengths if five sites are collinear. The independent nine-concyclic theorem gives at least two rare lengths if nine sites are on one circle. Any remaining 17-point counterexample therefore has **at most four sites per line and at most eight per circle**. The unrestricted 17-point case remains open. [Nine-concyclic theorem](../five-global/nine-on-a-circle.md) · [Original problem](https://www.erdosproblems.com/132)
