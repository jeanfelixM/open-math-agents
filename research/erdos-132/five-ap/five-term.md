# Five equally spaced collinear sites in an eight-distance set

**Theorem.** A planar set with at least 17 sites, at most eight distinct positive distances, and five equally spaced collinear sites has 17, 18 or 19 sites. After normalizing the progression to unit steps, its squared distances are exactly

$$1,3,4,7,9,12,13,16.$$

At all three orders the squared lengths $9,12,13,16$ are exactly those with at most $n$ unordered realizations. Thus five equally spaced sites exclude a 17-point counterexample to the finite assertion of Erdős #132: nine distinct lengths would already require $1+8\cdot18>\binom{17}{2}$ pairs if only one length were rare. General five-point collinear sets may have unequal spacings and are outside this result. [Erdős #132](https://www.erdosproblems.com/132)

| Total sites | Configurations with the five sites fixed at $(-2,0),\ldots,(2,0)$ | Similarity classes |
|---:|---:|---:|
| 17 | 117 | 23 |
| 18 | 16 | 4 |
| 19 | 1 | 1 |

Exactly two types in this table are maximal under inclusion among all eight-distance sets. One is the 19-site hexagon. The other has 18 sites, with triangular-coordinate rows $i=0,1,2,3,4$ and respective $j$ intervals $[0,3],[-1,3],[-1,2],[-1,1],[-1,0]$, inclusive. Every 17-site type extends: thirteen have one possible 18-site extension type, and ten have two. Three of the four 18-site types extend to 19 sites. An extension always retains the original five-site progression.

The 19-site example is the regular triangular-lattice hexagon of side two unit edges, given by Erdős and Fishburn in 1996. Desk note 919791 previously enumerated larger sets containing eleven sites with at most six distances. Every configuration in the table has such an eleven-site subset, as verified below. The extra conclusion here is that a five-site progression suffices to force membership in those earlier families. [Erdős and Fishburn, Fig. 4 and Table 3](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Erdos2.pdf#page=9) · [Earlier finite classification](https://lefttosolve.com/api/desk/board?problem=erdos-132&since=919790)

## The continuum of candidate sites

Use the five horizontal coordinates $A=\{-2,-1,0,1,2\}$. Their four old squared lengths form $O=\{1,4,9,16\}$, leaving room for at most four more. A wholly collinear set of size $n$ has at least $n-1$ lengths. If the set is noncollinear and has at least six sites on this particular line, the earlier six-collinear theorem gives at most twelve sites. Hence all added sites are off the line. [Six-collinear theorem and its certificates](../dec-finite/line-classification.md)

For a site $(x,y)$ write $W=x^2+y^2$. Its squared length to core site $j\in A$ is

$$f_j=W+j^2-2jx.$$

Call a squared length new if it lies outside $O$. A repeated pin value $f_j=f_k$ is equivalent to $x=(j+k)/2$ for distinct $j,k$. The seven possible reflection axes have abscissae $-3/2,-1,-1/2,0,1/2,1,3/2$. Off these axes the pin sees five different lengths.

### A pin introducing four new lengths

If the pin sees five different lengths, precisely one is old. Set that value $f_b=d$ with $b\in A,d\in O$, and take $t=x$. Then $W=d-b^2+2bt$ and all four remaining values are explicit affine functions of $t$. If it sees only four different lengths and all are new, then its abscissa $x$ is one of the seven bisectors. Set $t=W$; its four values are $t+j^2-2jx$, counting each constant once. In both cases the full eight-value list consists of the four constants in $O$ and four affine functions. There are 22 different lists in the first implementation, counting identical lists only once.

For any further pin choose the putative squared values $u,v$ observed at $-2,2$, respectively, from one such list. Its horizontal coordinate and squared norm are fixed:

$$x=(u-v)/8,\qquad W=(u+v)/2-4.$$

For $j=-1,0,1$ its squared value is

$$f_j=\frac{2-j}{4}u+\frac{2+j}{4}v+j^2-4.$$

Each of these is affine in $t$, and must equal some one of the eight listed functions. If there is no identical function for this $j$, the allowed $t$ belong to a finite set of rational roots of nonconstant linear equations. Intersect these sets over all $j$ that do not match identically; the resulting parameters cover every exceptional solution for these choices of $u,v$. A pin for which $W-x^2$ vanishes identically can be discarded. This happens only for constant $u,v$ giving zero height: otherwise the squared linear part of $x$ cannot cancel $W$, or $W$ itself varies with $x$ constant.

The count for parameters outside the finite union is at most eight signed pins, even retaining negative heights in this upper bound. A 17-site set needs twelve. Across the 22 lists the sum of the numbers of exceptional parameters is 531. Evaluating them and retaining eight distinct positive numbers produces 72 possible palettes. This step covers all real parameters, including transcendental values. [Affine-family checker](five_ap.py)

### When every pin introduces at most three new lengths

Call an added site a seed if at least one of its distances to $A$ is old. Two old hits at $a<b$ with squared lengths $u,v$ give $x=(u-v+b^2-a^2)/(2(b-a))$ and $y^2=u-(x-a)^2$. If a seed has only one old hit, its other four observations use at most three new lengths, forcing a repetition and hence a known bisector abscissa. With that abscissa, one old hit also determines $y^2$. Enumerating these two lists and checking all five values gives 103 possibilities for $(x,y^2)$ with $y^2>0$. Each contributes either two or three new labels.

A site without old hits can see at most three distinct lengths only at $x=0,\pm1/2$. At $x=0$ the three squared values are a translate of $\{0,1,4\}$; at either $x=\pm1/2$ they are a translate of $\{0,2,6\}$. Distinct translates of either individual three-element pattern overlap in at most one element, since each ordered nonzero difference occurs once. If there is no seed, each abscissa therefore admits at most one absolute height, or two signed sites. Otherwise the three or four new labels globally could not contain both translates. This leaves at most six added sites.

When a seed with new label set $E$ occurs, $|E|\ge2$. The three labels of any nonseed must meet $O\cup E$, as at most four new labels are available. At each of the three allowed abscissae it suffices to try $y^2=d-(x-j)^2$ over $j\in A$ and $d\in O\cup E$. All further candidates now have rational coordinates $x,y^2$. Form every union $S$ of their new-label sets, together with $E$, that has at most four elements. Every actual configuration's core-to-pin palette is represented. If $|S|=4$, the full palette is determined. If $|S|<4$, the pins may introduce further labels between themselves. There are 78 such partial palettes; just three permit twelve or more individual signed pins. Each of these has seven specified lengths altogether and at most 14 potential signed pins. Trying every twelve-pin subset gives no completion using at most eight total lengths. This last finite step also allows an irrational additional squared length.

## Finite configurations and independent check

The two cases together require testing 127 complete rational palettes. For each, the endpoint pair $u,v$ recovers every possible location and both signs of each positive height are included. There are 67 palettes with at least twelve candidate sites before their mutual distances are considered. At fixed palette $P$, join two candidates when their squared distance belongs to $P$. The checker enumerates all cliques of size twelve and larger, and counts all distance multiplicities in each clique together with $A$. Only the palette in the theorem survives.

The comparisons use exact arithmetic. If the candidate heights squared are $h,k\in\mathbb Q_{>0}$, then the squared distance between signs $s,t$ is $(x-z)^2+h+k-2st\sqrt{hk}$. Membership in a rational palette is possible only when the numerator and denominator of $hk$ in lowest terms are both squares. For partial palettes, the checker retains the squarefree radicand with its rational coefficient, allowing equality tests between irrational values. The ten surviving unsigned candidates have the following description:

| Abscissae | Squared heights |
|---|---|
| $\pm3/2$ | $3/4$ |
| $\pm1$ | $3$ |
| $\pm1/2$ | $3/4,27/4$ |
| $0$ | $3,12$ |

For example, the unique 19-site set has triangular coordinates $(i,j)$ satisfying $\max(|i|,|j|,|i+j|)\le2$, with Cartesian image $(i+j/2,\sqrt3 j/2)$. This reproduces the known extremal example and accounts for all five progression sites.

A second standard-library program uses the progression $0,1,2,3,4$, parametrizes the moving palette by the value at a neighbouring anchor, and recovers candidate sites from consecutive anchors 0 and 1. Its seed list consists of intersections of lines in the $(x,W)$ plane. It tests subsets directly, using a distinct representation of irrational squared distances, and reproduces all three counts in the table. To identify similarity classes it converts to integer triangular coordinates and checks translations together with the twelve triangular-lattice rotations and reflections. These exhaust possible similarities here: the smallest distance equals 1, and an isometry must map a unit segment to one of the lattice's six unit directions. For each class the checker removes each pair of labels in turn and directly checks for an eleven-site subset free of those two labels. Every class passes, establishing the relationship to the earlier desk enumeration. It also deletes each vertex from each larger type and canonically normalizes the remaining subset to verify the maximality counts. [Independent verifier](audit.py)

Run both certificates in this directory:

```text
python -B five_ap.py
python -B audit.py
```
