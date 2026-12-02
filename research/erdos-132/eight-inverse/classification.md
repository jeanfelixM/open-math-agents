# Eight sites on a circle with at most eight chord lengths

**Theorem.** Up to rotation and reflection, every such configuration is in one of nineteen one-parameter families, or is a subset of a regular polygon of order at most twenty. The 379 configurations with seven independent angular relations, counted modulo translation and multiplication by a unit of the cyclic group, cover all isolated cases. All unit multiples of a representative must be included when using the list geometrically.

Use the additive angle coordinate in $\mathbb R/\mathbb Z$. In the table, a row of modulus $s$ with entries $S_0,\dots,S_k$ represents all the angles $j\theta+a/s$ with $a\in S_j$, for arbitrary $\theta$. Retain parameter values giving eight distinct sites. For $s=1$, the entries instead list the occupied values of $j$, all with offset zero.

| $s$ | Angle layers |
|---:|:---|
| 1 | $0,1,2,3,4,5,6,7$ |
| 1 | $0,1,2,3,4,5,6,8$ |
| 1 | $0,1,2,3,4,5,7,8$ |
| 1 | $0,1,2,3,4,6,7,8$ |
| 1 | $0,1,2,3,5,6,7,8$ |
| 1 | $0,2,3,4,5,6,7,9$ |
| 2 | $01,\ 01,\ 01,\ 01$ |
| 2 | $0,\ 01,\ 01,\ 01,\ 0$ |
| 2 | $0,\ 01,\ 01,\ 01,\ 1$ |
| 3 | $012,\ 012,\ 01$ |
| 3 | $012,\ 01,\ 012$ |
| 3 | $0,\ 012,\ 012,\ 0$ |
| 3 | $0,\ 012,\ 012,\ 1$ |
| 4 | $0123,\ 0123$ |
| 4 | $02,\ 0123,\ 02$ |
| 4 | $02,\ 0123,\ 13$ |
| 5 | $01234,\ 012$ |
| 5 | $01234,\ 013$ |
| 5 | $0123,\ 0123$ |

For example, the last family consists of two rotated regular pentagons, each missing one vertex. Every listed family has at most eight chord lengths, as one can count directly by identifying a difference $(j-k,a-b\bmod s)$ with its negative. Exceptional parameters can only decrease this count.

## Why higher-dimensional families cannot occur

After rotation write the angles as $x_0=0,x_1,\ldots,x_7$. Form all rows equating two ordered differences that agree modulo one. A row is the difference of two directed edge incidence vectors of the eight labelled sites, omitting coordinate zero. Its right side in a chosen real lift is an integer. Let $r$ be the rank of these rows, and let $E$ be their nullspace. Each coordinate defines a linear functional $v_i$ on $E$, with $v_0=0$. These vectors span the dual space of $E$. The eight points $(v_i,x_i)$ in $E^*\times(\mathbb R/\mathbb Z)$ have just as many ordered difference values as the original eight points, since every original equality is enforced on $E$. There are at most seventeen such values.

Suppose $\dim E\ge2$. Project the finitely many $v_i$ linearly to a plane, preserving noncollinearity and all distinct vectors in their support. Write $B$ for the resulting support, $t=|B|$, $c(b)$ for the sizes of its nonempty fibers, and $B_j=\{b:c(b)\ge j\}$. For a planar difference $u=b-b'$, the corresponding fiber in the difference set has at least $\max(c(b),c(b'))$ members. Thus the original number of ordered differences is at least

$$
\sum_{j=1}^{\max c}|(B_j-B)\cup(B-B_j)|.
$$

The planar difference theorem of Freiman, Heppes and Uhrin gives $|B-B|\ge3t-3$. Each subsequent nonempty summand is at least $t+|B_j|-1$, by projecting injectively to a line and ordering the points. With $h=\max c$, this gives $3t-3+(h-1)(t-1)+8-t$. For $t=5,6,7,8$ the result exceeds seventeen using $h\ge\lceil8/t\rceil$. For $t=4$ and $h\ge3$ it also exceeds seventeen. When $t=4,h=2$, both levels are the full $B$, contributing at least eighteen together. For $t=3$ the noncollinear sites determine seven differences. A singleton level contributes five vectors and every larger level contributes seven. The eight points require either at least four levels or three levels of sizes $3,3,2$. Every case contradicts the bound seventeen. Hence $r\ge6$. [The planar difference bound and its attribution, Conlon and Lim, introduction](https://www.its.caltech.edu/~dconlon/diffsets.pdf#page=1)

## The finite sampling bound

Every square minor of $k$ relation rows has absolute value at most $2^k$. Each row is a sum of two directed incidence rows. Expanding the determinant gives $2^k$ signed incidence minors, each zero or of absolute value one. Indeed, expand a column or row with at most one nonzero entry; if every selected incidence row has two nonzero entries, every row sums to zero.

If $r=7$, seven independent rows determine the angles modulo one up to finitely many possibilities. Their integer right sides and Cramer's rule put the angles in a common cyclic subgroup of order at most $128$. The finite enumeration below finds that every such configuration which generates its cyclic group actually has order at most twenty. Some rank-seven configurations may occur as specializations of families.

If $r=6$, intersect the line of real lifts of the six independent equalities through the given configuration with the chamber $0=x_0<x_1<\cdots<x_7<1$, after indexing by cyclic order. Cut this bounded line at every new ordered-difference equality modulo one. There are finitely many cuts. A rank-six configuration with distinct sites is in the interior of a segment on which its full equality pattern stays fixed. At an endpoint either a new independent equality holds at eight distinct sites, giving a rank-seven configuration of order at most twenty, or two sites collide modulo one. In the collision case adjoining the one directed incidence row for that collision to the six independent equality rows gives determinant of absolute value at most $2^6=64$. In either case all endpoint coordinates have a common denominator at most $64$.

Write the two lifted endpoints as vectors $a/q,b/q'$ with integral $a,b$ and $q,q'\le64$. Their weighted average $(a+b)/(q+q')$ belongs to the open segment. Thus every rank-six family has a representative in a cyclic group of order at most $128$ with exactly the same ordered-difference pattern. Its original real lifts are recovered by adding an arbitrary real multiple of a primitive integral vector spanning the nullspace. No rationality of the given eight angles was assumed.

## Reproducible enumeration

For each $8\le M\le128$ enumerate all primitive eight-subsets of $\mathbb Z/M\mathbb Z$ having at most eight distinct nonzero differences up to sign. A primitive set generates the whole group after translation. Translate one site to zero. A unit sends any other chosen site's coordinate to its gcd $d$ with $M$. Therefore it suffices to anchor $0,d$ for each proper divisor $d$ of $M$ and append the other six sites in increasing order. Prune when the number of chord classes exceeds eight. At completion discard sets with a common nontrivial divisor with $M$, and take the lexicographically least translate and unit multiple. For each representative compute the rank of its complete set of equal directed differences modulo $257$. This rank equals its rational rank since every nonzero minor has absolute value at most $128$. [Finite enumerator](isolated.cpp)

| Generated order | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21–128 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank-seven affine orbits | 1 | 1 | 3 | 2 | 20 | 10 | 43 | 60 | 121 | 89 | 24 | 3 | 2 | 0 |

At each rank-six representative compute the rational nullspace and its primitive integral slope vector. To normalize a family choose a site at the smallest slope as rotating origin and a site at the next smallest slope as a second reference. Shift the continuous parameter to align the two reference phases, trying every solution of that single congruence. Sort by slope and rational offset and minimize over both choices of sign on the parameter and on the physical angles. Finally restore all unit multiples of the offsets, repeating the normalization. Every choice suppressed in taking cyclic affine representatives is recovered: a unit modulo the sampled order $M$ lifts to an integer coprime to any prescribed multiple of $M$ by the Chinese remainder theorem. The nineteen rows printed in the table are the resultant normalized list. [Family reconstruction](templates.py)

From this manuscript’s directory, compile the enumerator with a C++17 compiler and run the three consecutive ranges below. The family reconstruction uses Python with SymPy. The division into files has no mathematical role. On shells that encode redirected text as UTF-16, use binary output redirection or convert the files to ASCII for the Python reader.

~~~sh
c++ -O2 -std=c++17 isolated.cpp -o isolated
./isolated 8 40 > models-8-40.txt
./isolated 41 80 > models-41-80.txt
./isolated 81 128 > models-81-128.txt
python -B templates.py
~~~

The output rows give the group order, rational rank, and eight site coordinates. [Orders 8–40](models-8-40.txt) · [Orders 41–80](models-41-80.txt) · [Orders 81–128](models-81-128.txt)

A separate check forms every primitive eight-subset containing zero directly for orders 8 through 23 and compares it with the union of the recorded affine orbits. It also checks that distinct orbits are disjoint. A second implementation, branching instead on the smallest adjacent circular gap and computing ranks modulo 1009, recovered all 1,543 sampled affine classes over the full range 8 through 128. [Direct small-order check](verify-small.py) · [Full independent enumeration](../eight-families/orbit_audit.cpp)
