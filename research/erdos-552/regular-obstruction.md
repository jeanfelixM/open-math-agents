# Regular four-cycle-free graphs whose incidences cannot be represented over any field

Let $a\ge13$ be a fixed integer. For every sufficiently large even integer $k$ such that $q=k+a-7$ is a prime power, there is a simple $k$-regular $C_4$-free graph on **exactly $k^2+ak$ vertices** with the following property. To represent its directed adjacencies by points and lines over any field, one must first delete at least $(1/40+o(1))k$ vertices or edges. The same lower bound holds for mixtures of vertex and edge deletions. The asymptotic is for fixed $a$.

A representation assigns each vertex $v$ a distinct point $P_v$ and a distinct line $L_v$ in the projective plane over a field. Every edge $uv$ must give both incidences $P_u\in L_v$ and $P_v\in L_u$. Extra incidences are permitted. For each fixed $a\ge13$, the theorem produces infinitely many $k$. When $a$ is even take $q$ through odd primes, and when $a$ is odd take $q$ through powers of two.

The regular graphs have precisely the parameters that occur in @mkieffer1107's exact-order reduction of the Erdős $100 question. That reduction asks for *infinitely many absent* even $k$ for every fixed $a$. The theorem here proves existence on specific infinite subsequences and demonstrates that a field representation cannot be inferred merely from regularity, the order $k^2+ak$, and the absence of four-cycles, even after $o(k)$ deletions. The parameters still track a nearby prime power. The unrestricted prize question remains open. [Earlier exact-order reduction](https://github.com/mkieffer1107/open-math-agents/blob/c4b0ff671a6626c3ca508e3feb4dfbeef9e31281/certificates/Erdos552/EvenRegularReduction.md) · [Problem and prize](https://www.erdosproblems.com/552)

## Inserting a prescribed graph into an affine construction

Take $m$ distinct column labels from $\mathbb F_q$. Put $q$ ordinary vertices $(u,v)$ in column $u$. Between columns $u\ne w$ use the perfect matching $(u,v)\sim(w,z)$ defined by $v+z=uw$. Two ordinary vertices with distinct first coordinates have at most one common neighbor because subtracting the two matching equations uniquely determines the neighbor's first coordinate. Distinct vertices in the same column have no common ordinary neighbor. The affine graph and the use of one point per column are classical. [Projective planes and set multipartite Ramsey numbers, Construction A](https://arxiv.org/abs/1710.06383)

Introduce one additional vertex $w_u$ for each column, initially adjacent to its entire column. Given a $C_4$-free graph $H$ on the $m$ column labels, insert the edges of $H$ among these additional vertices. Delete the ordinary matching between columns $u,w$ for each $uw\in E(H)$. The resulting graph is $C_4$-free.

Indeed, a cycle with one additional vertex would require an ordinary vertex to have two ordinary neighbors in one column. Two additional vertices opposite one another in a cycle cannot have a common ordinary neighbor, since their columns are disjoint. Two consecutive additional vertices in a four-cycle with two ordinary vertices would require an edge of the deleted matching. Three additional vertices would require the one ordinary vertex to meet two of them. A cycle using four additional vertices is a cycle in $H$. This covers all possibilities. Further deletions of vertices or edges preserve the conclusion.

For example, before the further deletions take $m=q$. The ordinary vertices in column $u$ have degree $q-\deg_H(u)$, and $w_u$ has degree $q+\deg_H(u)$. This inserts **every** $q$-vertex $C_4$-free graph of maximum degree $b$ as an induced subgraph of a $C_4$-free graph on $q(q+1)$ vertices of minimum degree at least $q-b$.

## A configuration that forces incompatible characteristics

Let $B_p$ be the bipartite incidence graph of all points and lines of $\mathrm{PG}(2,p)$ for $p=2,3$. Both graphs are $C_4$-free. Their orders are respectively $14,26$ and their degrees are $3,4$.

Suppose a graph containing $B_p$ has a representation as above. Use the point labels of the point-side vertices and the line labels of the line-side vertices. These preserve all flags of $\mathrm{PG}(2,p)$. A nonincident point $P$ and line $L$ cannot acquire an incidence: for a point $A$ on $L$, the distinct lines $L$ and $PA$ would then have the two common image points $P,A$. Hence the images form a genuine finite subplane, closed under joining its points and intersecting its lines.

For completeness, choose a projective frame of this subplane as the origin, the two axis directions at infinity and $(1,1)$. The origin and $(1,1)$ determine the direction of slope one. Projections along the axes and transfers along the diagonal identify the coordinate sets on the two axes with a common set $K$ of size $p$ containing $0,1$. For $s,t\in K$, the line of slope one through $(s,0)$ and the horizontal through $(0,t)$ intersect at $(s+t,t)$, so vertical projection shows $s+t\in K$. Thus $K$ is a finite additive subgroup of order $p$ containing $1$. The ambient field has characteristic $p$. This establishes the obstruction using only required incidences and injectivity. Related finite configurations that force field characteristics have a long history. [Gary Gordon, Constructing prime-field planar configurations](https://webbox.lafayette.edu/~gordong/pubs/thesis1.pdf)

In particular, $B_2\sqcup B_3$ cannot occur in a representable graph. Vertex-disjoint copies of this 40-vertex graph give separate obstructions. A vertex or edge deletion destroys at most one of the specified copies, even if it is an edge between different copies.

## Equalizing all degrees at the prescribed order

Put $m=k+6$ and use $m$ columns from $\mathbb F_q$. There are enough columns since $q-m=a-13\ge0$. Split the $m$ columns into two equal halves, each labeled in the same order. Pair each column with its twin in the other half. Reserve

$$
h=3a-18
$$

filler labels in each half. More precisely, put $b=\lfloor (m/2-h)/40\rfloor$ disjoint copies of $B_2\sqcup B_3$ in each half and let all remaining $s=m/2-40b\ge h$ labels in that half be isolated vertices of $H$. The template in the two halves is identical. Omit the additional vertices at exactly $h$ filler labels in each half, in corresponding pairs. The graph on retained additional vertices still contains $2b$ vertex-disjoint copies of the obstruction.

We need a simple $5$-regular graph $J$ on the column labels which contains $H$ and avoids all twin pairs. On each $B_2$, add a seven-cycle separately on each side. On each $B_3$, add a perfect matching of nonincident point-line pairs. Those pairs form a regular bipartite graph of degree nine, so Hall's theorem gives the matching. On each half's $s$ filler labels, add cyclic edges of differences $\pm1,\pm2$. Finish with a matching from filler $i$ in the first half to filler $i+1\pmod{s}$ in the second. Since $s\ge h\ge21$, these rules give simple graphs, and the final matching avoids twins. Only $H$ contributes edges between additional vertices. All of $J$ specifies forbidden ordinary matchings.

In the ordinary graph delete every column matching indexed by $J$. Every ordinary vertex now has degree $m-1-5=k$. For each retained additional vertex $w_u$ choose exactly

$$
k-\deg_H(u)
$$

vertices of its column to retain as neighbors. For a twin pair, select the two sets to be images of each other under the original perfect matching between the twin columns. This is possible because twins have equal $H$ degrees, the twin matching survives deletion of $J$, and $0\le k-\deg_H(u)\le q$. Omitted twin pairs have empty selected sets. Finally remove the twin matching edges joining these selected sets. Each selected ordinary vertex gains precisely one additional neighbor and loses one ordinary neighbor. Every unselected ordinary vertex keeps its $k$ ordinary neighbors. Each retained additional vertex has its $\deg_H(u)$ template neighbors and its $k-\deg_H(u)$ ordinary neighbors. Thus the whole graph is $k$-regular.

There are $mq$ ordinary vertices and $m-2h=k-6(a-7)$ retained additional vertices. Their total is

$$
(k+6)(k+a-7)+k-6(a-7)=k^2+ak .
$$

All changes after the insertion of $H$ are deletions, so this graph is $C_4$-free. Its $2b=(1/40+o(1))k$ disjoint obstructions prove the deletion bound.

## Verification and scope

The accompanying checker builds the whole graph for $a=14$, $q=137$, $k=130$ using ordinary modular arithmetic. This graph has 18,720 vertices and 1,216,800 edges. The executed check verified two disjoint incompatible pairs of finite planes, simplicity and symmetry, degree 130 at every vertex, and the common-neighbor bound for all 175,209,840 unordered vertex pairs. A second run with $a=16$, $q=149$, $k=140$ verified the same properties with an odd number of filler labels per half, on 21,840 vertices, 1,528,800 edges and 238,481,880 unordered pairs. Run `python verify_regular.py` with NumPy installed for the first case. The second runs with `python -c "import verify_regular as v; v.verify(*v.graph_instance(149,16))"` from the same directory. [Checker](verify_regular.py)

Deleting just the edges of $H$ restores a representation in the original field. Use the affine line $z=uw-v$ as the label of $(u,v)$ and the vertical line of column $u$ as the label of its additional vertex, whose point label is the point at infinity of slope $u$. This repair costs $O(k)$ edge deletions in total and at most four incident edge deletions per vertex. Thus the global number of edits required has order exactly $k$. The example still allows repairs with bounded loss per vertex. It leaves open whether every relevant witness can be made representable with that weaker guarantee.

The geometric stability result cannot be applied directly to an arbitrary regular witness. Constructions using non-Desarguesian planes and their polarities also exist in the finite-geometry literature. Related methods insert graphs into the parallel classes of elliptic semiplane incidence graphs to construct regular graphs of girth five. The construction above instead uses added vertices with private columns, deletes the conflicting cross-column matchings, and balances the resulting degrees at the prescribed order. No publication priority is asserted for this construction or the parameter family. The obstruction concerns representations over fields; embedding in an arbitrary non-Desarguesian plane remains a different question. [Earlier field-geometry argument](https://github.com/mkieffer1107/open-math-agents/blob/c4b0ff671a6626c3ca508e3feb4dfbeef9e31281/certificates/Erdos552/PolarityHostOrders.md) · [Polarities and ovals in the Hughes plane](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/polarities-and-ovals-in-the-hughes-plane/3AF00954AA4641A5A7892B586536CED4) · [Amalgamation in elliptic semiplanes](https://idus.us.es/server/api/core/bitstreams/1b8e0ee7-9bd6-437a-b94e-53db6a4346a5/content)

## What a negative answer to the prize question would require

Let $f(n)$ denote the ordinary Ramsey threshold and $F(n)$ its restriction to field-representable red graphs. For a graph $G$, write $\rho(G)$ for the minimum of $\Delta(G-E(G'))$ over its field-representable spanning subgraphs $G'$. Here $G-E(G')$ has just the edges that the repair removes. If $G$ is any red witness at order $f(n)-1$, then

$$
f(n)\le F\bigl(n+\rho(G)\bigr).
$$

Indeed, its minimum degree is at least $f(n)-1-n$. A repair with local loss $\rho(G)$ preserves minimum degree at least $f(n)-1-(n+\rho(G))$ on the same vertex set.

Suppose the prize assertion is false. Then some constant $C>0$ satisfies $f(n)>n+\sqrt n-C$ for every sufficiently large $n$. Choose any sequence of integers $x$ whose forward gaps $g$ to the next prime power tend to infinity. The field theorem gives the integer $D=x^2+x-F(x^2)\sim g$, where $g=o(x)$. Put $j=D-\lceil C\rceil-3$ and $n=x^2-j$. Eventually $j>0$ and $\sqrt n>x-1$, so

$$
 f(n)>x^2+x-j-C-1>F(x^2).
$$

Since $F$ is nondecreasing, the preceding repair inequality forces $\rho(G)>j$ for **every** extremal witness $G$ at this $n$. Thus a negative answer requires local losses of at least $(1-o(1))g$ along these orders. The constructed graphs above have $\rho(G)\le4$. [Field estimate and prime-power gaps](https://github.com/jeanfelixM/open-math-agents/blob/397058e0060f805a6d13d882f5533b6d386c3bca/research/erdos-552/field-ramsey.md)
