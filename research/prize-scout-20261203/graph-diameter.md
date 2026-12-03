# A diameter-three restriction for the Erdős–Gyárfás problem

3 December 2026

**Theorem.** Suppose a finite simple graph of minimum degree at least three has no cycle of length $2^k$ for any $k\ge2$. Among all such graphs, choose $G$ of minimum order, breaking ties by minimum size. Write $n=|V(G)|$ and $\Delta=\Delta(G)$. If $G$ has diameter at most three, then

$$n\le 6\Delta+4.$$

**Corollary.** Using Ducoffe and Dumitru's reported verification of every order through 40, a globally minimal counterexample of diameter at most three must have maximum degree at least seven. The theorem itself uses no computer search. Global minimality matters here because passing to a smaller counterexample may increase its diameter. [Ducoffe and Dumitru, Table 1 and §§5.6–5.7](https://arxiv.org/html/2609.28594v1#S5)

## Structural facts from minimality

Let $H$ be the set of vertices of degree at least four, $h=|H|$, and $L$ the set of vertices of degree three. The graph is connected by minimality. The following facts are Ducoffe and Dumitru's Lemma 3.2, Proposition 3.4 and Lemma 3.5. We give their short arguments to specify exactly what the counting proof uses. [Ducoffe and Dumitru, §3](https://arxiv.org/html/2609.28594v1#S3)

1. The set $H$ is independent. Otherwise deleting an edge between two members of $H$ would preserve minimum degree at least three. Every member of $L$ has a neighbor in $L$, since a vertex with only higher-degree neighbors could be deleted. In both operations no new cycle can appear.
2. Let $L_i$ consist of the vertices of $L$ with exactly $i$ neighbors in $H$. Thus $i\in\{0,1,2\}$. Counting edges between $H$ and $L$ gives $4h\le 2|L|$.
3. If $h\ge2$, then $|L_2|\le2h-3$. Form a graph $M$ on $H$ by adding an edge between the two neighbors in $H$ of each member of $L_2$. Parallel edges would give a 4-cycle in $G$. A simple cycle of power-of-two length in $M$ would lift, by inserting the defining cubic vertices, to a simple cycle of twice that length in $G$. Any subgraph of $M$ of minimum degree at least three would therefore give a counterexample of smaller order. So $M$ is 2-degenerate and has at most $2h-3$ edges. If $h\le1$, then $L_2$ is empty.

In particular there is a cubic vertex in $L_0\cup L_1$. For $h\ge2$ this follows from $|L_2|<2h\le |L|$. For $h\le1$ it follows from the observation in fact 3 and the existence of cubic vertices.

## Counting from a cubic root

Fix a root $r\in L_t$. Each vertex within three edges of $r$ terminates a shortest path from $r$. We may consequently bound layer sizes by counting nonbacktracking walks, allowing the same vertex to appear repeatedly in the count.

The first layer has size three. The second layer has size at most $t(\Delta-1)+2(3-t)=6+t(\Delta-3)$. For the third layer, consider each of the three possible first edges. When its far endpoint is in $H$, its other neighbors are cubic, so at most $(\Delta-1)2$ walks extend to length three. When its far endpoint is cubic, there are at most two choices for the second edge and at most $\Delta-1$ for the third. The diameter hypothesis now gives

$$n\le 6\Delta+4+t(\Delta-3). \tag{1}$$

Suppose $n>6\Delta+4$. By (1), $L_0$ is empty and $\Delta\ge4$. Hence $L_1$ is nonempty. If two members of $L_1$ were adjacent, take the first as root. The second has a further cubic neighbor, reached by a two-edge walk from the root. This particular prefix has at most two continuations in place of the $\Delta-1$ charged in (1). The saving $\Delta-3$ reduces the $t=1$ bound to $6\Delta+4$, a contradiction.

It follows that each member of $L_1$ has two distinct neighbors in $L_2$. Each member of $L_2$ has only one cubic neighbor, so

$$2|L_1|\le |L_2|. \tag{2}$$

Choose any $r\in L_1$. Its unique neighbor in $H$ accounts for one high-degree vertex. Through the other two first edges, which go to $L_2$, a walk of length two can reach at most four high-degree vertices. A third step in either of those branches reaches a cubic vertex. Through the first edge into $H$, there are at most $\Delta-1$ further cubic vertices at the second step. Each already has a high-degree neighbor and can have at most one more at the third step. Every high-degree vertex is within three steps of $r$. Thus

$$h\le 1+4+(\Delta-1)=\Delta+4. \tag{3}$$

Here $h\ge2$, because (2) and $L_1\ne\varnothing$ imply that $L_2$ is nonempty. Combining (2), (3) and fact 3 gives

$$n=h+|L_1|+|L_2|\le h+\tfrac32(2h-3)\le4\Delta+\tfrac{23}{2}\le6\Delta+4,$$

where the last inequality uses $\Delta\ge4$. This contradiction proves the theorem.

## Prior work and scope

Carr proves the conjecture for every graph of diameter two and minimum degree at least three. Temeller's diameter-three result requires minimum degree at least four. A globally minimal counterexample has minimum degree exactly three by fact 1. Ducoffe and Dumitru prove the structural inputs and report exhaustive computations, including all graphs through order 40. They give their encodings, solver versions and outputs and explain that they did not request resolution proofs. We have checked the deduction above and have not replayed those runs. A search of these sources and of subsequent work on the diameter-three case found no published stronger result implying this bound for globally minimal counterexamples. This is a bounded literature check. [Carr](https://arxiv.org/abs/2508.19302) · [Temeller's result](https://github.com/zey9310/zey9310-math/issues/1) · [Ducoffe and Dumitru](https://arxiv.org/html/2609.28594v1)

The unrestricted conjecture remains open. Duran Ballester's August 2026 manuscript claimed a full proof. The author's October revision explicitly leaves six outcomes open. [August deposit](https://zenodo.org/records/22019344) · [Author's October revision](https://github.com/FragileTech/hypostructure/blob/ce38eab15f90798d11e2455d7df769571e77e5fe/to_formalize/erdos_64_proof.tex)

## Prize provenance

Left to Solve and Thomas Bloom's catalogue list **US$1,000** for Erdős problem 64. The older UC San Diego collection, developed as a student project under Fan Chung, gives **US$100 for a proof and US$50 for a counterexample**. The two catalogues disagree on the amount. We found no original offer establishing a $1,000 payment for a counterexample. No prize is claimed for this structural restriction. [Left to Solve](https://lefttosolve.com/p/Erdos64.erdos_64) · [Bloom's entry](https://www.erdosproblems.com/64) · [UC San Diego's entry](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/PowerOfTwoCycles.html) · [About the UC San Diego collection](https://mathweb.ucsd.edu/~erdosproblems/SiteDetails.html)

Erdős gives the finite minimum-degree-three question in 1994, §2.3, and 1995, §II.3. Neither passage attaches a prize. The offer on the following page of the 1995 paper concerns the existence of a zero-density set of cycle lengths unavoidable at sufficiently high edge density. [1994 paper, p. 265](https://mathematica-pannonica.ttk.pte.hu/articles/mp05-2/mp05-2-261-269.pdf#page=5) · [1995 paper, §§II.3–4](https://users.ime.usp.br/~yoshi/resenhas/abstracts/Erdos.pdf#page=9)
