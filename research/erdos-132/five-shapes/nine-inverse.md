# Angular shapes of nine concyclic points with at most eight distances

Identify a fixed circle with the additive group of angles $\mathbb T=\mathbb R/\mathbb Z$. Write $C_s=\{j/s:0\le j<s\}$. An angular arithmetic progression is a set of equally spaced successive powers of one rotation, whose order may be finite or infinite.

**Proposition.** Suppose $A\subset\mathbb T$ consists of nine distinct angles whose points on the circle realize at most eight positive chord lengths. Up to rotation, one of the following holds.

1. $A$ is contained in the vertices of a regular $s$-gon for some $9\le s\le17$.
2. $A$ consists of two rotated regular pentagons with one vertex removed. The difference between the two pentagon angles has order at least four, or infinite order, in $\mathbb T/C_5$.
3. $A$ consists of three equilateral triangles with angles $C_3,d+C_3,2d+C_3$. The image of $d$ in $\mathbb T/C_3$ has order at least six or infinite order.
4. $A$ is a nine-term angular arithmetic progression with step of order at least eighteen or infinite order.
5. $A$ lies on a regular 18-gon and takes one vertex from each antipodal pair.

This is a necessary list. In the last case arising from the proof, every angular difference in $C_{18}$ other than the half-turn occurs. Some choices of nine antipodal representatives can instead have fewer differences.

## Aperiodic differences

For a finite set $B$ of $m\ge2$ angles let $D=B-B$. Its stabilizer is $\{g:D+g=D\}$, and $D$ is aperiodic if this group is trivial. We first prove the following consequence of Kemperman's structure theorem: if $D$ is aperiodic and $|D|=2m-1$, then $B$ is an angular arithmetic progression or is contained in a regular $2m$-gon with $D=C_{2m}\setminus\{1/2\}$.

Translate $B$ so that it contains $0$ and work in $G=\langle D\rangle$. Lev's Theorem 2 applies to the pair $(B,-B)$ by equality in the cardinality bound and aperiodicity of the sum. In its non-elementary alternative, there is a nontrivial finite proper subgroup $H<G$ such that $B$ is a union of full $H$-cosets and one subset of another coset. At least one full coset occurs, since confinement of $B$ to one coset would give $G\subseteq H$. Differences involving any full coset fill their output coset. Differences within the remaining subset lie in $H$, already filled by differences within a full coset. Thus $D$ would be $H$-periodic. The pair is therefore elementary. [V. F. Lev, *Critical pairs in abelian groups and Kemperman's structure theorem*, Theorem 2, especially (i)–(ii)](https://arxiv.org/pdf/math/0508179#page=8)

Type I would require $m=1$. In type III the difference set is an entire coset of a nontrivial finite subgroup, again periodic. Type II gives a progression with step of order at least $2m-1$. Order exactly $2m-1$ makes $D$ a subgroup and is excluded. In type IV, $B$ is contained in a coset of a finite subgroup $F\le G$ of order $2m$. Consequently $D\subseteq F$ gives $G=F$. In the circle the subgroup of order $2m$ is $C_{2m}$, of which $D$ omits a single element. Symmetry $D=-D$ forces that element to be its own negative, and $0\in D$, so the omitted element must be $1/2$. Exactly one element in each antipodal pair belongs to $B$ after rotation. The proof also applies in $\mathbb T/C_s$, which is isomorphic to $\mathbb T$ by multiplication by $s$. [Lev, elementary types and their sumsets, §3](https://arxiv.org/pdf/math/0508179#page=6)

## The stabilizer calculation

Let $D=A-A$. Each positive chord length corresponds to one pair of opposite nonzero differences, or to the single difference $1/2$. Hence $|D|\le17$. The stabilizer of $D$ is finite, since translation of any fixed member injects it into $D$. Write this stabilizer as $C_s$ and let $t$ count the $C_s$-cosets meeting $A$. Then $ts\ge9$ and Kneser's theorem gives

$$
17\ \ge\ |D|\ \ge\ (2t-1)s.
$$

This use of Kneser's theorem for circular chord sets follows Momihara and Shinohara. [Kneser's theorem in Lev, Theorem A](https://arxiv.org/pdf/math/0508179#page=3) · [K. Momihara and M. Shinohara, *Distance Sets on Circles*](https://doi.org/10.4169/amer.math.monthly.124.3.241)

When $s=1$, the inequality gives $|D|=17$, and the aperiodic result gives alternatives 4 and 5. Suppose $s>1$. If $t=1$, then $D=C_s$, giving alternative 1. For $t=2$, the inequalities force $s=5$. The occupied cosets have sizes five and four, and $D$ consists of three full cosets. If their quotient separation had order at most three, the quotient difference set would be a subgroup, contrary to its trivial stabilizer. This gives alternative 2. At $t=4$ one needs $s\ge3$, which gives $|D|\ge21$. At $t\ge5$ even $s=2$ gives $|D|\ge18$.

Finally, $t=3$ forces $s=3$. The three occupied cosets are full, and the difference set of their images in $\mathbb T/C_3$ is aperiodic because $C_3$ was the full stabilizer of $D$. This image has exactly five elements in its difference set: its size is at least five by Kneser's inequality, and $|D|$ is a multiple of three at most seventeen. Apply the aperiodic result with $m=3$. The progression option gives alternative 3. In the other option, on a regular hexagon one chooses one point from each opposite pair. Of the eight choices, six are the three consecutive vertices starting at each vertex, and the remaining two are the alternating triangles. Each alternating triangle has just three angular differences. Thus this option also gives a progression and completes the list.

The proposition describes the circular sites. Excluding a seventeenth planar site, or counting the sites off the circle, requires additional geometric arguments.
