# A weight-preserving bijection for Sulanke's recurrence in every dimension

The [question of Tri](https://mathoverflow.net/questions/348907/seeking-bijective-proof-of-a-recurrence-for-generalized-narayana-numbers) asks for a bijective proof of [Sulanke, Proposition 9](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r54/pdf/). The [site entry](https://lefttosolve.com/p/mo-348907) tests a few small instances. Here is a construction in all dimensions using the involution principle. Its running time can be large. It uses no rankings by equal cardinality and takes no counting formula as input.

Write $\mathcal C(d,n)$ for words with $n$ copies of each $X_1,\dots,X_d$ and with the prefix counts weakly increasing from letter 1 to letter $d$. An ascent is a consecutive pair $X_i X_j$ with $i<j$. Write $N(d,n,k)$ for the number with $k$ ascents, taken as zero outside the possible range. Write $M(d,u)$ for weak lists of length $d$ from $0,\ldots,u$, equivalently the $d$-subsets of $[u+d]$ by adding the successive indices. We assume $d\ge2,n\ge2$. The construction also works for $n=1$ with the empty shorter path.

The left objects are paths $P\in\mathcal C(d,n)$ with $k$ ascents together with a list in $M(d,n-1)$. Put $B=(d-1)(n-1)$. The right objects have a path $Q\in\mathcal C(d,n-1)$ with $\ell$ ascents, a choice of $h=k-\ell$ of $B-\ell$ places, and a weak list of length $d-h$ from $0,\ldots,n+\ell+h-1$. We will give a reversible procedure between them, proving
$$
\binom{n+d-1}d N(d,n,k)=
\sum_{0\le h\le\min(k,d)}\binom{B-k+h}{h}
\binom{n+k+d-h-1}{d-h}N(d,n-1,k-h).
$$
A term with an impossible path contributes no objects.

## Two cancellation rules

All sets will be finite and all factor positions distinguished, even when the factors look alike. A signed weighted set has a sign and a nonnegative integer grade on each object. Products add grades and multiply signs. A signed correspondence $A\simeq B$ pairs opposite signs of equal grade in the disjoint union $A\sqcup(-B)$, meaning that the signs on the second side are reversed. Ordinary bijections preserving sign and grade are special cases. One can compose such correspondences by walking alternately through the two pairings, identifying the two intermediate copies. Each walk started at an endpoint must finish at an endpoint since the graph is finite of maximum degree two and has degree two on intermediate vertices. The reverse walk is the inverse. The paired endpoints have opposite signs in the outer signed union. One can also multiply by any fixed signed weighted set by carrying that extra object along.

Suppose $A,B$ are positive and we have $A\times C\simeq B\times C$ where $C$ has just one grade-zero object and that object is positive. We get a genuine grade-preserving bijection $A\to B$. Work inductively in total grade $v$. Besides the given pairing, pair each $(a,c)$ of grade $v$ with $|c|>0$ to $(b,c)$ on the opposite side by the already constructed bijection at grade $v-|c|$. These are opposite signs even for negative $c$. The unpaired ends are precisely the copies with the zero decoration. Follow alternating paths. Each goes from the left to the right, since the endpoints must have opposite signs and the zero decoration is positive. This describes the algorithm in both directions. The positive, ungraded version with an extra copy indexed by a smaller parameter follows by the same alternating-path procedure.

## A bijection for an extra row of a box

Write $P(d,n,s)$ for weakly increasing $d\times n$ arrays in both directions with entries between $0$ and $s$ inclusive. Permuting the side lengths gives a volume-preserving bijection of boxes. Reverse the row and column indices to view an array as the heights of a down-set of unit cubes and permute the coordinates. We will need, for all $s\ge0$,
$$
P(d,n,s)\times M(d,n-1)
\longleftrightarrow
P(d,n-1,s)\times M(d,n+s-1).\tag{1}
$$
This step is proved constructively next.

Write $B_j$ for the two choices $+$ of grade zero and $-$ of grade $j$. For any strictly increasing vector $x=(x_1,\dots,x_r)$ of nonnegative integers form the set $G(x)$ of triangular arrays with top row $x$. Below a row $z$ of length $m$ the next row $y$ satisfies $z_i\le y_i<z_{i+1}$ for $1\le i<m$. Grade an array by the sum of all the entries below the top, minus $e(x)=\sum_i(r-i)x_i$, its minimum. We construct
$$
G(x)\times\prod_{1\le i<j\le r}B_{j-i}\ \simeq\
\prod_{1\le i<j\le r} B_{x_j-x_i}.\tag{2}
$$

To see the moves in (2), add $e(x)$ to both grades for the moment. The right side is a tournament on $[r]$. In edge $i<j$ choose the winner $i$ with positive sign or $j$ with negative sign, and charge the winner's $x$ value. For any repeated win count transpose the labels of the lexicographically first pair with equal wins. This reverses sign (a transposition reverses the order on an odd number of vertex pairs), preserves the vector of scores, and is involutive. With distinct scores the scores are $0,\ldots,r-1$ and the tournament is forced by them, as seen by removing the unbeatable vertex. Thus the survivors are permutations of the exponents $r-1,\dots,0$, assigned as $a_1,\ldots,a_r$ to $x_1,\ldots,x_r$. The sign is that of the permutation relative to decreasing order, and the grade is $\sum_i a_i x_i$. Call this signed set $D(x)$.

The left side with the added grade is trivial for $r=1$. Fix its first lower row $y$, and inductively apply the same correspondence to the smaller triangle, keeping the contribution $\sum_i y_i$ of this row. The additional factors are one $B_j$ for each $1\le j<r$ from the pairs with last vertex $r$. This reduces the problem to the following explicit correspondence with $D(x)$.

The exponents in $D(y)$ increased by one are a permutation $a_1,\ldots,a_{r-1}$ of $r-1,\dots,1$. Attach to $y_i$ the bit $\epsilon_i$ of $B_{a_i}$. Its contribution with the row and bit included is $a_i z_i$ for $z_i=y_i+\epsilon_i$, and its additional sign is $(-1)^{\epsilon_i}$. If any $z_i$ is strictly between $x_i$ and $x_{i+1}$, take the first and change the bit while keeping $z_i$ fixed. This is a sign-reversing involution. Otherwise each $z_i$ is one endpoint, the left with bit zero or the right with bit one. For the first adjacent coincidence $z_i=z_{i+1}$ swap the two exponents, leaving the endpoint bits in those positions. Their combined sign from bits stays fixed and the permutation sign changes. This is another sign-reversing involution. The surviving endpoint list omits one $x_j$, using all left endpoints before it and right endpoints after it. Insert exponent zero there. This is a bijection with $D(x)$, since deleting the zero recovers the omitted endpoint and all bits. Its sign agrees because the zero moved $r-j$ places left in decreasing order, just the number of right endpoints. This proves (2) by composition and removal of the common grade shift.

Now take $r=d+s$ with $x_i=i-1$ for $i\le d$ and $x_i=i-1+n$ for $i>d$. Subtract $i-1$ at index $i$ in every row. The arrays now interlace weakly between the entries in the row above. At depth $t$ below the top, position $i$ is forced to zero for $i+t\le d$ and to $n$ for $i>d$. The remaining positions are indexed by
$$
 (i,b),\quad 1\le i\le d,\quad 1\le b\le s,\quad b=i+t-d .
$$
Each entry lies between its neighbors at $(i,b-1)$ and $(i+1,b)$, with boundary values $0$ and $n$, respectively. These are precisely $P(d,s,n)$, and their sum is the normalized grade. Transpose the box as above to obtain $P(d,n,s)$. The cross factors on the right of (2) are $B_{n+a+b-1}$ for $1\le a\le d,1\le b\le s$, taking $a=d+1-i$ and $b=j-d$. The remaining factors are independent of $n$.

Apply (2) also with $s=1$ and height parameter $n-1$, giving $P(d,1,n-1)=M(d,n-1)$. The extra cross factors are $B_{n+a-1}$ for $1\le a\le d$. They complete the previous range to $0\le b\le s$. On the other side of (1), the corresponding cross factors are $B_{n-1+a+b-1}$ for $1\le b\le s$ and the extra $B_{n+s+a-1}$. These give the very same list, just by shifting the index. Use this rearrangement, with the within-group factors unchanged, to join the two correspondences. For definiteness apply (2) first to the box then to the list on each side, undoing the two in reverse order when traversing backwards. The products on the left of (2) have the same auxiliary bit sets on the two sides. Their joint grade-zero decoration is unique and positive. Graded cancellation therefore gives (1). Empty boxes at $s=0$ are included.

## From the box to the path

A member of $P(d,n,s)$ is equivalent to a path $P\in\mathcal C(d,n)$ with $a$ ascents and $s-a$ identical bars distributed into the $dn+1$ gaps of the word including both ends. Sort the cells by entry, breaking ties by row from top to bottom and then by column. Record a step $X_{d+1-i}$ for row $i$. This is a path since every prefix is a down-set. Every ascent is a strict change of value. Place a bar for each unit increase in value between consecutive cells, including the initial and final differences from 0 and to $s$, and remove one bar at each ascent. Conversely restore those bars and fill the next cell in each prescribed row with the current bar count. The path ensures order in each column, and within a tied value the row indices are weakly increasing. This proves the equivalence. Use the same rule with $n-1$ columns on the right of (1).

Fix a shorter path $Q$ with $p=d(n-1)$ steps and $\ell$ ascents, and set $R=s-\ell$. There are $R$ bars in its $p+1$ gaps. Call special the initial gap, all gaps immediately after a letter $X_d$, and all ascent gaps. These are disjoint, $n+\ell$ in number. This leaves $B-\ell$ ordinary gaps. In particular every shorter path has $\ell\le B$.

View the list in $M(d,n+s-1)$ as $d$ identical stars in $n+s$ ordered slots. Use one slot at the end of every special gap, and one just before each of the $R$ bars in any gap. Read these slots from left to right. Thus a nonempty string of bars and stars in an ordinary gap has to end with a bar. Let $h$ ordinary gaps have at least one star. Mark their subset and delete the last bar in each of these $h$ gaps. Remove the remaining $R-h$ bars, recording their multiplicities in the $p+d+1$ gaps of the combined shorter word and its stars. The residual stars are now distributed among the $n+\ell$ special gaps and the $h$ marked ordinary gaps, with at least one in each marked gap. Reserve one in each marked gap. The other $d-h$ stars give the list of length $d-h$ in $0,\ldots,n+\ell+h-1$. Every operation is reversible. Restore the stars to the shorter word, put back the recorded bars in the $p+d+1$ gaps, and append a bar to each marked ordinary gap. This recovers exactly the allowed slots, even for gaps containing several stars or bars.

We have thus produced, for each $s$, a bijection from the union over $k\le s$ of left objects decorated by $s-k$ bars in $dn+1$ gaps to the corresponding union of right objects with exactly the same kinds of decorations. The value on the right is $k=\ell+h$. To remove decorations at the desired $k$, take $s=k$ and use the previously constructed bijections for the smaller indices to pair the decorated terms carrying at least one bar, leaving their bar vectors unchanged. Follow alternating paths as in the cancellation rule. The unpaired ends have no bars and give the required bijection in either direction. At $k=0$ no lower-index calls are required, so this is a finite recursive algorithm for arbitrary $k$.


## A Gaussian-binomial refinement

Write $\operatorname{co}(P)=\sum_{i\text{ ascent}}(dn-i)$ for a long word and use $p-i$ for a shorter word. In this formula positions are numbered from 1. Put $N_q(d,n,k)=\sum_{P:\operatorname{asc}(P)=k}q^{\operatorname{co}(P)}$. Write $\left[{m\atop j}\right]_q$ for the weight enumerator of $M(j,m-j)$ by sum of entries, using zero for an impossible choice. The preceding bijection proves
$$
\left[{n+d-1\atop d}\right]_q N_q(d,n,k)=
\sum_{0\le h\le\min(k,d)} q^{h(n+k-1)}
\left[{B-k+h\atop h}\right]_q
\left[{n+k+d-h-1\atop d-h}\right]_q N_q(d,n-1,k-h).
$$

Indeed the volume of the filled array is the co-index of the path plus, for every extra bar, the number of letters to its right. Add the sum of the extra list. On the right every star initially contributes its slot index from zero, the number of bars strictly before it plus the number of special gaps strictly earlier. Thus each bar contributes the number of letters and stars strictly to its right. For surviving bars this agrees with the long-word contribution because $p+d=dn$.

Number the shorter gaps $g=0,\ldots,p$ and write $S,H$ for the special and marked subsets. Each deleted bar at $g\in H$ contributes $p-g$ and one per star in a strictly later gap. Therefore each star, after including these latter contributions, has weight index $r(g)=|\{u\in S\cup H:u<g\}|$. The unreserved stars give precisely the sum of the residual list. The $h$ reserved stars and the remaining parts of the deleted bars give
$$
\sum_{g\in H}(p-g+r(g))=hp-\sum_{g\in H}o(g)+\binom h2,
$$
where $o(g)$ is the zero-based rank of $g$ among ordinary gaps. Put $m=B-\ell$. The reverse ranks $m-1-o(g)$ constitute an $h$-subset of $0,\ldots,m-1$. Sort them and subtract $0,1,\ldots,h-1$ to get a list $V$ in $M(h,m-h)$. The last display equals $\sum V+h(p-m+h)=\sum V+h(n+k-1)$. This gives the two Gaussian binomials and the displayed power. Each step of the final alternating path preserves the grade with the bars included, by induction, so the undecorated bijection preserves the claimed weight.


Equivalently one can use the sum of ascent positions. Reverse a word and replace $X_i$ by $X_{d+1-i}$. At any prefix the count of each new letter is $n$ minus the old count of the reversed-index letter in the complementary prefix. This preserves legality and sends an ascent at $i$ to an ascent at $dn-i$. Apply the involution to the long path before the map, and to the shorter path after it, carrying the marked ordinary **ranks** and the residual list along.

## A small example

Take $(d,n)=(3,2)$ and start with $P=323121$ and the all-zero list of length three. The ascents are at 2 and 4 and its weight exponent is $4+2=6$. The map in [bijection.py](bijection.py) returns $Q=321$, with marked ordinary gaps 2 and 3 and residual list $(0)$. Here $\ell=0,h=2$, and the right weight is $2(2+2-1)=6$. The successive multisets of free bar positions at the shorter-word side of the final alternating path are $\{5\},\{4,5\},\{4\},\{2,5\},\varnothing$. The example genuinely uses lower-index calls.

The proof above is self-contained. For related algorithms in enumerative combinatorics see the signed-set calculus in [Fischer and Konvalinka, Section 2](https://arxiv.org/abs/1910.04198) and a different direct bijection for the tableau hook-content formula in [Krattenthaler, Section 2](https://arxiv.org/abs/math/9807068). Neither formula is invoked in (2). The method uses ordered interlacing arrays and cancellation. The stationary noodle probability estimate is not an input.
