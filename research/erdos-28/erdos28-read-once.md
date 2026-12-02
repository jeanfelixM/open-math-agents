# Sharp read-once program size bounds for sets with bounded two-sum multiplicity

**Partial result for Erdős problem 28.** Suppose $A\subseteq\mathbb N$ is an asymptotic basis of order two and every integer has at most $K$ ordered representations as $a+a'$ with $a,a'\in A$. Write $s=\lfloor\log_2 K\rfloor$. For every fixed base $b\ge2$ and every sufficiently large digit length $m$, any deterministic read-once branching program deciding $A\cap[0,b^m)$ needs

$$
\Omega_{b,K}\!\left(b^{m/(2s)}\right)
$$

internal nodes. The next digit queried may depend on previous digits. The program may stop early and may be redesigned at each length. At square-root cardinality the exponent is optimal for finite sets with this multiplicity cap. The unrestricted Erdős–Turán conjecture, which places no computational restriction on $A$, remains open. The $500 prize concerns that unrestricted assertion. [Exact Left to Solve statement](https://lefttosolve.com/p/Erdos28.erdos_28) · [Erdős Problems](https://www.erdosproblems.com/28)

## Finite theorem

Represent every integer below $b^m$ by its unique length-$m$ base-$b$ digit vector, including leading zeroes. A deterministic read-once branching program is a finite directed acyclic graph. Each internal node queries one digit position and has at most one outgoing edge for each possible digit. Every directed root-to-terminal path queries each position at most once. Terminal nodes return accept or reject. Count the internal nodes, not the size of the input alphabet or word length.

Let $F\subseteq[0,b^m)$ be nonempty and define

$$
R(F)=\max_t\#\{(x,y)\in F^2:x+y=t\}.
$$

If $R(F)\le K$, $s=\lfloor\log_2 K\rfloor$, and a program for $F$ has $V$ internal nodes, then

$$
|F|\ \le\ K\sum_{j=0}^{s}\binom{bV}{j}\ \le\ K(1+bV)^s. \tag{1}
$$

Here a binomial coefficient outside its natural range is zero. For $K=1$ the only possibilities are singletons. An infinite basis therefore has $s\ge1$.

**Proof.** Discard rejecting paths, merge the accepting terminals into one vertex, and distinguish parallel edges by their digit labels. This gives at most $E=bV$ directed edges. A path is a sequence of edges. Every such complete path can be realized by an input because its queried positions are distinct.

Fix a complete path $P$. Starting at the root, follow $P$ until the first vertex reachable from the starting vertex by at least two distinct directed paths. Mark the final edge just traversed, restart from its endpoint, and repeat. Suppose there are $j$ marks.

For each marked segment choose two routes between its endpoints, the one used by $P$ and any other. Let $U_i$ be the union of the positions queried by the two routes for segment $i$. The $U_i$ are disjoint from one another and from the positions queried on the final suffix of $P$. Indeed, if two segments could query the same position, splice routes that do query it into the original path. This would produce a directed root-to-terminal path querying that position twice.

On each $U_i$, form two digit assignments, one for each route. Fill any positions it skips with zero. These assignments differ at the first differing edge, whose source queries the same digit on both routes. Fix the suffix digits according to $P$ and fix all other coordinates to zero. Now choose either assignment independently in each segment to form $x$, and the other assignment in each segment to form $y$. Both inputs are accepted. Their sum is constant because at each digit position the sum of their two digits is fixed. Distinct choices give different $x$. Consequently $R(F)\ge2^j$ and $j\le s$.

The marked edges encode $P$ injectively. With the starting vertex and the first marked edge known, the path to its tail is unique by the choice of the first mark. Traverse this edge and repeat from its head. The suffix to the accepting terminal is unique by the stopping rule. A fixed topological order recovers the order of the marked edges from their unordered set. Thus the number of accepting paths is at most $\sum_{j\le s}\binom{E}{j}$.

An accepting path that leaves $d$ positions unqueried represents exactly $b^d$ inputs. Complement each free digit $a$ with $b-1-a$, keeping queried digits fixed. This gives $b^d$ ordered pairs with a common sum, so $b^d\le K$. Summing the sizes of these path classes gives the first inequality of (1). For $s\ge1$, use $\binom Ej\le E^j$ and the binomial theorem to get the second inequality. The case $s=0$ follows directly. $\square$

## Consequences for an asymptotic basis

If $A+A$ contains every integer from some $n_0$ onward, then $F_m=A\cap[0,b^m)$ has at least $\sqrt{b^m-n_0}$ elements when $b^m>n_0$. Every integer in $[n_0,b^m)$ is a sum of two elements of $F_m$, and there are at most $|F_m|^2$ ordered pairs. Applying (1) gives

$$
V_m\ \ge\ \frac{K^{-1/s}(b^m-n_0)^{1/(2s)}-1}{b}. \tag{2}
$$

If the limsup of the representation function were finite, the finitely many initial values could be absorbed into a global cap. Thus the conjecture holds for every asymptotic basis having programs of size $\exp(o(m))$ even on an unbounded subsequence of digit lengths.

For a layered program with at most $W_m$ states at each of its $m$ query layers, (2) forces at least $m\log_2(b)/(2s)-O_{b,K}(\log m)$ bits of state at some layer. There is also a multiplicity estimate when $K$ varies with $m$. In a program reading a fixed permutation of all digits, there is one path per accepted word. The $j$ marked layers and, at each mark, the preceding state and digit encode the word. Hence

$$
|F_m|\le\sum_{j\le s}\binom mj (bW_m)^j. \tag{3}
$$

Take $\eta=b^{1/4}-1$ and $z=\eta/(bW_m)<1$. Multiplying (3) by $z^s$ bounds the right-hand side by $(1+\eta)^m=b^{m/4}$. It follows that if $|F_m|\ge c b^{m/2}$ and $R_m=R(F_m)$ then

$$
\lfloor\log_2 R_m\rfloor\ge
\frac{(m/4)\log b+\log c}{\log(bW_m/\eta)}.
$$

For instance, polynomial-width digit programs for an asymptotic basis force $R_m\ge\exp(\Omega(m/\log m))$. Here the maximum is taken over sums of two elements below $b^m$ and these sums are below $2b^m$.

## A matching family of finite examples

Fix $K\ge2$ and $s=\lfloor\log_2 K\rfloor$. For any sufficiently large $m$, set $a=\lfloor m/(2s)\rfloor$, $H=b^a$, and choose an odd prime $H/5\le p<H/2$. Such a prime exists by Bertrand's postulate applied at $\lfloor H/4\rfloor$. A block of $2a$ digits encodes an element of

$$
T=\{Hx+(x^2\bmod p):0\le x<p\}.
$$

This is the classical modular-parabola Sidon construction with a radix guard. If two pair sums are equal, the low digit blocks have sums less than $2p\le H$, so both their high sums and their low sums agree. Modulo $p$, the two pairs have equal sums and equal sums of squares, hence equal products since $p$ is odd. They give the same unordered pair of roots in $\mathbb F_p$. Therefore each sum has at most two ordered representations in $T$.

Concatenate $s$ such blocks independently in radix $H^2$, padding the remaining leading digits with zero. Call the resulting set $F$. Each block sum is less than $H^2$: both half-block sums are less than $H$. Thus $|F|=p^s\asymp_{b,s}b^{m/2}$ and $R(F)=2^s$. Equality follows by choosing a sum of two distinct block elements independently at all $s$ blocks. Also $|F+F|\ge |F|^2/2^s\gg_{b,s}b^m$.

There is a program with $O_{b,s}(p)$ nodes. In each block it reads the high half $x$, rejects $x\ge p$, and checks whether the low half equals the known digit string for $x^2\bmod p$. Across the high-half layers there are at most $1+b+\cdots+b^{a-1}$ prefixes. Across the comparison layers only the expected remaining suffix matters. There are at most $b+b^2+\cdots+b^a$ such nonempty strings. Both sums are $O_b(H)=O_b(p)$. Chain $s$ copies and check the fewer than $2s$ padding digits. Combining this program with (1), the minimum number of nodes is

$$
\Theta_{b,s}(p)=\Theta_{b,s}(|F|^{1/s})=\Theta_{b,s}(b^{m/(2s)}).
$$

These are finite examples with positive-density sumsets. Establishing that the infinite cofinite-sumset condition forbids a high-complexity bounded-representation set remains the missing step.

## Prior work and checks

Seda Albayrak proved the automatic-set case in 2020, with a quantitative bound on witnesses for a fixed automaton. Her proof uses freely repeatable blocks and complementary choices. Here the number of states, transition tables and digit order may depend on the input length. The marked-edge encoding supplies the finite size inequality and the examples establish its sharp exponent. A search of the literature and the Left to Solve board found the fixed-automaton theorem and other restrictions on a potential counterexample. Priority for the finite inequality has not been independently established. [Albayrak, *Sparse Automatic Sets*, Chapter 5](https://uwspace.uwaterloo.ca/items/11948f69-5970-4551-b092-0a52928d3c84) · [Left to Solve desk](https://lefttosolve.com/api/desk/board?problem=Erdos28.erdos_28)

The accompanying [verification code](check_width.py) checked 66,619 digit languages and all 531,709 accepted words in them. This includes every nonempty binary language through length four and every nonempty ternary language at length two. It checked the injectivity of marked-edge codes and directly enumerated their complementary ordered pairs. A second routine tested 5,092 accepting paths across 500 adaptive programs with early termination and merges. Direct enumeration found maximum ordered multiplicity $2^s$ in all 12 product examples with $p\in\{3,5,7,11\}$ and $s\in\{1,2,3\}$. The largest example contained 1,331 integers. The general claims rest on the proof above.

[DigitCube.lean](DigitCube.lean) formalizes the additive step in the site's own representation function. Every digit position is fixed or controlled by one of $j$ binary switches, and each switch changes a digit somewhere. The theorem proves base-$b$ injectivity, the common sum of opposite assignments and the resulting lower bound $2^j\le\mathrm{sumRep}(A,t)$ for an arbitrary set $A$ containing all of the assignments. It imports the pinned project's convolution module. Lean 4.33.1 checked `Erdos28DigitCube.cube_forces_sumRep` with axiom report `[propext, Classical.choice, Quot.sound]`. The extraction of the digit switches from a branching program, the marked-edge count and the sharpness construction are proved in prose above.
