# A finite-automaton obstruction for Erdős #66

Erdős asks whether some set of nonnegative integers has an ordered representation count satisfying $r_A(n)\sim c\log n$ for a positive constant $c$. Left to Solve lists $500 for the unrestricted question. [Problem and formal target](https://lefttosolve.com/p/Erdos66.erdos_66) · [Erdős and Tetali on representations as sums](https://doi.org/10.1002/rsa.3240010302)

**Proposition.** Fix an integer base $b\ge2$. If a finite automaton recognizes the base-$b$ expansions of the members of $A$, then $r_A(n)\asymp\log n$ for all sufficiently large $n$ is impossible. Here $r_A(n)$ counts the ordered pairs in $A^2$ summing to $n$. The claim also holds for unordered pairs since switching conventions changes counts by at most a factor of two.

**Proof.** Write $C(N)=|A\cap[0,N)|$ and $S(N)=\sum_{n<N}r_A(n)$. Under the proposed bounds $S(N)\asymp N\log N$. Each pair counted by $S(N)$ has both entries below $N$, and each pair of entries below $N$ has sum below $2N$. Hence $S(N)\le C(N)^2\le S(2N)$. At $N=b^k$ this gives

$$C(b^k)\asymp b^{k/2}\sqrt{k}.$$

The automaton can accept leading zeroes by adding an initial state that skips them and handles the all-zero word according to whether zero belongs to $A$. Let $M_{ij}$ count digits taking state $i$ to state $j$. There is exactly one padded length-$k$ word for each integer below $b^k$. With the initial-state row $u$ and accepting-state column $v$, the count therefore has the form $uM^kv$, up to a harmless convention for the empty word. Its generating series $F(z)=\sum_{k\ge0}C(b^k)z^k$ is rational by the matrix inverse formula $u(I-zM)^{-1}v$.

Put $t=\sqrt b\,z$. Comparison of nonnegative coefficients gives $F(t/\sqrt b)\asymp(1-t)^{-3/2}$ as $t\uparrow1$. For completeness, the lower bound follows by summing $\sqrt{k}\,t^k$ over $1/(1-t)\le k\le2/(1-t)$. For the upper bound split into intervals of length $\lceil1/(1-t)\rceil$ and sum the resulting geometrically decreasing bounds. A rational function diverging at a real point has an integer pole order, which contradicts this two-sided estimate. ∎

This rules out fixed-base finite automata as a construction for #66. It leaves unrestricted digit rules and nonautomatic sets available. The argument uses elementary facts about regular-language counting. Publication priority for the consequence is unverified. Bell, Hare and Shallit give the wider theory of automatic additive bases. [Their paper](https://arxiv.org/abs/1710.08353)
