# Stability, association and decorrelation of open meander crossings

[Mathematical proof](main.pdf) · [LaTeX source](main.tex) · [Wei's conjectures](https://arxiv.org/abs/2610.03730v1) · [Borga, Gwynne and Park](https://arxiv.org/pdf/2212.00534v2#page=17) · [Related Left to Solve entry](https://lefttosolve.com/p/arxiv-2212.00534)

**Wei's Conjectures 3 and 4 have negative answers.** The setting is the local peak and valley chain on two independent, unconditioned simple random walks of $N$ signs. Let $c_n(t)$ be the normalized two-time endpoint correlation and $p_n(t)$ the probability of a green diagonal crossing at both times. Then
$$
p_n(t)\to 1/4\quad\Longleftrightarrow\quad t/N^3\to\infty\quad\Longleftrightarrow\quad c_n(t)\to0,
\qquad
c_n(t)\to1\quad\Longleftrightarrow\quad t/N^3\to0 .
$$
A crossing can lose some correlation sooner. For the leading mode $\lambda=1-(1-\cos(\pi/(2N)))/M$ with $M$ choices per row, the error in replacing $p_n(t)-1/4$ by $\Gamma_{n,N}\lambda^t$ is at most $(1/4-\Gamma_{n,N})\lambda^{2t}$ for large $N$. The amplitudes are bounded below uniformly by a positive constant. When $N=2n$, omitting the first or the last sign can change the finite-size amplitude.

**Static consequences.** For every fixed $k$ there is a uniform positive probability of $k$ distinct parallel black crossings in a sufficiently large box. Here distinctness concerns paths in the restriction. Their full loops may coincide. This gives a positive lower limit in Borga, Gwynne and Park's Question 2.3. In fact the lower bound holds simultaneously for any fixed number of arbitrarily overlapping boxes. Each box can specify an interval of sites of relative length at least $\theta>0$ where all $k$ paths must lie, provided this interval has at least $k$ sites. See [the proof by a change of measure](simultaneous.tex).

**Question 2.2 on positive association.** Fix one alternating coloring and use the same orange direction throughout. For proper boxes with odd site counts we obtain the following results for both corner rules.
 
- [Nearby walls](shields.tex). If each wall varies over at most $d\ge1$ sites around a common core of length $L$, all diagonal crossing indicators agree across boxes except with probability at most $C(d/L)^\gamma$ for absolute $C,\gamma>0$. This comparison even retains the actual black paths. Hence arbitrary families with $d\le\varepsilon L$ are positively associated for some $\varepsilon>0$.
- [Ordered boxes](short_overlap.tex). When $a\le c\le b\le e$ and $b-c\le8$, the crossing events in $[a,b]$ and $[c,e]$ have nonnegative covariance for arbitrary exterior lengths. At most two shared sites per pair suffice for association of any number of boxes with lengths at least three. [Groups](cluster.tex) with nearby walls within each group can be combined if boxes from different groups share at most two sites, for a sufficiently small wall spread.
- [Sequences](path-strong.tex). Suppose both walls are nondecreasing along a sequence, only neighbors share sites and each overlap has at most eight sites. Then the indicators are jointly positively associated for arbitrary sequence lengths and even for mixtures of the corner rules. In particular, lengths at least 17 and pairwise overlaps of at most eight suffice without any ordering hypothesis.
- For any $k$ boxes of lengths at least three there is $c_k>0$ such that $\mathbb E[FG]\ge c_k\,\mathbb E[F]\mathbb E[G]$ for all nonnegative increasing functions of their crossing indicators. [Conditioning](cuts.tex) gives stronger results in some settings. Given the two internal matchings of any interval containing all the boxes, both corner rules give conditional association. With a different conditioning the conclusion can fail. Under the literal rule an exterior conditioning can give covariance $-3/256$. Further conditioning on both internal diagrams being empty gives $-1/32$.

Full unconditional association, the scaling limit in BGP's Conjecture 1.2 and Wei's two static conjectures remain separate.

In the proof, both walks supply record times for joining crossings of disjoint subintervals. A second moment counts all cut pairs. Two paths near the middle of the terminal lists then force a substantial dependence on the two uniform left/right cuts. This puts a fixed fraction of the crossing variance in the slowest eigenspace. These arguments use the terminal decomposition of the noodle project. They do not require the stationary finiteness theorem.

## Checks and conventions

The paper spells out the conventions both for the written chain and for the [direct evaluation in the author's code](https://github.com/davidw289/Meandric-System-Numerical-Analysis/blob/c0be53a26f4582e6498ec2d3a1f7011554927993/mixing_times_corrected.py). The exact formulas for the colored events use the inclusive convention of Wei's simulation. BGP's edge definition, read literally, excludes a possible lone corner edge. Section 2 bounds its effect by $O(N^{-1/2})$ uniformly in time. No claim concerns errors from stale cached values in any simulation.

With Python 3.10+ and Tectonic, run from this directory

~~~sh
python3 -B check.py
python3 -B check_cuts.py
python3 -B direct_check.py
python3 -B short_overlap.py
python3 -B path_certificate.py
python3 -B check_path.py
python3 -B check_cut_extension.py
python3 -B defects.py
tectonic main.tex
~~~


The ordered-pair result for three through eight shared sites uses the [integer certificate](short_overlap.py). It clears denominators and verifies every pair of generators for the mean Boolean responses to shared signs. The log counts raw negative comparisons before the compensation for a missing corner and gives the minimum scaled covariance for nonconstant pairs after compensation. The ballot estimate in the proof handles the unbounded exteriors. The [direct comparison](direct_check.py) checks 9,917,200 cases with [a separate walk-height implementation](swaps.py) and [corner test](cross.py). The [conditional example](check_cuts.py) uses 64 equally likely words.


The [sequence proof](path-strong.tex) uses an additional [exact certificate](path_certificate.py) for the conditional laws on each shared block. The [verification guide](path-checks.md) maps the argument to the code, including the treatment of every continuation length. Both certificates require assertions to be enabled. [A diagnostic](check_cut_extension.py) tests admissible cut moves through seven sites. [Counterexamples](nc-defects.md) explain why two possible extensions of positive association fail.

