# A queue recurrence for parity-alternating pattern avoidance

**Answer to [Per Alexandersson's question](https://mathoverflow.net/questions/424040/321-avoiding-and-parity-alternating-permutations).** The recurrence below counts both 321- and 123-avoiding permutations preserving parity. It treats all sizes. In particular it addresses the recursion sought in [Alexandersson, Asefa Fufa, Getachew Kebede and Qiu, JIS 26 (2023), §7, pp. 24–25](https://cs.uwaterloo.ca/journals/JIS/VOL26/Getachew/get3.pdf#page=25). The [site's Lean target](https://lefttosolve.com/p/mo-424040) checks just the numbers for 321 through size 7.

Peter Taylor already gave a [memoized recursion for 321](https://gist.github.com/pjt33/395944ea3fc5dd6b02eca4d7e45c2f58/5c8a217ede3c594f8bbf70668f330ebc1a21f897) in June 2022, linked in the [original discussion](https://mathoverflow.net/questions/424040/321-avoiding-and-parity-alternating-permutations#comment1090881_424040). His algorithm places the current maximum and caches the remaining ordered parity mask and admissible smaller ranks. The queue construction below uses two increasing subsequences and also counts 123. No priority claim is intended.

There are two algorithms. A midpoint recurrence with an elementary exponential bound of $O(\mathrm{poly}(n)\,1.466^n)$ is convenient for small inputs. A second construction gives a bound of $\exp(O(\sqrt n))$ for either count. The latter handles any fixed modular restrictions on the positions and values. The proof uses the same parity bookkeeping that recovers the two coordinates of an alternating matching, with a different order of removal.

## Two sequences suffice

Write $e_1<\cdots<e_l$ for the positions of strict excedances of $\pi\in S_n$, where $\pi(e)>e$. In a 321-avoiding permutation the corresponding images $v_i=\pi(e_i)$ increase. If they inverted at $i<j$, some value less than $v_j$ would occur after $e_j$ since $v_j>e_j$, giving a forbidden triple. The remaining images increase as well. If two inverted at positions $i<j$ with $\pi(i)\le i$, at least one of the $i-1$ earlier values exceeds $\pi(i)$ since one smaller value is still to come. The converse follows by pigeonholing the three letters into the two increasing subsequences.

Set $m=n-l$, $a_i=e_i-i$ and $b_i=v_i-i$. These are two weakly increasing sequences with $0\le a_i<b_i\le m$. Conversely such data determine a permutation. Map $i+a_i$ to $i+b_i$ and fill the remaining positions and values in increasing order. The $j$th complementary mapping, $1\le j\le m$, is
$$
j+\#\{i:a_i<j\}\quad\longmapsto\quad
j+\#\{i:b_i<j\}.
$$
Indeed $a_i$ is the number of complementary positions before $e_i$, and similarly for $b_i$. These maps are nonexcedances, so the construction is unique.

Let $\delta\in\{0,1\}$. To count 321-avoiding permutations with $\pi(x)-x\equiv\delta\pmod2$, require
$$
b_i-a_i\equiv\delta,\qquad
\#\{i:a_i<j\le b_i\}\equiv\delta \pmod2.\tag{1}
$$
For 321 with preserved parity take $\delta=0$. Reversing the one-line word converts a 123-avoider preserving parity to a 321-avoider with $\delta=(n+1)\bmod 2$, and the operation is reversible.

## A unique event word

Run stages $t=0,\ldots,m$. Remove one queue item for each occurrence of $b_i=t$, then append one for each $a_i=t$. Denote these elementary events by $-$ and $+$, respectively. Between consecutive stages put a separator $|$. At stage $t$ a queued item is the bit $(a_i-t)\bmod2$. Removing takes the **oldest** bit and is allowed only if it is $\delta$. Appending puts zero at the back. A separator is allowed only at queue length congruent to $\delta$ and complements all bits. Start and finish empty. Within a stage, a minus may never follow a plus. Removals from an empty queue are forbidden.

These rules implement (1). In particular $a_i<b_i$ because removal in a stage precedes all appends, and the queue is first-in first-out because both sequences are increasing. The height immediately before separator $j$ counts exactly the rows crossing $j$. Repeated values in each sequence introduce no ordering factor. Every accepted event word gives back its two sequences, so there is no multiplicity. Give each sign cost 1 and each separator cost 2. Total cost is $2(l+m)=2n$.

## Recurrence cut at the middle

Let $D_c(w,f)$ count legal prefixes of cost $c$ with queue $w$ at an event boundary. The bit $f$ records whether a plus has occurred since the last separator. Initialize only $D_0(\varnothing,0)=1$. Propagate the full count along each allowed transition just given, setting $f=1$ after a plus, requiring $f=0$ for a minus and resetting to zero at a separator. Write $T_c(w)=D_c(w,0)+D_c(w,1)$, with negative-cost counts zero. Write $R_a w$ for the reverse bit string with $a$ added to every bit modulo two. The count at length $n$ is
$$
\begin{aligned}
A_\delta(n)={}&
\sum_w\big[D_n(w,0)T_n(R_\delta w)+D_n(w,1)D_n(R_\delta w,0)\big]\\
&+\sum_{|w|\equiv\delta\ (2)}
T_{n-1}(w)T_{n-1}(R_{\delta+1}w).
\end{aligned}\tag{2}
$$

To see this, read a suffix backwards, interchanging plus and minus. This is a prefix for the same rules, with the original queue at the cut transformed by $R_\delta$. A terminal removal of $\delta$ becomes a new zero at the back, an append of zero becomes a removal of $\delta$, and complementing commutes with the transformation. If cost $n$ is an event boundary, only one juxtaposition is illegal. A plus on the left in the current stage cannot coexist with a minus in that stage on the right, which is exactly the case where both prefix flags are one. Otherwise cost $n$ bisects a separator, which requires the length test and an extra complement. The two sides then have cost $n-1$ with no flag restriction. This proves (2), including cases with no excedances.

The queue at cost at most $n$ is a suffix of the appended bits after adjusting to the current stage. If its length is $h>0$ and it has $r$ changes of bit, at least $h$ appends and $r$ separators have occurred. Hence $h+2r\le n$. For the nonempty strings the generating function by $h+2r$ is $2z/(1-z-z^3)$, by extending the final run or starting a new one. Consequently the number of states, with the cost and flag, is $O(\mathrm{poly}(n)\lambda^n)$ with $\lambda^3=\lambda^2+1$ and $1<\lambda<1.466$. Every count takes $O(n)$ bits since the event alphabet is fixed and length at most $2n$. Even a deterministic dictionary based on a binary tree of prefixes gives the stated complexity.

## A subexponential algorithm

One may replace the parity condition by **any fixed allowed pairs of residues** $(x\bmod q,\pi(x)\bmod q)$. This includes the reversed version by adjusting the allowed pairs for the prescribed $n$. Keep the stage number and the numbers of appends and removals modulo $q$ in finite control, together with the flag. At the $i$th append store the position residue $i+a_i$ in the queue. At the $i$th removal check the front residue against $i+b_i$. At separator $j$ check the two complementary residues using the formula above. No update of existing queue items is needed in this version. All operations have positive cost and change the queue length by at most one. A word of events from the empty queue uniquely specifies the queue history.

Here is a faster asymptotic algorithm. Compute generating functions by cost, always truncated through $2n$. If a queue is nonempty at the start of a round, end the round **immediately when its last initial item has been removed**. The round reads the initial word, and its output word is exactly the sequence appended during the round. The queue may go below its starting height. There is no test on the height. Any word eventually ending with empty queue has a unique decomposition into such rounds and single events starting with an empty queue.

A round at a nonempty queue is a finite directed graph of constant size for fixed $q$. Each event is an edge. A removal consumes one input letter, an append emits one output letter, and a separator does neither. Edge weights are $z,z,z^2$ respectively. Fix the two boundary controls, require at least one removal and require the last event to be a removal. The entire input must be consumed. Until the last event a letter of the original queue is still present or the event sequence could not end in a further removal of an input letter. Thus every path with these labels is a valid round. Intermediate words at consecutive rounds are required to be identical.

To count compatible tuples of graph paths without a multiplicity of interleavings, compose two graphs as follows. Synchronize each output letter in the first with the matching input letter in the second, making one transition with product weight. Between successive synchronizations, including before the first and after the last, take all steps of the first graph emitting nothing before any steps of the second consuming nothing. A single bit in the product state enforces the rule. Set it on the first such step of the second graph, forbid further such steps of the first until synchronization, and reset on synchronization. Thus every compatible pair of paths has exactly one composite path. The composite graph keeps the external input and output labels. Compose repeatedly in this way. For $k$ rounds, even including the choices of the boundary controls, there are only $\exp(O(k))$ states and transitions. Every transition has positive cost. Knapsack-style dynamic programming by total cost and progress on the two external words counts the paths in this graph. All counts use polynomially many bits since each constituent path has length at most $2n$.

Fix $H=\lceil\sqrt n\rceil$ for $n>0$. Keep as low states all controls with words of length at most $H$. There are $\exp(O(H))$ such states. Let $B_k$ be the matrix between low states computed by $k$ consecutive nonempty-input rounds **without restricting intermediate words**. In particular its empty-input rows are zero, and an empty output is possible at the last round. Compute
$$
F_k=B_k-\sum_{i=1}^{k-1}F_i B_{k-i}.
$$
Every path counted by $B_k$ has a unique first return to a low state at a round boundary. Thus $F_k$ counts exactly the paths whose first such return is at round $k$. Every intermediate boundary of such a path has height greater than $H$, so each round after the first consumes more than $H$ initial letters. Only $k\le1+\lfloor 2n/H\rfloor$ are needed. This subtraction avoids counters for lengths and costs inside each individual round.

Run ordinary dynamic programming on the low states through total cost $2n$, using the matrices $F_k$ at nonempty states and the legal single-event transitions at empty states. Accept when the queue is empty and the prescribed control condition holds. Truncation loses no accepted paths, and uniqueness of both decompositions ensures that all coefficients count once. Computing all $B_k$, the matrix recurrence and the last dynamic program takes $\mathrm{poly}(n)\exp(O(H+n/H))=\exp(O(\sqrt n))$ bit operations. The implementation of (2) uses simpler states. This second algorithm gives the asymptotic complexity bound.

## Growth bounds

Let $\lambda_0=\lim_n A_0(n)^{1/n}$ and $\lambda_1=\lim_{m\to\infty} A_1(2m)^{1/(2m)}$. The limits exist. Direct sums preserve each allowed parity shift and 321 avoidance, so the sequences are supermultiplicative. The singleton for zero shift and the reversed pair for shift one allow arbitrary padding of the required parity. Repeating any fixed block and padding proves that each limit equals the corresponding supremum. Our bounds are
$$
2.29078\le \lambda_0 <2.3344901,\qquad
2.27694\le \lambda_1 <2.3344901.
$$
In particular the tentative growth estimate 2 in the discussion on MathOverflow is too small. The odd 123 counts use $\lambda_0$. These inequalities do not compare the two constants.

**Lower certificates.** For zero shift, group the events into a single separator or two consecutive signs. Every separator occurs at even queue height, so this parsing is unique. The start and end state is the empty queue with flag zero. For shift one, the first event is an append and the last a removal. Set both aside. Now group into the same tokens, starting at height one with word $0$ and flag one, ending at height one with word $1$ and flag zero. The token-boundary height stays odd. The sign pairs are $++,-+,--$, wherever each step is legal. Thus each token costs two, and the number of tokens is $n$ or $n-1$, respectively.

Write $h=|w|$ and $r_j(w)=\#\{i: w_i\ne w_{i+j},1\le i\le h-j\}$ for a current queue word $w$. Restrict token-boundary states to $h+4r_1(w)\le 42+\delta$. Keep only states reachable from the prescribed start and able to reach the prescribed end using this restriction. Let $D$ be the adjacency matrix with multiplicities. With $u=D^{250}\mathbf1$ the [integer checks](lower_roughness.py) give $u>0$ and
$$
10^{10}D^2u\ge a^2u,\qquad
a=229078\text{ or }227694
$$
entrywise on 106,135 and 261,366 states respectively. Consequently at least $c(a/10^5)^{2r}$ length-$2r$ walks start at the initial state for all $r$, by iteration and boundedness of the entries of $u$ on the finite graph. Some end state receives at least a constant fraction. Complete by a path of bounded length to the prescribed end and restore the outer events if required. Each of these walks gives a distinct permutation at the resulting size $2r+O(1)$. The limits give the asserted lower bounds.

**Upper certificate for the infinite graph.** Let $f$ indicate whether the last event was an append. Allow every state of height $h\equiv\delta\pmod2$ with $f=0$, and also $f=1$ when the word ends in 0. Each token transition preserves this domain. Let $\tau(w)$ keep the first 10 and last 3 bits in that order if $h>13$, and keep $w$ in full otherwise. Consider a positive potential
$$
\Phi(w,f)=g(\tau(w),f)\,Q(w),\qquad
Q(w)=0.858^{\lfloor h/2\rfloor}\cdot 0.476^{r_1(w)}\cdot 1.096^{r_2(w)}\cdot 0.963^{r_3(w)}.
$$
All decimals are exact. For each state require
$$
\sum_{(w,f)\to(v,f')} \frac{Q(v)}{Q(w)}g(\tau(v),f')
< 2.3344901\,g(\tau(w),f). \tag{3}
$$
This is a finite test. For $h\ge15$ the first 12 and last 3 bits together with $f$ and $\delta$ determine the entire inequality. Complementation preserves every $r_j$. The other moves delete at most two head bits and append at most two zeroes, so the changes in $r_j$ depend only on the indicated bits. Even after two deletions there are at least 13 bits and the new prefix and suffix are known. With the prescribed parity all such tests occur by height 16 for zero shift or 15 for shift one, by taking the indicated bits with an arbitrary middle bit if needed.

[The verifier](upper.py) groups these finite tests by their source class. Let $Mg$ take the largest left side among the tests of each class. Starting with $g=10^{12}\mathbf1$, replace $g$ by the entrywise floor of $Mg$ 100 times. Exact integer arithmetic after clearing denominators gives $g>0$ and (3) for this final vector in all 20,479 and 16,383 classes respectively. The integer printed by the verifier is one plus the largest floor of $10^7(Mg)_s/g_s$, hence bounds every ratio strictly after division by $10^7$. No limit of the iterations is required. Multiplying (3) by $Q(w)$ and iterating bounds the number of paths of $k$ tokens from start to prescribed end by
$$
(\max_s (Mg)_s/g_s)^k\,\Phi(\mathrm{start})/\Phi(\mathrm{end}).
$$
The endpoints are fixed. This proves both asserted upper bounds without a height cutoff on actual paths.

**An independent, weaker upper bound.** Given a binary word, extract in order the parities of the positions of its ones and, separately, those of its zeros. Let $b_n$ count ordered pairs of length-$n$ words with identical two lists. A shift-zero permutation corresponds to one such pair, by its excedance positions and images. For shift one, both lists in the second word have every bit complemented. If $c_t$ counts words with a particular pair $t$ of lists, Cauchy–Schwarz gives $\sum_t c_tc_{\bar t}\le\sum_t c_t^2=b_n$. The word pair retains the whole permutation. Thus both counts are at most $b_n$.

For an unrestricted pair counted by $b_n$, cut at every equality of the two running counts of ones. Each segment inherits the condition and can be concatenated freely, since both words have the same offset. A length-one segment has two choices. A longer segment has either the first or the second count strictly larger at every internal time. In the first case its ones are exactly the strictly ordered excedance positions and images, and all complementary positions move strictly left. It is an indecomposable parity-preserving 321-avoider for direct sum. Indeed a cut defines a direct sum exactly when the running counts agree, since a strict surplus requires a position before the cut mapping after it, and equality makes both increasing lists preserve the two sides. The second case simply interchanges the words. Conversely any nontrivial indecomposable avoider gives the first kind of segment. Thus if $I_j$ counts the indecomposables, including $I_1=1$, then
$$
A_0(n)=\sum_{j=1}^n I_j A_0(n-j),\qquad
b_n=2\sum_{j=1}^n I_j b_{n-j}
$$
for $n\ge1$, with both empty counts one.

Finally, $b_{n+m}\le(n+1)b_nb_m$. To see this, fix the output pair of lists. When splitting a single word after $n$ letters, the number $j$ of prefix ones determines both splits of the lists and the change of parity for the suffix. Thus the output count is a sum of at most $n+1$ products of prefix and suffix counts. Square using Cauchy–Schwarz, then sum over outputs. Each prefix and suffix list pair occurs exactly once in the sum of squares of products, since concatenation determines the output and $j$. For $n=54$ the [check](check.py) gives
$$
b_{54}=120218150691568804656,\qquad
55 b_{54} 1000^{54}<2536^{54}.
$$
Iterating the bound with a fixed first block of size 54 thus gives an independent upper bound of 2.536.

## A failed shortcut

Matching the ordered parities of the two kinds of steps does not reduce to swapping $1100$ with $0011$. Both $110110100100$ and $001001011011$ have the same lists of position parities for the ones and for the zeros. Neither contains $1100$. The rewriting rule $1100\to0011$ terminates by inversion count and is confluent since the pattern has no proper self-overlap, so these two words cannot be connected by those swaps. They yield a valid strictly ordered pair of position and image lists by reading their ones. The queue retains the information the shortcut loses.
