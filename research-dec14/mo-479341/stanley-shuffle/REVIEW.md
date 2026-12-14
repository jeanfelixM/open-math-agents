# Adversarial review of the noncrossing matching walk

**Verdict.** I found no counterexample or gap in the proof of the moving-coset mixing theorem, the one-step entropy inequality, or the two-step gap. I checked the formulation against [Stanley's original post, last question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders). The proposed ambient sign-class target is impossible in total variation. The order of mixing proved here concerns the uniform law on the actual phase of the walk. The result does not settle the determinant problem or fulfill the conjunction in the local Lean target.

## Issues to fix or clarify before circulation

1. **Exact support and quantifiers.** The proof establishes that the even products generate $K$ and the odd products fill $K\tau$ as the lengths range over the indicated parity. One must avoid suggesting that the entire coset is already reachable at every individual time. For instance at $n=4$ the one-step support has size 14 and the coset has size 288. Appending $\tau\tau$ pads any word by two, so each phase does have full support for all sufficiently large times of that parity. State the mixing-time assertion as $n\to\infty$ from the identity. The two-step gap is on $K$ with time counted in pairs of steps.
2. **Uniform marginal.** The lower-bound phrase “uniformity of each single image” must mean uniformity on the $n$ positions of the allowed parity. A uniform image on all $2n$ sites would be false. The average of the $n$ corresponding complex phases vanishes for $n\ge2$ by the geometric series. The $n=1$ walk alternates deterministically and has zero distance to its phase law.
3. **Conditioning.** In (1), the entropy on the right is computed for each fixed realization $G=g$ and then averaged. If $U_G$ is sampled in a common probability space, write $H(XU_G\mid G)-H(X)$ for that average. Unconditional $H(XU_G)$ can be larger. Similarly, a subgroup used in the comparison is a subgroup of that fixed $g$. Throughout the information argument the order is lexicographic in lane and earliest slot, so every odd-lane rotation is revealed before the first even-lane rotation.
4. **Cyclic period.** The rotation proof needs “no nonidentity cyclic rotation fixes the word.” The usual linear notion of a shorter period is different. For example $+---+$ has total $-1$ and linear period four. The cyclic assertion follows from the count of steps or from the impossibility of writing the word as a power.

These are scope and presentation issues. None invalidates the displayed estimates under their natural reading.

## Checks of the proof

**Group and phase.** With right-to-left composition, $W\tau=(f^{-1},f)$. Adjacent switchings give all diagonal permutations. For $n\ge3$ the six-site example gives $(f^{-1},f)(f,f)=(1,f^2)$ with $f^2$ a 3-cycle. Conjugation by the diagonal gives the second alternating group, and $(a,b)=(a,a)(1,a^{-1}b)$ proves exhaustion. For $n=2$ the diagonal suffices. For $n\ge2$ each coset has size $(n!)^2/2$, and the sign in $S_{2n}$ is $(-1)^{nt}$, so the claimed TV obstruction $1-\binom{2n}{n}^{-1}$ holds at every time. Because $\tau$ normalizes $K$, right translation by any individual matching carries the uniform phase measure to the other phase.

**Eight sites.** In cyclic order the test sites are
$$
 E_{i-1},O_i,E_i,O_{i+1},E_{i+1},O_j,E_j,O_{j+1}.
$$
The only two unlisted runs lie between $E_{i+1}$ and $O_j$ and between $O_{j+1}$ and $E_{i-1}$. These runs are on opposite sides of the shielding chord. Once the six internal sites pair among themselves, each run must pair internally. Every such completion permits every one of the five six-site patterns, including at $d=2$, $d=n-2$, and $n=4$. The count is exactly $5C_{d-2}C_{n-d-2}$. The estimate follows from the Catalan bounds since $(n+1)/(n-d-1)\ge1$ and $(d-1)^{-3/2}\ge d^{-3/2}$.

The same ordered eight distinct colors must be used for every choice. A shared physical site of two retained choices forces the same role, hence the same $i$ or $j$. The partner of the corresponding shielding endpoint fixes the other index. Resampling each retained pattern keeps its own test true. Any new retained choice would have to be disjoint from all resampled sites by the same argument in the new matching, so its status could not have changed. This proves the full product conditional law, even for nested and wrapping configurations. The designated pair $(1,n)$ uses the cyclic start $n$ and $d=2$, so its earliest linear slot is 1. Adjacent pairs use $d=2$ too. When two pairs designate the same choice, they use its two different later slots. The bound by $(j-i)^{-3/2}$ therefore loses only an absolute constant.

**Local channel and product.** $W W_0$ fixes every site outside the union of the retained triples. On each triple it takes the five claimed values with one orientation of the nontrivial inverse pair. The identity in the support is vital for the strict norm argument. Equality in the squared norm of an average of translates requires all supported translates to coincide. With identity present this means invariance under the generated group, and a centered invariant vector is zero. This also handles the non-self-adjoint local law. The local Taylor argument is valid in a neighborhood of the strictly positive uniform vector. Compactness away from uniform handles input laws with zero probabilities.

On the fixed orbit $O=xG$, independent coordinate noises give
$$
 H(Y_a\mid Y_{<a},O)\ \ge\ H(Y_a\mid X_{<a},Y_{<a},O)
 =H(Y_a\mid X_{<a},O).
$$
The input tuple need not have independent coordinates. The sum of the conditional deficits is $b\log 18-H(X\mid O)$, interpreted within the orbit. Averaging the orbit yields the entropy gain from $U_G$. The matching skeleton is independent of $X$, and the final right multiplication by its fixed $W_0$ is bijective. Taking conditional entropy before discarding the skeleton proves (1) with the stated direction. For $L\le G$ averaging the right translates by representatives of $Lg$ proves $H(XU_G)\ge H(XU_L)$ for fixed $G$.

**Common sign and prefixes.** If $X=(a,b)\tau$ its odd and even label lists are $b,a$. Right multiplication by an element of $K$ still multiplies the common sign by the same sign in either lane. A nontrivial product of the local groups has a surjective sign homomorphism, so $I(U_G;\sigma(XU_G))=\log 2-H(\sigma(X))$. A fixed positive probability of a retained triple suffices. For fixed sign, each lane has $n!/2$ possible lists and its last two entries are determined by the previous entries. Thus the chain rule gives (2) exactly. Conditioning the second lane on the entire first lane preserves the property that each remaining label occurs exactly once across the remaining slots.

For the current independent lane rotation $R_a$ let $P$ denote the actual input prefix. Every earlier slot is fixed or moved by an already revealed rotation. Inverting those rotations with access to the full output recovers $P$ even if some of its entries moved beyond the current slot. Conditional data processing and independence then give
$$
 I(R_a;Y\mid\sigma,R_{<a})
 \ \ge\ I(R_a;P,Y_i\mid\sigma,R_{<a})
 \ =\ I(R_a;Y_i\mid\sigma,P).
$$
The last equality uses disjointness and the fact that $Y_i$ only depends on the input and $R_a$. The three conditional laws of $Y_i$ are exactly $p_i,p_j,p_k$, without an assumption of conditional independence among the three input labels. The Jensen–Shannon expression follows. With the convention in the draft, $D(p\|q)\ge h^2(p,q)$, and the sum of the two squared pairwise distances is at most four times the sum of the three squared distances to their mixture. This checks the factor $1/12$. Charging the designated terms uses linearity of expectation, so dependence of the indicators of different retained choices is harmless.

**Scale and mixing.** At a single label, $0\le x\le m$ with $\sum y_j=m$. For $x\le8$ the ratio $(\sqrt{x}-1)^2/(x\log x-x+1)$ extends positively to 0 and 1, with values 1 and $1/2$. For $x>8$, $4m/x\le L\le 5m/x$ and $L\le m$. Jensen on the first $L$ indices gives at least $x/(4\sqrt L)$ in the rescaled variables. This controls $(x\log x-x+1)/\sqrt m$ because $\log x/\sqrt x$ is bounded. Dividing by $m$ and summing cancels the affine terms of the scalar deficit. Halving the sum of the separate sign and rotation estimates is legitimate. Iterating and taking the square root of the deficit proves the stated TV upper bound.

**Variance and spectral claim.** The one-card law is symmetric under $j\leftrightarrow n-1-j$. The middle third has total mass of order $n^{-1/2}$ and a cosine penalty bounded away from zero. The upper estimate reduces to $O(n^{-2}\sum_{k\le n} k^{1/2})$. Consequently $r_n>0$ for all sufficiently large $n$ and $1-r_n^2\asymp n^{-1/2}$. The increment bound is uniform in the current permutation because its images exhaust the physical positions and the sum of the chord lengths is the area under the Dyck path. Rotating at the first minimum selects one start per cyclic orbit. Reflection at $h$ and $-h$ sends the endpoint $-1$ to $2h+1$ and $1-2h$, respectively. These give the two claimed binomial ratios. The conditional variance is bounded by the conditional second moment around the old value, so the recurrence for $V_t$ is valid with no independence assumption on the card increments. If $1-r_n\le A/\sqrt n$, then $r_n^t\ge n^{-2Ac_5}$ at the proposed time for large $n$. Taking $c_5<1/(8A)$ suffices for the Chebyshev separation.

At two steps the entropy multiplier is $(1-c/\sqrt n)^2$. Linearization gives the same multiplier for the squared centered $L^2$ norm, hence $1-c/\sqrt n$ for the norm. The squared kernel is self-adjoint and positive semidefinite on $K$. Inversion conjugates left to right and preserves $\Phi$, which is centered and nonzero on $K$ because $\Phi(1)=2n$. Thus $r_n^2$ supplies the matching upper bound on the gap.

## Independent finite checks

All checks were run in memory with Python's standard library. The following are diagnostic checks, separate from the proof.

* I generated every noncrossing matching recursively by the partner of the first vertex for $4\le n\le10$. For every ordered choice, each of the five patterns occurred exactly $C_{d-2}C_{n-d-2}$ times. All 148,900 replacements, including unchanged patterns, stayed in the matching set and retained the designated test. For every pair of simultaneously valid choices I checked that compatible prescribed colors force disjointness. For $n\le8$ I additionally checked every other color-compatible test after every replacement.
* For $n=2,3,4,5$ I generated the even subgroup by breadth-first search using $W\tau$. The sizes were $2,18,288,7200$. On both phases I evaluated the two versions of the $\Phi$ eigenfunction equation at every state and checked the uniform mean. The largest numerical residual was below $10^{-10}$.
* For $1\le n\le9$ I enumerated all bridges of length $2n+1$ ending at $-1$. Each Dyck word had exactly $2n+1$ preimages. The height bound and both reflection counts held exactly.
* On two disjoint retained triples at $n=8$ with slot sets $\{1,2,7\}$ and $\{3,5,6\}$, I used six correlated input laws supported on 88 to 304 states. Direct enumeration of all $3^4$ rotation combinations verified the conditional information bound separately for each lane rotation and the sum against the actual entropy gain. I also compared the five-point product law with uniform subgroup smoothing.

## Optional consequences

No repair to the finite-channel comparison is needed. A shorter quantitative argument is available. If $Q=P*\mu$, $P_v$ is a translate, $u$ is uniform, and $\rho<1$ is the centered singular norm, then
$$
 H(Q)-H(P)=\mathbb E_v D(P_v\|Q)
 \ge \tfrac14\mathbb E_v\|P_v-Q\|_2^2
 \ge \tfrac14(1-\rho^2)\|P-u\|_2^2.
$$
Here $h^2(p,q)\ge\|p-q\|_2^2/4$, while $D(P\|u)\le18\|P-u\|_2^2$ by $\log t\le t-1$.

In fact $\rho\le4/5$. Let $c=(r,r^{-1})$, $d=(r,r)$, and $t$ be a diagonal transposition. With $T_g$ denoting a right translation and $P_d$ averaging over $\langle d\rangle$, the local operator is $(I+T_c+3P_dT_t)/5$. The subgroups generated by $c$ and $d$ are normal, so their averaging projections commute with the kernel. On the orthogonal complement of the $c$-invariants, $(I+T_c)^*(I+T_c)=I$ because $I+T_c+T_c^2=0$. This gives the bound $4/5$ by the triangle inequality. On the $c$-invariants orthogonal to the $d$-invariants the norm is $2/5$. The joint invariants orthogonal to constants form the sign line, of norm multiplier $1/5$, because $\langle c,d\rangle$ has index two. Thus $c_3=1/200$ works in (1).

Two corollaries make the scope more explicit. The bound $\|\Phi\|_\infty\le2n$ gives TV at least $r_n^t/2$ for sufficiently large $n$. Combining this with the fixed-error lower bound gives order $\sqrt n(\log n+\log(1/\epsilon))$ uniformly for $0<\epsilon\le1/2$. Also, on the full group algebra the operator splits into $\binom{2n}{n}$ copies of the walk on $K\cup K\tau$ for $n\ge2$. Each copy is connected and bipartite, with the two-step chain having a self-loop. Hence $\pm C_n$ each have this multiplicity for the unnormalized operator, while the largest remaining absolute eigenvalue is $C_n(1-\Theta(n^{-1/2}))$ by the gap and the eigenfunction.
