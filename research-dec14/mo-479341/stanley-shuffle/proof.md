# Mixing by independent uniform noncrossing matchings

**The full permutation mixes in order $\sqrt n\log n$ steps on the appropriate phase.** On $2n$ cyclically ordered positions, at each step multiply by a fresh independent uniform noncrossing perfect matching, viewed as an involution. This is the random product in [Stanley's random-product question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders), as distinct from the two Schur positivity questions. Time starts from the identity. All distances below use total variation.

Set $(O_i,E_i)=(2i-1,2i)$ for $1\le i\le n$, and let $\tau$ pair each $O_i$ with $E_i$. Let
$$K=\{(a,b)\in S_n^2:\ \mathrm{sgn}(a)=\mathrm{sgn}(b)\}$$
act separately on the two sets of positions. Define $\nu_t$ as uniform measure on $K\tau^t$. Each chord separates an even number of positions on each side so every matching swaps parities. It has form $W(O_i)=E_{f(i)}$ and $W\tau=(f^{-1},f)$. Since $\tau$ normalizes $K$, the walk is supported in the indicated coset. A step takes the uniform law on either coset to the uniform law on the other. The group is exact. Replacing two consecutive pairs of $\tau$ by the nested pairing realizes $f=(i,i+1)$, giving the diagonal $S_n$ by even products. Pairing $(1,6)(2,3)(4,5)$ and leaving the other dimers gives a 3-cycle $f$. Multiplying $(f^{-1},f)$ by $(f,f)$ and conjugating by diagonal permutations gives all 3-cycles in the second coordinate, hence the whole second alternating group (pairs of transpositions are products of 3-cycles). This generates $K$. For $n=2$ the diagonal already suffices. Appending $\tau\tau$ allows every attainable element to be reached at all sufficiently large times of the appropriate parity. At small times the support may be strictly smaller. For $n=1$ the walk alternates deterministically between two singleton phases. For $n\ge2$ the distance to the uniform law on Stanley's proposed sign class is at least $1-1/\binom{2n}{n}$ at every time by the support size.

**Theorem.** For any fixed $0<\epsilon<1$ the first time the full permutation has distance at most $\epsilon$ from $\nu_t$ is of order $\sqrt n\log n$. More precisely, for $n\ge4$, every law of $X$ on one indicated coset, independent of $W$, satisfies
$$D(XW)\le(1-c/\sqrt n) D(X),\qquad D(X)=\log|K|-H(X),$$
where $c>0$ is absolute, logs are natural, and $H$ denotes Shannon entropy. The two-step chain on $K$ has spectral gap of order $1/\sqrt n$. We also obtain uniform dependence on the accuracy and locate the nontrivial spectral edge on the full group algebra.

The local resampling method comes from the [stationary noodle proof](https://github.com/jeanfelixM/infinite-noodle/tree/32865befec7044a59b5f5ef46a1d3b87ca06f062), particularly the use of colors to preserve selected choices under resampling. The present proof uses independent matchings at successive steps. It needs no assumption on stationary component sizes. For comparison, [Morris, arXiv:0802.0339v1, Lemma 7, pp. 6–7](https://arxiv.org/pdf/0802.0339v1#page=6) projects entropy onto one coordinate in a collision shuffle. Here we extract one contribution per selected triple and use the nonuniform weights in (4) below. The lower bound follows the eigenfunction method of [Wilson, arXiv:math/0102193v2, Lemma 5, pp. 8–9](https://arxiv.org/pdf/math/0102193v2#page=8). Both estimates are proved below. The [earlier lower bound](../stanley-structure/full-shuffle-lower-dec07.md) records a sharper numerical threshold constant.

## Local choices

Slots are cyclically indexed. For $i$ and $j=i+d$ mod $n$, $2\le d\le n-2$, inspect the chord from $E_{i-1}$ to $O_{j+1}$ and the six sites of slots $i,i+1,j$. Require that this chord be present and the six be matched among themselves. The eight roles in order are $E_{i-1},O_i,E_i,O_{i+1},E_{i+1},O_j,E_j,O_{j+1}$. These eight sites are distinct, including when both ends of the chord use the same slot. The chord separates the interior gap of $2(d-2)$ sites from the exterior gap of $2(n-d-2)$ sites. Both gaps must pair internally, and any noncrossing pairing of the six sites in their cyclic order is allowed. Indeed, each gap is one interval without any of the chosen sites. With $C_m=\binom{2m}m/(m+1)$ the Catalan count (stack matching of Dyck words, reflection at $-1$), the probability is
$$5 C_{d-2} C_{n-d-2}/C_n\ge c_1 d^{-3/2}.$$
Here and below use the elementary Stirling bounds $C_m\asymp 4^m/(m+1)^{3/2}$.

Color every physical position independently and uniformly with one of eight colors, independently of $W,X$. Keep this choice if it also has the prescribed eight different colors in the order starting from $E_{i-1}$ around to $O_{j+1}$ among the eight sites. Distinct kept choices have disjoint eight-site supports. A shared site would have the same role, determining $i$ or $j$, hence one endpoint of the required chord, whose partner fixes the other endpoint and thus the entire choice. Each kept six-site pattern can be changed to any of its five possibilities and remains kept. No other choice can appear or disappear since any one present before or after must be disjoint and its test uses only its support. Thus conditioned on the colors, the kept family, and the matching elsewhere than their six-site sets, all kept patterns are independent uniform choices. This holds also for nested chords.

For each linear pair $1\le i\le n-2$, $i<j\le n$, designate a choice containing $i,j$ whose smallest slot in **linear** order is $i$. Use slots $i,i+1,j$ if $j\ge i+2$ except for $(1,n)$, slots $i,i+1,i+2$ if $j=i+1$, and the cyclic choice $n,1,2$ for $(1,n)$. Its probability of being kept is at least $c_2(j-i)^{-3/2}$ by the count and the fixed color cost $8^{-8}$. At most two pairs designate any one choice, with different second endpoints.

## Local mixing versus exact averaging

Fix such a conditioning. Replace all kept triples of slots by dimers to obtain $W_0$. Then $W=V W_0$ where $V$ acts independently on the triples by the uniform law on five elements of $K_3=\{(a,b)\in S_3^2:\mathrm{sgn}(a)=\mathrm{sgn}(b)\}$. The elements are the identity, the three diagonal transpositions and $(r,r^{-1})$ for a 3-cycle $r$ in suitably ordered coordinates. They generate $K_3$ by the same calculation as before. Let $G$ be the direct product of these supported groups, and $U_G$ uniform on $G$, independent of $X$.

Here is the local entropy comparison. For probability vectors on a finite set use $D(p\|q)=\sum p\log(p/q)$ and $h^2(p,q)=\sum(\sqrt p-\sqrt q)^2$. We have $D\ge h^2\ge\|p-q\|_2^2/4$, by applying $-\log t\ge 1-t$ to $\sqrt{q/p}$ on the support of $p$ and using $\sqrt p+\sqrt q\le 2$. At zero entries use the usual limiting conventions. Put $Q=P*\mu$, where $P$ is a probability law on $K_3$ and $\mu$ the five-point law. Let $u$ be uniform on $K_3$ and $P_v$ be the translate of $P$ by $v$. The contraction norm $\rho$ of convolution on centered vectors is strictly below one. Indeed equality in convexity of the squared Euclidean norm would force equality of all the translates in the support. Since these include the identity and generate $K_3$, that vector would be constant. Compactness of the centered unit sphere gives the strict uniform bound. It follows that
$$
\begin{aligned}
H(Q)-H(P)&=\mathbb E_{v\sim\mu}D(P_v\|Q)
\ge \tfrac14\mathbb E_v\|P_v-Q\|_2^2\\
&=\tfrac14(\|P-u\|_2^2-\|Q-u\|_2^2)
\ge \tfrac14(1-\rho^2)\|P-u\|_2^2 .
\end{aligned}
$$
By $\log t\le t-1$, $D(P\|u)\le 18\|P-u\|_2^2$. Thus the gain is at least $c_3=(1-\rho^2)/72$ times the local deficit.

One may take $c_3=1/200$. For the local norm let $b=(r,r^{-1}), d=(r,r)$, and let $t$ be a diagonal transposition. Denote by $T$ translations in the regular representation, and let $P_d$ average the subgroup generated by $d$. The operator is $(I+T_b+3P_d T_t)/5$. The subgroups generated by $b$ and $d$ are normal, so the projections onto their invariants commute with this operator. Off the $b$-invariants we have $(I+T_b)^*(I+T_b)=I$ since $I+T_b+T_b^2=0$. The norm there is at most $4/5$. On $b$-invariants perpendicular to the $d$-invariants the norm is $2/5$. Joint invariants perpendicular to constants form the sign line, of norm multiplier $1/5$, because the generated subgroup has index two. This gives the stated constant.

This comparison tensorizes with the same constant. Condition on the right-action orbit $xG$, unchanged by the noises, and identify $X$ with the tuple $(X_1,\ldots,X_b)$ in $G$ using a representative. For outputs $Y_a=X_aV_a$, the entropy chain rule gives $H(Y_a\mid Y_{<a})\ge H(Y_a\mid X_{<a})$ since $Y_{<a}$ is generated by independent channels from the prefix. Apply the comparison conditionally to each input coordinate given $X_{<a}$, then sum and integrate the orbit. Deterministic right multiplication by $W_0$ preserves entropy. Removing the conditioning on the matching by concavity yields
$$H(XW)-H(X)\ge c_3\big(H(XU_G\mid G)-H(X)\big).\tag{1}$$
Here the conditional entropy averages the gains computed with $G$ fixed, and $X$ is independent of the matching and its colors. For each fixed $G$, smoothing by any subgroup instead gives a lower bound for its gain, by averaging translates over the remaining cosets.

## Extracting the entropy

Read $X$ as labels at positions, writing the indices of the labels and suppressing the label parity determined by the starting coset. Let $\sigma$ be the common sign of the two label permutations. If $G$ is nonempty in the sense that at least one triple was selected, $\sigma(XU_G)=\sigma(X)$ times an independent uniform sign. The gain equals $I(U_G;XU_G)$, at least $I(U_G;\sigma(XU_G))=\log 2-H(\sigma)$. There is an absolute positive probability of a triple by the designated choice for $(1,2)$.

Next use the subgroup of independent rotations $A_3\times A_3$ on each triple. Its uniform element $R$ preserves $\sigma$. Read all odd positions in linear slot order, then all even positions in linear slot order. Condition on $\sigma$ and the entire prefix of $X$ before position $i$ of the current lane. At this stage $m=n-i+1$ labels remain in that lane. For $j=i,\ldots,n$ let $p_j$ denote the conditional law of the label at slot $j$ in this lane on the remaining labels. For each label, $\sum_{j=i}^n p_j$ assigns it mass 1. Under a fixed sign, the first $n-2$ entries can be chosen freely without replacement and the last two are determined. Hence, with $u_m$ the uniform law and $D(p\|q)$ relative entropy,
$$D(X)=\log 2-H(\sigma)+\sum_{\text{lanes}}\sum_{i=1}^{n-2}\mathbb E D(p_i\|u_m).\tag{2}$$

Fix $G$. Set $Y=XR$. Its entropy gain is $I(R;Y\mid\sigma)$ since the sign is preserved and the rotations are independent. Expand mutual information by the chain rule in order of earliest position in each lane-triple. For a triple with earliest position $i$ and other positions $j,k$, condition on all earlier rotations. The data $Y$ and the earlier rotations recover the entire input prefix before $i$, since every rotation touching that prefix is already known, and we may use the full output. Thus the information for the current rotation is bounded below by the information from that prefix and $Y_i$. The prefix is independent of all rotations and the current rotation is uniform on the three ways to select its source for $Y_i$. The lower bound is the expectation, over sign and prefix, of
$$H((p_i+p_j+p_k)/3)-\tfrac13(H(p_i)+H(p_j)+H(p_k)).$$
Writing $\bar p$ for their average, this equals the average of $D(p_a\|\bar p)$ for the three indices. The triangle inequality then bounds the displayed difference below by $(h^2(p_i,p_j)+h^2(p_i,p_k))/12$.

Sum over rotations and average over the matching. The designated choices are independent of $X$, and charge distinct terms even if one choice is designated twice. By (1), the gain is bounded below by an absolute positive constant times
$$\sum_{\text{lanes}}\sum_{i=1}^{n-2} \mathbb E \sum_{j=i+1}^n (j-i)^{-3/2} h^2(p_i,p_j).\tag{3}$$

## The scale estimate

For $m$ probability vectors $p_1,\ldots,p_m$ averaging to $u_m$,
$$\sum_{j=2}^m(j-1)^{-3/2}h^2(p_1,p_j)\ge c_4 m^{-1/2}D(p_1\|u_m).\tag{4}$$
At a single label put $y_j=m p_j(\text{label})$, $x=y_1$, so $\sum y_j=m$. For $x\le8$ bound all weights below by $m^{-3/2}$ and include the zero difference at $j=1$. Jensen's inequality for $y\mapsto(\sqrt x-\sqrt y)^2$ gives a lower bound $m^{-1/2}(\sqrt x-1)^2$. This dominates $c m^{-1/2}(x\log x-x+1)$ by the continuous ratio, including its limit at 1. For $x>8$, use only $1\le j\le L=\lceil 4m/x\rceil\le m$. Their average is at most $x/4$, so Jensen and the minimum weight $L^{-3/2}$ give $x/(4\sqrt L)\ge c x^{3/2}/\sqrt m$ since $x\le m$. This again dominates the required scalar deficit. Divide by $m$ and sum over labels. This proves (4).

Using $m\le n$ and (4) in (3), taking half the sum of this bound and the sign bound from (1), proves the claimed contraction by (2). From a point mass, after $t$ steps the deficit is at most $2n\log(n)\exp(-ct/\sqrt n)$. The distance in total variation is at most $h$ by Cauchy–Schwarz, hence at most the square root of the deficit. This gives the upper bound $O(\sqrt n(\log n+\log(1/\epsilon)))$. Products with the order reversed have the same law at each fixed time by independence.

## Lower bound and gap

Use left multiplication for the lower bound. Let $N=2n$, $\omega=2\pi/N$, and $\Phi(\pi)=\sum_{a=1}^N\cos(\omega(\pi(a)-a))$. A fresh matching is rotation invariant and has one-card displacement $2j+1$ modulo $N$ with probability $a_j=C_jC_{n-1-j}/C_n$ for $0\le j<n$, by the chord splitting formula. Reflection cancels the sine terms, so $\mathbb E[\Phi(W\pi)\mid\pi]=r_n\Phi(\pi)$ with $r_n=\sum a_j\cos(\omega(2j+1))$. We have $1-r_n\asymp1/\sqrt n$ by retaining the middle third of the chord distribution for the lower estimate and bounding $a_j\le C(1+\min(j,n-1-j))^{-3/2}$ and $1-\cos t\le t^2/2$ at the nearer end for the upper estimate.

Write $B$ for the maximum height of the Dyck path of $W$, opened at smaller endpoints. The height counts chords crossing each cut, so
$$|\Phi(W\pi)-\Phi(\pi)|\le 2\omega\sum_{(i,j)\in W,\ i<j}(j-i)\le4\pi B.$$
The second moment $\mathbb E B^2$ is $O(n)$. To see this, cyclically rotate a uniform simple walk of length $N+1$ ending at $-1$ just after the first global minimum of its partial sums. This is the unique cyclic start with all partial sums before the last nonnegative, by the inequalities on either side of the first minimum (the wrapped part has offset $-1$). No nonidentity cyclic rotation fixes the word, since any repetition count would divide its total $-1$. Deleting the last step after rotation therefore gives a uniform Dyck path of height at most the original range. Reflection after first hitting $h\ge1$ gives conditional maximum tail $\binom{2n+1}{n-h}/\binom{2n+1}n$. For the negative minimum use $h-1$ instead of $h$. The ratio at $s$ is zero for $s>n$, otherwise $\prod_{i=0}^{s-1}(n-i)/(n+2+i)\le e^{-s(s+1)/(2n+1)}$. Summing gives the asserted second moment.

The law of total variance gives $V_{t+1}\le r_n^2 V_t+Cn$, hence $V_t\le C'n^{3/2}$ from identity and under either uniform coset law (use the same inequality for the larger of the two equilibrium variances). Under the uniform law the mean is zero since each single image is uniform over its $n$ eligible positions and the corresponding $n$th roots of unity sum to zero, while the mean at time $t$ from identity is $2n r_n^t$. For $t=\lfloor c_5\sqrt n\log n\rfloor$ with $c_5>0$ sufficiently small its square dominates $n^{3/2}$ by a power of $n$. Testing the event of exceeding half this mean and applying Chebyshev gives distance tending to one. The distance is nonincreasing because each step maps uniform to uniform on the next coset.

Finally linearize the two-step entropy contraction around uniform with densities $1+\eta f$ for arbitrary mean-zero $f$. The quadratic coefficient in the deficit is $\|f\|_{L^2}^2/2$. The full matching operator is self-adjoint (all generators are involutions), so its square is positive semidefinite and preserves each coset, acting on densities and observables by the same matrix. The two-step norm on centered functions is at most $1-c/\sqrt n$. The restriction of $\Phi$ gives eigenvalue $r_n^2$ by squaring (the left and right kernels are interchanged by inversion and $\Phi$ is inversion invariant), proving the order of the gap.


## Accuracy and the group algebra

For large $n$, $r_n>0$. Testing total variation with $\Phi/(2n)$ gives distance at least $r_n^t/2$ at every time $t$. Together with the fixed-error lower bound at $\epsilon=1/2$ this shows
$$
t_{\rm mix}(\epsilon)=\Theta\!\big(\sqrt n(\log n+\log(1/\epsilon))\big)
\qquad (0<\epsilon\le1/2)
$$
uniformly as $n$ grows. Indeed $-\log r_n\asymp n^{-1/2}$, so for $\epsilon\le1/4$ this gives the second term, and above $1/4$ the first term suffices. Distances are the same from any deterministic initial permutation with the target coset translated accordingly.

For $n\ge2$ the group generated has order $(n!)^2$ and index $\binom{2n}n$ in $S_{2n}$. The normalized operator on the full group splits into this many isomorphic components. Each has two phases exchanged by the walk, and its square acts on each phase by an irreducible kernel with a positive diagonal. The eigenspace of the square at 1 on each phase is one-dimensional, by the maximum principle. Thus in each component the constant and the phase sign give one copy each of $1$ and $-1$, and the remaining spectrum is symmetric by multiplication with the phase sign. The square is positive semidefinite because the operator is real symmetric. Scaling back, Stanley's unnormalized operator $R_n$ has eigenvalues $\pm C_n$, each with multiplicity $\binom{2n}n$, and the largest remaining absolute eigenvalue is $C_n(1-\Theta(n^{-1/2}))$. This describes the spectral edge. A complete eigenvalue list or cutoff profile for the full permutation remains open in this argument.

