# Recovering prime-power divisibility of hook lengths from the extension census

Working note on [MathOverflow 444983](https://mathoverflow.net/questions/444983/does-counting-extensions-of-standard-young-tableaux-determine-its-shape), 14 December 2026. This result is independent of the two-orbit argument.

## Theorem

Let $g_s(\lambda)$ be the number of ways to remove $s$ successive corners of a Young diagram $\lambda$ with $n$ cells, and let
$$
 G_\lambda(z)=\sum_{s=0}^n g_s(\lambda)z^s/s!.
$$
The extension counts determine this polynomial by [Stanley’s binomial transform](https://math.mit.edu/~rstan/ec/ch7supp.pdf#page=35), as recalled in the companion note.

For a prime $p$, put $q_i=p^i$, let $w_i$ be the number of hook lengths divisible by $q_i$, and put $d_i=q_i w_i$. In particular $d_0=n$. Then the lower Newton polygon of $G_\lambda$ for the valuation $v_p(p)=1$ is the graph on $[0,n]$ of
$$
 L(s)=-\sum_{i\ge1}\min(w_i,s/q_i).
$$
Explicitly, $v_p(g_s/s!)\ge L(s)$ for every $s$, with equality whenever $s=d_i$. The census therefore determines all $w_i$ at every prime, hence the multiset of hook valuations at each prime separately. It also determines $G_{\operatorname{core}_p(\lambda)}(z)$ modulo $p$, together with the other signed residues in Section 5.

This records the individual divisibility counts whose sum is the valuation of the hook product. It does not by itself identify which powers of different primes divide the same hook.

## 1. Ribbons and quotients

Here are the facts about quotients used in the proof. They can also be found in [Macdonald, *Symmetric Functions and Hall Polynomials*, Chapter I, §1, Example 8](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf). Represent a partition $\lambda$ by distinct beads at $b_i=\lambda_i+h-i$, padding to $h$ rows with $h$ a multiple of the modulus being used. In each residue class modulo $q$ form a smaller bead diagram at levels $\lfloor b_i/q\rfloor$. These give the $q$-quotient partitions.

The hooks are the differences $b_i-u$ for unoccupied nonnegative $u<b_i$. Thus the hooks divisible by $q$, divided by $q$, are the disjoint union of the quotient hooks with multiplicities. Packing each residue class downwards gives the $q$-core. The size lost is $q$ times the sum of the quotient sizes, which is $q$ times the number of hooks divisible by $q$. In particular $d_i$ is nonincreasing, since packing by $p^{i+1}$ preserves the residue counts modulo $p^i$.

A move of one bead down by $a$ to an unoccupied position removes a rim hook of size $a$, with sign $(-1)^b$ for $b$ the number of beads crossed. This is the bead form of Murnaghan–Nakayama. A sequence of moves of lengths divisible by $q$ cannot remove more cells than packing modulo $q$. If exactly this many are removed, the result must be the $q$-core.

We will also use this consequence. Starting with $\operatorname{core}_{pq}(\lambda)$, every component of its $q$-quotient is a $p$-core, since a further move of length $pq$ is impossible. Its $q$-core is $\operatorname{core}_q(\lambda)$, since packing modulo $pq$ preserves the $q$-residue counts.

## 2. A factorization with controlled denominators

Write $P_a$ for the power-sum symmetric functions and $F^\perp$ for the adjoint of multiplication by $F$ in the Hall inner product. By Pieri,
$$
 G_\lambda(z)=\ell\left((\exp(zP_1))^\perp s_\lambda\right),
 \qquad \ell(s_\nu)=1\ \text{for all }\nu.
$$
Define the $p$-typical factors
$$
 F_i(u)=\exp\left(\sum_{k\ge0}P_{q_i p^k}\frac{u^{p^k}}{p^k}\right)
       =\sum_{a\ge0}F_{i,a}u^a.
$$
Each $F_{i,a}$ is Schur-integral at $p$. In finitely many variables $F_i(u)$ is the product over variables $x$ of the Artin–Hasse series
$$
 E_p(x^{q_i}u),\qquad
 E_p(v)=\exp\left(\sum_{k\ge0}v^{p^k}/p^k\right)
 =\prod_{p\nmid m}(1-v^m)^{-\mu(m)/m}.
$$
The identity follows by taking logarithms. The binomial coefficients of an exponent integral at $p$ are integral at $p$, by approximating the exponent with nonnegative integers in $\mathbb Z_p$. The transition from monomial symmetric functions to Schur functions is integral. Hence $F_{i,a}^\perp$ has entries integral at $p$ by the integral Littlewood–Richardson rule.

Take $\alpha_0=1$ and define
$$
 \alpha_i=-\sum_{k=1}^i\alpha_{i-k}^{p^k}/p^k.
$$
Comparing logarithms gives
$$
 e^{zP_1}=\prod_{i\ge0} F_i(\alpha_i z^{q_i}),
 \qquad v_p(\alpha_i)=-\frac{q_i-1}{p-1}.
$$
For the valuation, induction shows that the summand with $k=1$ has the displayed valuation, and the others have valuation larger by $(p^k-1)/(p-1)-k>0$ for $k\ge2$.

## 3. Valuations and their sharpness

Consider a term choosing indices $a_i\ge0$ in the product, with $\sum_i q_i a_i=s$. Apply the adjoints in decreasing order of $i$, and put $T_j=\sum_{i\ge j}q_i a_i$. Each $F_{i,a_i}$ involves only power sums of index divisible by $q_i$. Consequently Murnaghan–Nakayama and the packing bound give
$$
 T_j\le\min(d_j,s)
$$
whenever the term survives. By integrality and the valuation formula above, each surviving term has valuation at least
$$
 -\sum_i \frac{q_i-1}{p-1}a_i
 =-\sum_{j\ge1}T_j/q_j\ \ge\ L(s).
$$

Suppose now $s=d_r$, allowing $r=0$. To attain the bound, all $T_j$ must equal $\min(d_j,s)$. This determines a unique choice of indices, namely $a_i=0$ for $i<r$ and $a_i=(d_i-d_{i+1})/q_i$ for $i\ge r$. Every other term has strictly larger valuation. For this choice, at each level $i\ge r$, after the factors strictly above level $i$ have acted, the only possible diagram is $\operatorname{core}_{pq_i}(\lambda)$. Acting at level $i$ must produce $\operatorname{core}_{q_i}(\lambda)$.

Starting at this intermediate diagram, any term of $F_{i,a_i}$ involving $P_{p^k q_i}$ with $k\ge1$ vanishes by applying that adjoint first. The diagram is a $pq_i$-core, so all moves by multiples of $pq_i$ are impossible. Only $P_{q_i}^{a_i}/a_i!$ remains. Let $\tau_1,\ldots,\tau_{q_i}$ be the components of its $q_i$-quotient before this move. The number of orders for the $a_i$ moves of length $q_i$ is
$$
 a_i!\prod_u\frac{f^{\tau_u}}{|\tau_u|!}.
$$
This counts independent corner removals on the runners interleaved arbitrarily. All orders have the same total sign because beads on each runner keep their relative order, so the permutation carrying the initial bead order to the packed order is fixed. Each bead jump contributes its permutation sign. After division by $a_i!$ we therefore obtain
$$
 \pm\prod_u\left(\prod_{c\in\tau_u}h(c)\right)^{-1},
$$
a unit at $p$ since the $\tau_u$ are $p$-cores. The extremal term is thus a unit times the predicted scalar, supported on one final diagram, so it survives $\ell$ and cannot cancel. This proves equality at $d_r$.

The function $L$ is convex and piecewise linear with precisely the possible slope transitions at $d_i$. All those points are attained, proving the Newton polygon formula. More explicitly, on the open interval $(d_{i+1},d_i)$ the slope equals $-\sum_{j=1}^i p^{-j}$. These slopes are distinct. Their horizontal lengths, inserting zero for absent slopes, recover the whole sequence $d_i$ even if some coincide.

## 4. A residue of the core’s polynomial

Let $H_\lambda=\prod_{c\in\lambda}h(c)$ and $\kappa=\operatorname{core}_p(\lambda)$. The same factorization gives
$$
 H_\lambda G_\lambda(z)\equiv
 z^{d_1} H_\kappa G_\kappa(z)\pmod p.
$$
In fact $v_p(H_\lambda)=\sum_{i\ge1}w_i$. After multiplication by $H_\lambda$, all terms vanish modulo $p$ unless $T_j=d_j$ for every $j\ge1$. The positive-index factors then leave a fixed unit times $s_\kappa$, with weight $d_1$. The factor $F_0$ acts as $e^{zP_1}$ on that diagram because the higher power sums annihilate it. Hence the reduction is a unit times $z^{d_1}G_\kappa(z)$. Comparing the coefficient of degree $n$ gives the unit $H_\kappa$ modulo $p$, since $H_\lambda G_\lambda$ is monic by the hook-length formula. Its coefficient at degree $d_1$ is this same unit, allowing recovery of $G_\kappa$ modulo $p$.

## 5. Residues at the other slopes

The same argument detects some mixed divisibility. Fix $r\ge1$, write $q=p^r$, $\tau=\operatorname{core}_{pq}(\lambda)$, and let $[z^s]G_\lambda=C_s$. Put $B=d_{r+1}$ and $M=(d_r-d_{r+1})/q$. For $0\le a\le M$ the ratio below is integral at $p$ and
$$
 \frac{C_{B+qa}}{C_B\alpha_r^a}\equiv
 \frac{1}{a!}\ell\big((P_q^\perp)^a s_\tau\big)\pmod p.
$$
This is the signed count of $q$-rim-hook deletion chains on $\tau$, divided by $a!$, reduced modulo $p$. Integrality follows from the Newton bound since $L(B+qa)-L(B)=a v_p(\alpha_r)$. Equality of the valuation bound in Section 3 requires all $T_j$ maximal. This uniquely fixes the indices above $r$ as for the endpoint $B$, gives $a_r=a$, and sets the lower indices to zero. The higher factors produce the same scalar times $s_\tau$ as in the endpoint calculation. On that diagram only $P_q^a/a!$ contributes at level $r$. Every remaining term has strictly larger valuation, proving the congruence, including when its right hand side is zero.

There is a useful interpretation for $p=2$. Write $\tau_1,\ldots,\tau_q$ for the components of the $q$-quotient of $\tau$. They are all $2$-cores, hence staircases (allowing the empty diagram). The generating polynomial of these residues is
$$
 \sum_{a=0}^M \frac{C_{B+qa}}{C_B\alpha_r^a}z^a
 \equiv\prod_{u=1}^q G_{\tau_u}(z)\pmod2.
$$
Indeed, for each tuple of final quotient diagrams the sign of the paths is fixed by the initial and final bead orders. Interleavings cancel the factorial, giving a product of the skew counts $f^{\tau_u/\nu_u}/(|\tau_u|-|\nu_u|)!$. Each such factor is integral at $2$ by the termwise argument of Section 3 for a $2$-core. Thus the fixed sign can be dropped modulo two before summing over the tuples.

For any prime $p$, the endpoint $a=M$ gives the reciprocal of the product of the hooks of the $\tau_u$, up to sign, modulo $p$. In particular, suppose $p>2(w_r!)$. Then $w_r<p$ so there is no hook divisible by $pq$, meaning $\tau=\lambda$ and $M=w_r$. Define the positive integer
$$
 Q=\prod_{c:\,q\mid h(c)} h(c)/q.
$$
It is the hook product of the $q$-quotient. The ordinary hook formula and the interleaving count show that $M!/Q$ is an integer. Hence $1\le Q\le M!<p/2$, and the endpoint residue $\pm Q^{-1}$ determines $Q$ **exactly**. For every prime $\ell>\sqrt{M}$, no hook of this quotient can have a factor $\ell^2$. Therefore $v_\ell(Q)$ gives precisely the number of hooks of the original diagram divisible by $q\ell$.

## Status

The proof uses classical symmetric-function and abacus identities. The factorization and valuation argument here were developed during this investigation. No literature priority is asserted. The separate prime-power data do not yet imply the hook-multiset criterion of the companion note.
