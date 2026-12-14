# A conductor criterion, including odd semiprime phase orders

Assume rational probabilities conditional on moving and stable nodes \(x^k\zeta^j\) as in [the prime-power proof](prime-power.md), now with \(M=\operatorname{ord}(\zeta)\) odd. Normalize the gcd of the layer indices to one and take \(M\) minimal. Suppose every conjugate of \(x\) is \(x\) or \(x^{-1}\), so the Galois shift subgroup is trivial.

**Theorem.** Under eventual fairness the walk is symmetric if \(M\) is a product of two distinct odd primes. No primitive phase of order \(M\) has to occur. More generally, suppose that inversion of \(x\) acts through a nontrivial character of the units modulo \(M\) with conductor \(f\). Symmetry follows whenever \(M/f\) is one or a prime.

Here conductor has a simple description. In a counterexample \(x\) cannot be rational by [the local criterion](arithmetic.md), so it is quadratic of norm one. The sign of inversion must factor through the cyclotomic action, since otherwise an automorphism reversing \(x\) and fixing all phases would already give symmetry. Write \(\chi\) for this nontrivial even quadratic character. On each odd prime-power factor it is either trivial or the quadratic character modulo the corresponding prime, since the kernel of reduction modulo the prime has odd order. Let \(f\) be the product of those primes where it is nontrivial. Thus \(f\ge5\), since the quadratic character modulo three is odd. The sign rule
\[
 F_k(uj)=\chi(u)F_k(j)
\]
for multiplicity differences implies that every differing phase order is divisible by \(f\), and that every primitive phase of a differing order at a given layer has nonzero difference. For \(M\) a product of two distinct odd primes this leaves \(M/f\) either one or prime, as claimed.

We use the elementary residue-order result of Section 5 of the prime-power proof for the quadratic unit or norm-one number \(x\). Every order required below is a multiple of \(f\), hence contains a prime at least five. The only possible exception is order ten at trace three. At a prime of residue order \(N\) for \(x\), a factor \(1-\eta x^k\) with \(\eta\) of order \(m\) and \(k\ne0\) is a unit whenever \(|k|m<N\). When \(km=N\) with \(k>0\), exactly one primitive phase of order \(m\) gives a nonunit, because the residue characteristic is prime to \(m\).

Let \(g\) be the smallest occupied layer. By the ordinary balanced expansion every node of index below \(2g\) matches, including the local interpolation functional. For a matched node \(x^h\theta\) the product identity is
\[
 \prod_{k,j}(1-\zeta^j x^k)^{F_k(j)}
 =
 \prod_{k,j}(1-\zeta^j\theta^{-1}x^{k-h})^{F_k(j)} .         \tag{1}
\]
At the first occurrence of phases whose orders do not divide \(f\), every such phase matches too. Indeed any product of phases of order dividing \(f\) still has order dividing \(f\). In either use of matching the whole primitive phase orbit is available by Galois symmetry.

If differences occur only at order \(M\), take a largest such index \(T\) and sample at \(g\). Residue order \(MT\) gives exactly one nonunit on the left of (1), and none on the right, which is impossible. The order-ten exception would have \(M=5,T=2\) and just one differing orbit. It is excluded by the single-orbit derivative calculation in Section 4 of the prime-power proof. This settles \(M=f\) and the case with no lower-order differences.

Write \(M=pf\) for an odd prime \(p\). Let \(S\) be the greatest differing index at order \(f\), and \(T\) the greatest at order \(M\), using zero for an absent order. We now have \(S>0\).

A useful observation for a matched sample \(x^h\theta\) of order \(m_0\nmid f\) is
\[
 \operatorname{lcm}(m_0,f)=M .
\]
At a prime where \(x^{S-h}\) reduces to a primitive \(M\)-th root, the order-\(f\) terms at \(S\) can thus be made to have either zero or nonzero total valuation on the right of (1) by varying \(\theta\) among primitive phases of order \(m_0\). Indeed write \(x^{S-h}\equiv\zeta^c\) with \(c\) a unit. The resonant phase is \(\theta\zeta^{-c}\). In the prime-power component of \(p\), the order of \(\theta\) is maximal. Choose its exponent congruent to \(c\) modulo \(p\) so the difference drops exactly one power of \(p\), or choose a different nonzero residue so it does not drop. This works also when \(p\mid f\), by taking the exponent \(c+p\) in the former case. At every other prime component the difference can be kept a unit by avoiding a single residue when a choice is needed. The Chinese remainder theorem realizes both choices. Exactly one primitive order-\(f\) phase is resonant in the first case and none in the second.

If at the minimum layer \(g\) a phase order divides \(f\), use that sample in (1). All right-hand factors have strictly smaller period bound than \(N=\max(fS,MT)\), since dividing by the sample can never increase the phase order. Unless \(fS=MT\), a prime of residue order \(N\) gives a unique nonunit factor on the left. If \(N=10\) is exceptional, then \(f=5,S=2,T=0\), again the sole differing orbit excluded by the derivative test. In the tied case \(S=pT\). Take the first sample outside the order-\(f\) subgroup, at some \(h\le T\). Use residue order \(M(S-h)\), strictly greater than \(MT=fS\). All right-hand terms except the order-\(f\) terms at \(S\) have strictly smaller bounds, since \(S-h>h\) and \(S-h>T\). The observation above gives a contradiction.

Finally suppose all phase orders at \(g\) lie outside the order-\(f\) subgroup. Take \(h=g\). Since \(S\ge2g\), we have \(M(S-g)>fS\). Use residue order \(N=\max(MT,M(S-g))\). If \(MT>M(S-g)\), only the order-\(M\) terms at \(T\) can contribute and they give a single nonunit. Otherwise the only possible right-hand contribution is from the order-\(f\) terms at \(S\). The variation observation again contradicts the constant left side. Here \(N\) is a multiple of \(M\ge15\), so there is no exceptional prime issue. This finishes the proof.
