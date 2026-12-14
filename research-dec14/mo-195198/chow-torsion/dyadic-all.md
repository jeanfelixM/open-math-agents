# Rank one with dyadic phases and rational jumps

**Theorem.** Consider a nontrivial finitely supported integer walk of span one, with rational jump probabilities conditional on moving. Suppose that all nonunit stable nodes have the form \(x^k\zeta^j\), where \(0<x<1\), \(k\) is a positive integer and \(\zeta\) has order a power of two. Then eventual fairness forces symmetry. There are no assumptions on the Galois shifts, the phase orbits at individual radii, or the root multiplicities.

The rational part of the proof uses the [complete-layer argument](dyadic-full.md) and its [exact elimination script](split_orders.py) with [rational routines](small_orders.py). The missing half-layer cases use 70 supplementary exact checks. The proof for quadratic radial powers is analytic and arithmetic. Together with [odd prime powers](prime-power.md) this covers every single-prime phase subgroup under the rational jump assumption.

## 1. Normalization

Suppose there is a counterexample. As in the preceding notes take the gcd of the occurring \(k\)'s to be one and \(M=2^t\), the order of \(\zeta=\exp(2\pi i/M)\), minimal. There are no positive nodes. The purely negative case is already excluded by [the spectral notes](../walkinverse_spectral.md). Write \(d\) for the order of the subgroup of Galois shifts in the [dyadic-shift proof](dyadic-shifts.md). Orders with \(8\mid M/d\) were settled there. The divisibility in Section 1 of [the uniform-orbit proof](dyadic-uniform.md) used only absence of a positive node and the affine action, and shows that \(M/d\) is even.

We therefore have \(M/d=2,4\). In the second case replace \(x\) by its positive square root and double all indices. Write \(x,k\) for the resulting coordinates, and put
\[
 y=x^{M/2}.
\]
This is the original radial parameter raised to the original power \(d\), so it is rational or quadratic of norm one. The local arithmetic criterion rules out every odd prime place where \(y\) is a nonunit. In the rational case \(y=2^{-A}\) for a positive integer \(A\).

At phase order \(M/r\), with \(r\) a power of two, an occupied layer \(k\) requires \(r\mid k\). Write \(F_k(a)\) for the stable multiplicity difference between the two sides at phase index \(a\), so the relevant indices obey \(a/r\) odd. Under Galois automorphisms
\[
 \sigma(x)=x^\epsilon\zeta^v,\quad \sigma(\zeta)=\zeta^u,\qquad
 F_k(ua+kv)=\epsilon F_k(a).
\]
Here \(v\) is even, \(u\) odd and \(\epsilon\) the sign of the action on \(y\). The formula also holds with the total multiplicity in place of the difference and plus sign. Invariance under multiplication of the phase by odd squares and under negation, proved in the shift notes, gives at most two values on each order, indexed by
\[
 \chi(j)=1\ (j\equiv\pm1\bmod8),\qquad
 \chi(j)=-1\ (j\equiv\pm3\bmod8).
\]
Orders below eight have a single class up to negation. If \(k/r\) is odd, even the two classes must have equal values. For orders at least eight a shift of exact 2-adic valuation one exists in the normalized coordinates, by the observation about doubling in [the complete-layer argument](dyadic-full.md). Invariance under twice that shift at the divided phase, together with negation, suffices.

If \(4\mid k/r\), the shift of the divided index has no effect modulo eight. At such a phase order all primitive phases occur whenever one occurs, and a nonzero difference has nonzero values on all of them. The only possible incomplete order has \(k/r\equiv2\pmod4\), and then exactly one character class may be present.

## 2. Descent through the phase orders

The following descent ensures that it suffices to treat the largest displacement in just one orientation. Let \(K\) be the largest index with any multiplicity difference. Start at the highest phase order actually occurring at indices at most \(K\), ignoring higher indices for this choice only. Call it \(M'\), with first occurrence at \(h\) in the original indices. All differences are at orders dividing \(M'\).

Every node of order \(M'\) at this first occurrence has matching local interpolation functionals. In the first step of the descent this follows because the products of lower orders cannot supply that order. In subsequent steps all previously discarded orders have their first occurrences strictly above \(K/2\). No factor at a squared frequency from those orders can occur at cost at most \(K\). A path beginning with an unsquared frequency of a discarded order and followed by squares of smaller orders retains that larger phase order. Hence the same isolation applies by (6) of [the spectral notes](../walkinverse_spectral.md). In particular all these first nodes are present on both sides, with the same multiplicities.

For the product comparison pass from \(M\) to \(M'\) by dividing all retained phase indices and layer indices by \(R=M/M'\), and replacing \(x,\zeta\) by \(x^R,\zeta^R\). The layer divisibility ensures integral indices, and \(y\) remains unchanged. The multiplicity difference is zero outside the retained range, so all these omitted factors cancel from the product comparison. We now use \(M,x,\zeta,h,K\) for the reduced notation. The conclusions of Section 1 still apply, since the quotient \(k/r\) does not change and the affine action descends.

Let \(H\) be the largest layer with a full-order difference, or zero. If nonzero it is strictly above \(h\). Let \(L\) be the largest \(|k-h|\) with a lower-order difference, or zero. Put \(T=\max(H,L)\). If \(T<h\), there is no full-order difference and \(K<2h\). Discard this phase order, returning to the original indices to choose the highest remaining order occurring at indices at most the original \(K\). This preserves the descent invariant and strictly decreases the order. The process cannot discard all differences, and therefore reaches
\[
 T\ge h .                                                     \tag{1}
\]
At this step we need only the ordinary comparison at residue order \(2T\), and never the second comparison used in the shift notes when \(T<h\).

One additional observation will be used in the finite cases. If \(g\) is the smallest layer with any retained node, then every multiplicity difference at \(k<2g\) is zero by exactly the same path argument. In particular \(2g\le K\). At \(g\) itself, all the occupied phases have matching local interpolation functionals. At cost \(2g\) any unsquared singleton discrepancy must occur at the square of a node of layer \(g\), since the only other possible contributing terms are squared singletons.

## 3. The outer comparison

At every matched phase \(j\) of layer \(h\) the leading interpolation coefficient gives
\[
 \prod_{k,a}(1-\zeta^a x^k)^{F_k(a)}
 =\prod_{k,a}(1-\zeta^{a-j} x^{k-h})^{F_k(a)} .              \tag{2}
\]
The samples are all odd \(j\), or the odd \(j\) in one class \(\chi(j)=\delta\). In the second case \(h\equiv2\pmod4\). We also have \(G'_U(1)=G'_V(1)\). These products and derivatives are unchanged by canceling all matched factors.

Suppose a prime gives \(y\) residue order \(2T\). Then \(x\) has residue order \(MT\) and \(x^T\equiv\zeta^c\) with odd \(c\). Only layer \(h+T\) can contribute on the right, since \(T\ge h\) and all lower-order differences have absolute displacement at most \(T\), whereas full-order differences have smaller positive displacement. The contributing multiplicity at this layer is \(F_{h+T}(j-c)\), times a fixed nonzero valuation independent of the sample. Thus
\[
 F_{h+T}(j-c)=C_c                                            \tag{3}
\]
on the sample set. With all odd samples this implies vanishing at all even phase indices since \(F_{h+T}(0)=0\).

With half the samples, if \(T\) is odd then \(h+T\) is odd and admits no lower order. If \(4\mid T\), then \(h+T\equiv2\pmod4\). Its only possible lower order is \(M/2\), uniform on that order by Section 1. The sample set contains both odd classes modulo four, so (3) again implies vanishing. If \(T\equiv2\pmod4\), it suffices that both signs of \(\chi(c)\) occur among the available primes. For the sign matching \(\delta\) take \(j=c\) to get \(C_c=0\). The resulting vanishing holds on phase indices zero modulo eight and, using evenness, on both classes \(\pm2\bmod8\). For the other sign, the set \(j-c\) covers one of those latter classes and the class four modulo eight, giving vanishing on all even indices.

Once this is proved, \(L<T\), so \(H=T>h\). On the left of (2) a lower-order contribution would require \(k\ge2T\), but \(k\le h+L<2T\). The full-order contribution is at \(k=T\) in exactly one primitive phase. In the quadratic case the full-order multiplicity difference, if nonzero, is nonzero at every primitive phase, as proved below. In the rational case the same holds unless \(T\equiv2\pmod4\) and \(A\) is odd. In that case both signs of \(\chi(c)\) again suffice. This contradicts zero valuation on the right.

## 4. Rational \(y\)

When all odd samples are present the proof is already given in [the complete-layer argument](dyadic-full.md). The argument there also handles the formal order two after reduction: the products may be lifted to a higher dyadic order by taking complete fibers, preserving all sample equations. For half the samples we necessarily have \(A\) odd and \(h\equiv2\pmod4\). An even residue order for \(2^{-A}\) exists except at \((A,2T)=(1,6)\) by the rational cyclotomic estimate. The two sign choices needed for \(T\equiv2\pmod4\) are supplied by the elementary split-prime argument of Section 2 of the complete-layer proof whenever \(AT/2\ge7\). Thus the only cases left by (1) and Section 3 are
\[
 (A,T)=(1,2),(1,3),(1,6),(1,10),(3,2),(5,2),
 \qquad h\le T,\quad h\equiv2\pmod4 .
\]

Here is the precise extra computation for these cases. There is no odd layer before \(h\), since an odd layer could only have full order. Thus \(g\) ranges over even integers from two through \(h\). Take all columns of Section 4 of the complete-layer proof with \(k\ge2g\), keeping the full-order range \(h<k\le T\) and lower-order range \(|k-h|\le T\). Use its logarithmic derivative and 2-adic rows and its even residue order rows at the available half of the primitive samples. For odd residue order primes the high-layer rows can be taken as follows. If \(y\) has odd residue order \(n\) then \(x^n\equiv\zeta^{2c}\), and one can choose a prime with even \(c\). Indeed conjugating by a map with \(v\equiv2\pmod4\) and odd cyclotomic multiplier changes the parity of \(c\). Such a map exists because \(A\) is odd and \(x^{M/4}=2^{-A/2}\). A lower-order term cannot contribute on the right, and no left term contributes since a power of \(y\) would have to be minus one. For a full-order term with \(n\mid k-h\) the resonant phase is \(j-2c(k-h)/n\). If this column splits, \(k\) is even, so this phase has the same character as \(j\). The corresponding valuation is \(v_q(2^{A(k-h)}-1)\), by multiplying over the primitive phases. Thus the odd-order row uses only uniform columns and the split columns of the sampled sign.

If some lower order \(M/r_0\) occurs at \(g\), add the even residue-order rows using this layer's matched samples, replacing \(h,j\) by \(g,r_0j\) for all admitted odd indices \(j\) at this order. The 2-adic row in that comparison is proportional to the phase-count row because every differing \(k\ge2g\). It suffices to try each possible single occupied lower order at \(g\), taking both choices of sign when that orbit can split. If no lower order occurs at \(g\), we must have \(g=h\). In that case every discrepancy at \(2g\) must have order \(M/2\) by the final observation in Section 2.

The [supplementary script](half_orders.py) implements these rational systems with the same prime and row routines. The script output records trivial kernels in all seventy cases. Run it beside [split_orders.py](split_orders.py) and [small_orders.py](small_orders.py) with the Python standard library. Thus the rational case is complete.

## 5. Quadratic \(y\) and its sign character

A nonzero multiplicity difference cannot be constant on an entire phase order since an automorphism reversing \(y\) preserves that order. Thus it requires \(m=M/r\ge8\), \(k/r\) even, and on that order it is a nonzero multiple of \(\chi(a/r)\). Indeed negation and unit squares leave at most two values, and an automorphism reversing \(y\) must interchange them. In particular there is no zero value on that order.

Put \(z=\sqrt y=x^{M/4}\). For any automorphism write \(\tau=v/2\bmod2\), so \(\sigma(z)=(-1)^\tau z^\epsilon\). A nonzero difference implies one of the following two identities for every automorphism, according to its index.
\[
 \epsilon=\chi(u)\quad(4\mid k/r),\qquad
 \epsilon=(-1)^\tau\chi(u)\quad(k/r\equiv2\pmod4).           \tag{4}
\]
This is just the action on the divided phase index. Its translation by \((k/r)v\) modulo eight is zero in the first case and \(4\tau\) in the second. Consequently \(y+y^{-1}\ne3\). In the first case \((y-y^{-1})/\sqrt2\) is rational by (4), while in the second case \((z-z^{-1})/\sqrt2\) is rational. Trace three would give squared ratios \(5/2\) and \(1/2\), respectively.

For use in Section 3, every even residue order \(n\ge8\) exists for such a quadratic \(y\). For multiples of eight this was proved in [the dyadic notes](dyadic.md). When the largest prime divisor is at least five, Section 5 of [the odd-order proof](prime-power.md) applies, with its only exception now excluded by the trace. For \(n=2\cdot3^j\) or \(4\cdot3^j\) with \(j\ge2\), the only possible nonprimitive prime is three because the residue order over two divides one or three. At a nonprimitive prime over three the valuation of \(y^{n/3}-1\) is strictly greater than \(1/2\): starting at valuation at least \(1/2\) for \(y^{n/3^j}-1\), the first cubing already gives at least \(3/2\). The binomial estimate bounds the valuation of \(\Phi_n(y)\) by one. The normalized norm in the odd-order proof would thus be at most nine, below its elementary lower bound for \(\varphi(n)\ge6\). At \(n=12\), the two possible nonprimitive primes are two and three, with residue orders three and four respectively. Both are unramified in the quadratic field if they contribute, since the indicated orders require residue degree two. Thus \(v_2(y^6-1)\ge2\) and \(v_3(y^4-1)\ge1\) at the respective contributing primes, giving valuations at most one for \(\Phi_{12}(y)\). The normalized norm would be at most \(36\), whereas for \(y+y^{-1}=A/B\) in lowest terms it is \((A^2-3B^2)^2\ge36\), with equality only at the excluded trace three.

If all odd samples occur, this resolves \(T\ge4\) through Section 3. For \(T\le3\), all possible discrepancies have \(k/r\) a positive even integer. Full orders have \(k\le T\) and lower orders have \(k\le h+T\le6\). Thus the only possibilities are \((k,r)=(2,1),(4,2)\). For either, the unnormalized ratio contributed by that order is an integral power of
\[
 R_m(w)=\frac{1-\sqrt2\,a+a^2}{1+\sqrt2\,a+a^2},
 \qquad a=x^{km/8}w^{m/8},\quad m=M/r .
\]
A single nonzero exponent is impossible by the equality of logarithmic derivatives at one, since the displayed rational function of \(a\) has nonzero derivative for \(0<a<1\). If both occur, (2) at the samples \(j,j+8\) keeps the full-order factor fixed and inverts the other. The latter must therefore have absolute value one. This is impossible: at \(w=x^{-h}\zeta^{-j}\) its parameter \(a\) has nonzero real part since its phase is a primitive sixteenth root. The difference of squared numerator and denominator magnitudes is \(-4\sqrt2(1+|a|^2)\operatorname{Re}a\).

## 6. The half-layer in the quadratic case

If only half the full-order phases occur at \(h\), we have \(h\equiv2\pmod4\) and \((-1)^\tau\chi(u)=1\) for all automorphisms. Indeed they must preserve the present character class. The second alternative of (4) is therefore impossible, so every discrepancy has \(4\mid k/r\), and \(\epsilon=\chi(u)=(-1)^\tau\).

It follows that \(y\in\mathbb Q(\sqrt2)\) and that \(z\) also lies there, with conjugate \(-z^{-1}\). The absence of nonunit valuations at odd primes implies that \(y\) is a unit. The sole prime over two in \(\mathbb Q(\sqrt2)\) is fixed by conjugation and the norm is one. Thus \(z\) is also a unit. Put \(u_0=z^{-1}>1\). The trace \(u_0-u_0^{-1}\) is a positive even integer since the ring of integers is \(\mathbb Z[\sqrt2]\), so \(u_0\ge1+\sqrt2\).

It remains to obtain both signs of \(\chi(c)\) at \(T=2n\), \(n\) odd. For each odd \(e\) write
\[
 B(e)=\frac{u_0^e+u_0^{-e}}{\sqrt2},
 \qquad B(e)^2-1=\frac{y^e+y^{-e}}2 .
\]
Each \(B(e)\) is an even integer by conjugation and integrality. For \(n\ge5\) both \(B(n)-1\) and \(B(n)+1\) have prime factors giving residue order \(4n\) for \(y\). To verify this define, for \(s=\pm1\),
\[
 C_s(n)=\prod_{e\mid n}\big(B(e)+s\chi(n/e)\big)^{\mu(n/e)} .
\]
Any odd prime appearing in these factors gives \(y\) residue order \(4f\) for some \(f\mid n\). At that prime \(z^f\) has order eight, hence \(B(fa)\equiv\chi(a)B(f)\) for every odd \(a\). Thus the prime appears in just one of the two quotients \(C_s\). Their product equals \(y^{-\varphi(n)}\Phi_{4n}(y)\) by Möbius inversion, so they are positive integers. A nonprimitive prime divisor of this product must be the largest prime divisor \(P\) of \(n\), to exponent at most one. For \(P\ge5\) use the binomial bound in the odd-order proof. For \(P=3\) use the unramified prime over three, since the nonprimitive residue order must be four. The product is odd.

On dividing each factor by \(u_0^e/\sqrt2\) the two ratios become \(1\pm\sqrt2 u_0^{-e}+u_0^{-2e}\). Their product is at least one, so each and its reciprocal are at most \(\exp(\sqrt2 u_0^{-e})\). Consequently
\[
 C_s(n)\ge u_0^{\varphi(n)}
     \exp\left(-\sqrt2\sum_{e\ge1\text{ odd}} u_0^{-e}\right)
 >u_0^{\varphi(n)}/3>P .
\]
The sum is at most \(1/2\), and for the last inequality use \(\varphi(n)\ge P-1\) when \(P\ge5\) and \(\varphi(n)\ge6\) otherwise. This proves the claim. At the resulting primes \(x^T\equiv\zeta^c\) implies \(B(n)\equiv\chi(c)\), so both signs are indeed available.

For \(T=2\) there is no possible discrepancy since \(4\mid k/r\). At \(T=6\), the only possible layer at the maximal displacement is \(k=h+6=8\) with \(h=2,r=2\). Indeed \(h=6\) would give \(k=12\) with no lower-order choice satisfying the divisibility. A full-order difference at \(T=6\) is impossible. A prime of order twelve exists by Section 5 above. On the available samples in (3), one can make \(j-c\) divisible by four or equal to two modulo four. The former gives zero there, while the latter is nonzero at the sole possible order. This contradiction handles the last exceptional displacement, completing the proof.
