# A Fourier argument for powers of two

**Theorem.** Assume the jumps, conditional on moving, have rational probabilities. Suppose every stable node is \(x^k\zeta^j\), where \(0<x<1\), \(k\) is a positive integer, and \(\zeta\) is a primitive \(M\)-th root of unity for a power of two \(M\). Assume additionally that every algebraic conjugate of \(x\) is \(x\) or \(x^{-1}\). Then eventual fairness forces symmetry.

This is the case without Galois shifts in the [odd-order argument](prime-power.md). The even-order case needs a different separation step because the difference of two odd phase indices is even. The proof uses additive Fourier series of quadratic characters on successive powers of two.

Suppose there is a counterexample. Take \(M=2^t\) minimal. A rational \(x\) is excluded by [the local arithmetic criterion](arithmetic.md), so \(x\) is quadratic of norm one. Let \(F_k(b)\) be the multiplicity difference between the two sides at \(x^k\zeta^b\). By the same phase action as Section 1 of the odd-order proof, with all shifts zero, the Galois sign for inversion of \(x\) must factor through an even nontrivial character of the units modulo \(M\). Otherwise the identity phase action with negative sign would force all differences to vanish. Consequently \(t\ge3\) and the character is
\[
 \chi(b)=\begin{cases}
 1 & b\equiv\pm1\pmod8,\\
 -1 & b\equiv\pm3\pmod8,\\
 0 & 2\mid b .
 \end{cases}
\]
Indeed every unit congruent to one modulo eight is a square modulo \(2^t\), by lifting an odd square one bit at a time, and evenness here means invariance under negation. On phases of order less than eight the multiplicity difference must vanish. On each order \(2^s\) with \(3\le s\le t\) it has the form
\[
 F_k(2^{t-s}b)=D_{k,s}\chi(b)\qquad(b\text{ odd}).
\]

Let \(h\) be the first layer containing a phase of order \(M\). As in Section 2 of the odd-order proof all nodes of that order occur there, and they match including their local interpolation functionals. Every lower-index phase has even index, hence cannot supply a product of odd index. Thus the product identity
\[
 \prod_{k,b}(1-\zeta^b x^k)^{F_k(b)}
 =
 \prod_{k,b}(1-\zeta^{b-j}x^{k-h})^{F_k(b)}                    \tag{1}
\]
holds for all odd \(j\).

We need primes where \(x\) has prescribed residue order \(n\) divisible by eight. The elementary quadratic norm argument in Section 5 of the odd-order proof gives them unchanged with the following details. If the largest prime divisor \(P\) of \(n\) is at least five, the earlier proof works and its sole small obstruction \(n=10\) cannot occur. If \(P\le3\), a nonprimitive prime over three would require the residue order to be both a multiple of eight and a divisor of two or four. A nonprimitive prime over two would require the order to divide three. Thus \(n\) would have to be \(2^i\) or \(3\cdot2^i\) with \(i\ge3\). In those cases the valuation of \(x^{n/2}-1\) at such a prime, normalized by \(v(2)=1\), is at least two. Indeed the residue order divides \(n/8\), and two successive squarings starting with valuation at least \(1/2\) give valuations at least one and two. It follows that \(v(x^{n/2}+1)=1\), so the cyclotomic factor has valuation at most one. Without a primitive prime the quadratic integer \(U_n\) in that proof would be at most four, while the same lower bound gives
\[
 U_n\ge z^{-4}(1-z-z^2)^2>4,\qquad z=(3-\sqrt5)/2.
\]
This proves the needed prime assertion. In particular these primes have odd residue characteristic.

For \(M=8\), all differences have order eight. At the largest differing layer \(k\), necessarily \(k>h\), take a prime of residue order \(8k\) for \(x\). Exactly one left factor in (1) then has nonzero valuation with nonzero exponent. All right factors are units since their positive offsets are smaller than \(k\). This is impossible.

Now \(M\ge16\). Suppose some discrepancy is away from \(h\). Among all \(D_{k,s}\ne0\) with \(k\ne h\), take the maximum \(L\) of
\[
 |k-h|\quad(s<t),\qquad (k-h)/2\quad(s=t).
\]
The latter is positive because an order \(M\) discrepancy needs \(k>h\). Take a prime with residue order \(LM\) for \(x\), an integer divisible by eight. On the right of (1), a term of order below \(M\) can contribute only if \(L\mid k-h\) in the sense that \((k-h)/L\) is an integer. A term of order \(M\) can contribute only if \((k-h)/(2L)\) is an integer, since its phase relative to the sample has order at most \(M/2\). Zero offsets have no contribution since all factors at zero offset involve nontrivial roots of unity of order prime to the residue characteristic.

If \(L\) is not an integer, only the order \(M\) term at \(h+2L\) can contribute. Write \(x^{2L}\equiv\zeta^{2c}\) for odd \(c\). Its valuation is a fixed positive multiple of \(D_{h+2L,t}\chi(j-2c)\), a nonconstant function of odd \(j\), contradicting (1).

If \(L\) is integral write \(x^L\equiv\zeta^c\) for odd \(c\). The possible contributions are from offsets \(\pm L\) at lower orders and \(2L\) at order \(M\). Their positive factor valuations before multiplication by the exponents are equal, since \(1-u,1-u^{-1},1-u^2\) have the same valuation when \(u\equiv1\) in odd residue characteristic. Putting \(j=c+2w\) gives
\[
 F_{h+L}(2w)+F_{h-L}(2(w+c))
   +D_{h+2L,t}\chi(2w-c)=\text{constant}                     \tag{2}
\]
on \(\mathbb Z/(M/2)\), again allowing absent layers with coefficient zero.

For \(a=t-s-1\ge0\), the order \(2^s\) component of \(F_k(2w)\) is a scalar times
\[
 T_a(w)=\begin{cases}
 \chi(w/2^a) &2^a\mid w,\\
 0 &\text{otherwise}.
 \end{cases}
\]
Its additive Fourier support consists of all characters of exact order \(2^{a+3}\). Indeed on one period of length \(2^{a+3}\) its transform at index \(j\) is \(\sum_{b\bmod8}\chi(b)e^{-2\pi i jb/8}\). This vanishes for even \(j\) by translation by four, and is nonzero for odd \(j\) since it is then \(\chi(j)\) times its value \(2\sqrt2\) at one. Thus distinct \(a\)'s have disjoint support, and at each such order \(T_a(w)\) and \(T_a(w+c)\) are independent since translation by odd \(c\) has distinct multipliers at indices one and three. The last function in (2) has Fourier support at order four because it changes sign under \(w\mapsto w+2\). None has a constant component. Consequently every coefficient in (2) must vanish, contradicting maximality of \(L\).

If differences remain only at \(h\), let \(2^s\) be their largest order. A prime of residue order \(2^s h\) for \(x\) singles out exactly one differing phase on the left of (1), whereas all right factors are units. This last contradiction proves the theorem.
