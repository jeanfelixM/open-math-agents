# Dyadic phases with a complete matched layer

**Theorem.** Under the rational conditional jump assumption, take the normalized dyadic notation of [the uniform-orbit argument](dyadic-uniform.md). Suppose \(y=x^d\) is rational. If every primitive phase occurs at the first layer containing a phase of order \(M\), eventual fairness forces symmetry. Other layers may have different multiplicities on the two classes of primitive phases, even when the Galois shifts have maximal possible order.

This strengthens the uniform-orbit result. More generally the proof only needs an index \(h\) with all primitive nodes matched including their leading local interpolation coefficients and no full-order multiplicity discrepancy at any \(k\le h\). This version applies, for example, if no full-order discrepancy occurs anywhere and a complete matched layer is available later.

## 1. Normalization and the two phase classes

The case \(8\mid M/d\) is already covered by [the shift argument](dyadic-shifts.md). Otherwise \(M/d=2,4\). We may double all indices and take the positive square root of the radial parameter when \(M/d=4\). This leaves all nodes unchanged. Thus in either case take
\[
 x^{M/2}=y=2^{-A}
\]
for a positive integer \(A\), by the odd-place obstruction. Equations (1) and (2) of the shift argument hold, with (2) holding at all odd samples \(j\). A phase of order \(M/r\), \(r\) a power of two, can occur at layer \(k\) only if \(r\mid k\), by the uniform-orbit proof before using uniformity. This latter divisibility is unaffected by the doubling.

At each such pair \((k,r)\), write \(F_k(a)\) for the multiplicity difference as a function of the phase index \(a\) with \(a/r\) odd. Only two possible values occur, indexed by \(\chi(a/r)=\pm1\), where \(\chi\) is the even quadratic character modulo eight. This follows from evenness and invariance under odd squares. In fact the two values coincide except possibly when \(A\) is odd and \(k/r\equiv2\pmod4\). To see this, the Galois map \(\zeta\mapsto\zeta^u\), \(x\mapsto x\zeta^v\) has \(v\) even since \(y\) is rational. When \(4\mid k/r\), the shift of the divided index is zero modulo eight, giving the conclusion. If \(k/r\) is odd and \(M/r\ge8\), a shift of exact 2-adic valuation one exists in the normalized coordinates. Before any doubling, this is immediate from the definition of the shift subgroup when \(M/d=2\). In the case \(M/d=4\), the original subgroup has a shift congruent to four modulo eight since \(M\ge8\). Extending that automorphism to the field with the positive square root adjoined gives twice the new shift equal to the old shift modulo \(M\), as required. In either case translation by twice the shift on the divided phase indices gives invariance under translation by four, enough by evenness. Orders below eight already have a single class up to negation. Finally when \(A\) is even and \(k/r\equiv2\pmod4\), every shift is divisible by four and the scaled shift vanishes modulo eight. Thus any nonuniform case requires \(A\) odd.

If needed we may assume \(M\) is as large a power of two as desired in the algebraic identities. Replace \(M\) by \(2M\), \(x\) by its positive square root, and lift each old phase to its two square roots with the same multiplicity. For each old factor the product over this fiber is the original factor with \(z\) replaced by \(z^2\), so the product and logarithmic derivative identities still hold. This operation is only used on these identities. No new positive walk is asserted.

## 2. A prime for each of the two phase classes

For odd \(n\) put
\[
 B_\pm(n)=2^n+1\pm2^{(n+1)/2},\qquad
 B_+(n)B_-(n)=2^{2n}+1 .
\]
When \(n\ge7\), each of these two integers has a prime at which two has multiplicative order \(4n\). Here is an elementary proof. For a sign \(s\), let
\[
 C_s(n)=\prod_{e\mid n} B_{s\chi(n/e)}(e)^{\mu(n/e)} .
\]
These two rational numbers are positive integers giving a partition of the prime factors, including multiplicity, of \(\Phi_{4n}(2)\). Indeed, any odd prime occurring in a factor has order \(4f\) for two with \(f\mid n\). At \(e=f\) the prime occurs on a unique sign, say \(s_0\). At an odd multiple \(e=fa\) the sign is \(s_0\chi(a)\). To check this put \(z=2^f\) in the residue field, so \(z^2=-1\). The ratio of signs equals
\[
 \frac{z^a+1}{z+1} z^{-(a-1)/2}=\chi(a),
\]
by the four odd classes modulo eight. The prime therefore occurs in only one of the two products \(C_s\), and their product is \(\Phi_{4n}(2)\) by Möbius inversion.

Writing \(v=2^{(1-e)/2}\), the ratios \(B_\pm(e)/2^e\) are \(1+v^2/2\pm v\). Their product is at least one, so each and its reciprocal are at most \(e^v\), where the exponential has base Euler's number. Since the sum of \(v\) over all positive odd indices is two, this gives
\[
 C_s(n)\ge 2^{\varphi(n)}\exp(-2)>2^{\varphi(n)}/8.
\]
As in the elementary cyclotomic estimate in [the odd-order proof](prime-power.md), the nonprimitive prime factors of \(\Phi_{4n}(2)\) have product at most the largest prime divisor \(P\) of \(n\). The lower bound exceeds \(P\) for \(n\ge7\). For \(P\ge7\) use \(\varphi(n)\ge P-1\), and for \(P=3,5\) use \(\varphi(n)\ge6,8\), respectively. This proves the claim.

In particular, suppose \(T\equiv2\pmod4\) and \(A\) is odd. At a prime of residue order \(2T\) for \(y\), write \(x^T\equiv\zeta^c\) with \(c\) odd. Then
\[
 \chi(c)\equiv\frac{2^{A T/4}+2^{-A T/4}}{\sqrt2}
 =2^{(n-1)/2}+2^{(-n-1)/2},\qquad n=AT/2,                   \tag{3}
\]
using \(\zeta^{M/8}+\zeta^{-M/8}=\sqrt2\) for the standard primitive root. The two primes just proved to exist for \(n\ge7\) give the two different values of \(\chi(c)\), because they divide the two different numerators after subtracting \(+1\) and \(-1\) in (3). Their orders for \(y\) are \(4n/A=2T\).

## 3. Reduction to finite exceptions

Use \(H,L,T\) as in Section 2 of the shift argument. The comparison at residue order \(2T\) works without uniformity except for the very last assertion that an arbitrary primitive phase at \(H=T\) must have nonzero difference. For this assertion, if the full-order differences at \(T\) are not uniform, Section 2 gives both choices of sign \(\chi(c)\), except possibly when \(AT/2\in\{1,3,5\}\). This yields the five pairs
\[
 (A,T)=(1,2),(1,6),(1,10),(3,2),(5,2)
\]
with \(1\le h<T\). These seventeen cases have \(1\le k\le h+T\le19\).

For \(T<h\), the shift proof makes the two endpoint differences equal and supported uniformly at order \(M/2\), so the second prime of residue order \(h+T\) also works without a class restriction. The only other exceptions are thus the missing order six for \(y=1/2\), exactly as in the uniform-orbit proof. If \(h+T=6\) with \(T<h\), the possibilities are \((h,T)=(5,1),(4,2)\). If instead \(T=3\), all the exceptional reductions there still apply, with the following checks about split classes.

When \(T=3\) and \(h>3\), \(h\) must be odd and there are no full-order differences. Choose a prime over three where the reduction of \(x\) is \(\zeta^c\) with \(c\equiv1\pmod4\). The exponent is odd as in the uniform-orbit proof, and complex conjugation fixes \(x\) and negates \(c\), so this choice is possible. This prime gives, on samples \(j\equiv-h\pmod4\), the period-two relation of the uniform-orbit proof. Indeed the two offsets with \(k\equiv2\pmod4\) allow only the uniform order \(M/2\), so supply constants, whereas the two offsets with \(4\mid k\) have arguments divisible by four. Thus no difference below order \(M/4\) is possible and the order \(M/4\) endpoint functions are uniform. On the other samples the latter offsets have arguments of exact 2-adic valuation one. Only one of their indices \(k\), which differ by four, can have \(k/2\equiv2\pmod4\). Its split component must vanish too, by varying the sample over the lifts modulo four and using that \(\chi\) changes sign under translation by four at the divided index. Hence all endpoint functions are uniform in this subcase. The prime at the largest \(k/r>3\), if present, now excludes it as before. When \(T=3,h\le3\) the bounds \(r\le4,k/r\le3\) already follow from the index ranges and divisibility. This leaves precisely the ten small systems enumerated in the uniform-orbit proof, now allowing split classes as additional unknowns.

## 4. Exact checks of the twenty-seven systems

The [replay](split_orders.py) with [its rational elimination routines](small_orders.py) gives full rank for all 27 systems. Here are all the rows it uses. A column is \((k,r,c)\), with \(c=0\) for a uniform difference and \(c=\pm1\) separately for the two possible phase classes when \(k/r\equiv2\pmod4\). It takes every power of two \(r\mid k\), with \(h<k\le T\) for \(r=1\) and \(|k-h|\le T\) for \(r>1\), subject to the bounds in Section 3 for the final ten systems. The unknown is the actual multiplicity difference on that class.

The unnormalized factor contributed by this column is, with \(m=M/r\) and \(a=Ak/r\),
\[
 1+2^{-a}z^{m/2}\quad(c=0),\qquad
 1-c 2^{(1-a/2)/2}z^{m/8}+2^{-a/2}z^{m/4}\quad(c=\pm1).
\]
This follows by multiplying over the primitive phase indices, grouped modulo eight in the split case. The first row uses its logarithmic derivative at one divided by \(M/2\). The valuation at two gives another row with entries
\[
 \frac{A\min(k,h)+\mathbf1_{k=h}}{r(1+\mathbf1_{c\ne0})}.
\]
In fact each node on the left has valuation \(-2Ak/M\) in the factor \(1-\zeta^b x^k\). On the right each has valuation \(-2A\max(k-h,0)/M\) unless \(k=h\), when the phase is primitive of order \(M\) and its difference from one has valuation \(2/M\).

For a prime \(q\) of odd residue order for \(y\), take a row averaged over all odd samples. No left factor contributes since its positive power of \(y\) would have to equal minus one in the residue field. A right factor can contribute only at \(r=1\) by the same reasoning for its relative phase. At \(r=1\) the product of a fixed factor over all odd samples is \(1-y^{k-h}\). Consequently the row entries there are \(2v_q(2^{A(k-h)}-1)\) for uniform columns and half that in split columns. The script uses the prime divisors of \(2^{Ai}-1\) for positive odd \(i\le T\).

Finally, for every even \(n\) from two to \(2T\), the script factors \(2^{An}-1\) and retains primes \(q\) of exact order \(n\) for \(y\). At a prime above \(q\), \(x^{n/2}\equiv\zeta^u\) for some odd \(u\). The left contribution at layer \(k\) vanishes unless \(n/2\mid k\), in which case the only possible phase index is \(-u(2k/n)\), of factor valuation \(v_q(2^{2Ak}-1)\). This follows by taking the product over all \(M\) phases, since all the others give units. On the right use \(k-h\) in place of \(k\) and add the sample \(j\) to the phase index. Zero offsets contribute zero. Subtract the right entry from the left, testing membership in the indicated phase class each time.

Only \(\chi(u)\) matters for this matrix since relabeling all sample indices by a unit of character one makes no change to class membership. At \(n\equiv4\pmod8\), (3) determines the character with \(T=n/2\). In the other cases either sign is available, so the script may take \(u=1\). To verify this, work after the harmless phase lifting in Section 1 with \(M\ge16\). Every Galois shift \(v\) is even, and \(v\equiv2\pmod4\) exactly when the accompanying unit \(w\), acting on \(\zeta\), has \(\chi(w)=-1\). This follows by applying the automorphism to \(x^{M/4}=2^{-A/2}\) for odd \(A\). At the corresponding conjugate prime the new index is \((u+vn/2)w^{-1}\) modulo \(M\). If \(8\mid n\), take \(\chi(w)=-1\) to reverse the character. If \(n\equiv2\pmod4\), use an automorphism fixing \(\zeta\) with \(v\equiv4\pmod8\). Such an automorphism exists, since otherwise \(x^{M/8}=2^{-A/4}\) would lie in an abelian cyclotomic field. This is impossible since it generates \(\mathbb Q(2^{1/4})\), which is not normal. Thus the character again reverses. All the indicated rows are therefore necessary, and the ten plus seventeen full-rank computations complete the proof.
