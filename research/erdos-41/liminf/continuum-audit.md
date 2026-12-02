# Independent checks of the continuous signed-convolution model

The [construction](../continuum/signed-convolution.md) gives a fixed nonnegative singular measure with the claimed growth and bounded positive and signed triple convolutions. I checked its conditional independence, Fourier exponents, uniform summation over shells, and the separation constants. The following second-moment calculation checks the natural Fourier exponent by a different argument.

Let \(M=1000,\ m=200,\ s=\log_M m\), and let \(\rho\) be the smooth noise density. Sample two independent rays in the same random environment. The probability that their first different digit is at level \(r\) is \((1-m^{-1})m^{-(r-1)}\). At the split, the two distinct child noises are independent of each other and of the subsequent subtrees. Their difference contributes the factor \(|\widehat\rho(tM^{-r})|^2\) in the averaged characteristic function. All other factors have modulus at most one. Hence

\[
\mathbb E|\widehat\sigma(t)|^2
\le (1-m^{-1})\sum_{r\ge1}m^{-(r-1)}|\widehat\rho(tM^{-r})|^2
\ll (1+|t|)^{-s}.
\]

Split at \(r=\lfloor\log_M|t|\rfloor\) and use rapid Fourier decay before the split. This checks the exponent in mean square. For an almost sure estimate valid at all frequencies, the manuscript conditions successively on the tree levels. Given the prefix noises, the child fluctuations are independent **after each child's own mean is subtracted**, even for siblings. Each has modulus at most \(2m^{-r}|\Phi(t/M^r)|\). Conditioning, applying Hoeffding separately to the real and imaginary parts, and summing the failure probabilities on the indicated meshes works. The constants for finitely many failures are finite, as a vanishing \(\Phi\) annihilates the corresponding increment. The mesh spacing gives an interpolation error \(O(M^{-r})\). The strict exponent margin \(200^4>1000^3\) absorbs the square-root logarithm and yields the required \(3/8\).

For \(k\ge j\ge l\), the Fourier integral after removing the two largest-scale decay factors is proportional to \(\int_0^\infty \xi^{-3/4}(1+M^l\xi)^{-3/8}\,d\xi\). Both endpoints are integrable. Scaling gives precisely \(M^{-[(k-l)+(j-l)]/24}\) after including the three shell masses. The support bound keeps an output \(t\ne0\) in at most \(k-l+2\) summands with the same two shell-index gaps. Since each compact shell convolution has a continuous nonnegative density, support disjointness at zero and the summable uniform bound justify summation by Tonelli on every Borel set. Multiplying the measure by one sufficiently small positive constant enforces both numerical capacities.

The perturbation difference is at most \(2/25\), and the suffix difference at most \(1/5\). A digit disagreement of magnitude at least one therefore leaves at least \(18/25\) in the units of its position. The upper bound is \(199+2/25+1/5<200\). Relative to a lower shell of magnitude \(L\), such a top-pair difference is at most \(L/5\) or at least \(18L/25\). Neither range can come within \(L/10\) of a magnitude in \([2L/5,3L/5]\). The signed separation thus handles opposite top-shell signs as well as exact cancellation, matching signs, one strictly largest shell, and three equal shell indices. [Lean arithmetic certificate](TwoScaleSeparation.lean)

The Fourier and probabilistic arguments are mathematical proofs in prose. The Lean file covers the real-variable and integer-exponent separation inequalities, conditional on the tree's magnitude bounds. The model settles the stated continuous relaxation; constructing an integer \(B_3\) set with positive normalized lower density remains open.
