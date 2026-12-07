# Joint generating functions and Poisson limits for chord widths in Dyck words

Number the signs of a Dyck word starting at 1. Its arch from opening position \(i\) to closing position \(j\) has width \((j-i+1)/2\). Write \(N_s\) for the number of arches of width \(s\), and \(C_r=\binom{2r}{r}/(r+1)\). The source problem asks for a generating function involving these widths. The results below give one for any finite set of widths, then describe exactly how growing widths can remain dependent. [Original question](https://mathoverflow.net/questions/417221/width-of-the-peaks-in-a-dycks-path) · [Left to Solve record](https://lefttosolve.com/p/mo-417221)

## Exact enumeration

For a finite set \(S\subset\mathbb N_{>0}\), let
\[
 F(z)=\sum_w z^{|w|/2}\prod_{s\in S}(1+x_s)^{N_s(w)},\quad C(z)=\sum_{j\ge0} C_j z^j.
\]
A factor \(x_s\) selects an individual arch of width \(s\). The generating function satisfies
\[
 B(z)=\sum_{s\in S}x_s z^s[t^{s-1}] F(t),\qquad
 F(z)=\frac1{1-B(z)} C\!\left(\frac z{(1-B(z))^2}\right).
 \tag{1}
\]
Indeed a word is an ordered sequence of primitive blocks \(UvD\). The contribution of a single block with arbitrary selections in \(v\) is \(zF+B\), where \(B\) adds the option of selecting its outer arch. Thus \(F=1/(1-zF-B)\). The root of the resulting quadratic with constant term one gives (1). In increasing order of \(s\), the coefficient at \(z^s\) in the polynomial \(B\) uses only previously computed terms. Equation (1) consequently gives an algebraic series with a finite calculation for every fixed \(S\).

The second expression in (1) also follows by deleting the outermost selected arches. A residual word of semilength \(l\) has \(2l+1\) gaps. Each gap takes an ordered list of selected outer blocks with arbitrary marks in their interiors. This gives \(C_l z^l/(1-B)^{2l+1}\). Accidental unselected arches of the same widths are allowed, as required by the factors \((1+x_s)^{N_s}\).

Suppose \(\max S\le2\min S\). In the interior of a selected block, two disjoint selected children would require at least \(2\min S\) pairs. The interior has at most \(\max S-1\) pairs. Each selected block, together with all its selected descendants, therefore constitutes an inclusion chain. For \(s_1<\dots<s_j\) in \(S\), its contribution to \(B\) is
\[
 z^{s_j} x_{s_1}\cdots x_{s_j} C_{s_1-1}
 \prod_{i=1}^{j-1}(2d_i-1)C_{d_i-1},\qquad d_i=s_{i+1}-s_i. \tag{2}
\]
Delete the previously constructed child of width \(s_i\) from the interior of its parent of width \(s_{i+1}\). The remaining word has semilength \(d_i-1\) and \(2d_i-1\) places to reinsert the child. Thus every factor of (2) counts a reversible choice. Sum over all nonempty subsets to obtain \(B\). For \(S=\{m,m+d\}\) with \(1\le d\le m\), this reads
\[
 B=C_{m-1}xz^m+C_{m+d-1}yz^{m+d}
   +(2d-1)C_{d-1}C_{m-1}xy z^{m+d}. \tag{3}
\]
The last term has the semilength of the outer arch, since it includes its selected child.

## Joint critical law

Choose the word uniformly among the \(C_n\) words of semilength \(n\). Fix a finite number of distinct widths \(s_{1,n}<\cdots<s_{p,n}\), with \(s_{i,n}/n^{2/3}\to a_i\in(0,\infty)\). Assume each adjacent difference eventually equals a fixed positive integer or tends to infinity. Partition consecutive indices at the diverging gaps into groups \(H\). Within a group all \(a_i\) coincide, say with value \(a_H\), and every difference \(s_{j,n}-s_{i,n}\) eventually equals a constant written \(d_{ij}\). For a nonempty ordered subset \(J=\{i_1<\cdots<i_q\}\subset H\), set
\[
 \lambda_H=\frac1{2\sqrt\pi a_H^{3/2}},\quad
 u_d=\frac{(2d-1)C_{d-1}}{4^d}=\frac{1}{2\,4^d}\binom{2d}{d},\quad
 w_J=\lambda_H \prod_{b=1}^{q-1}u_{d_{i_b i_{b+1}}}.
\]
Set \(w_J=0\) if \(J\) meets multiple groups. Then the counts \(N_{s_{i,n}}\) converge jointly to a vector \(Y\) whose probability generating function, written in binomial coordinates, is
\[
 \mathbb E\prod_{i=1}^p(1+x_i)^{Y_i}
 =\exp\!\left(\sum_{J\ne\varnothing} w_J \prod_{i\in J}x_i\right). \tag{4}
\]
In particular different groups have independent limits. For \(m\sim a n^{2/3}\) and fixed \(d\ge1\), the pair \((N_m,N_{m+d})\) converges to \((A+D,E+D)\), where \(A,E,D\) are independent Poisson variables of means \(\lambda-\nu,\lambda-\nu,\nu\), respectively, with \(\nu=\lambda u_d\) and \(\lambda=(2\sqrt\pi a^{3/2})^{-1}\). For adjacent widths the limiting correlation is \(1/4\).

**Normalized weight of a selected block.** Fix a monomial in the selection variables. There are finitely many ordered rooted trees of selected arches with those marks (including repeated marks of one width on different arches). Each vertex is a selected arch, whose children are its maximal proper selected subarches in left-to-right order. For a tree \(T\) whose root has width \(s\), let \(W_n(T)\) be \(4^{-s}\) times its number of primitive selected blocks. If the root has \(k\) children with widths \(t_j\), set \(l=s-1-\sum_j t_j\). If \(l<0\) the weight is zero. Otherwise deleting these children from the root interior gives
\[
 W_n(T)=\tfrac14 C_l4^{-l}\binom{2l+k}{k}\prod_j W_n(T_j). \tag{5}
\]
The binomial counts weakly increasing lists of \(k\) gap positions among the \(2l+1\) possible gaps. The order and types of the children are already specified.

For a leaf of width \(s_{i,n}\), Stirling's formula gives \(2nW_n(T)=2n4^{-s_{i,n}}C_{s_{i,n}-1}\to(2\sqrt\pi a_i^{3/2})^{-1}\). For one child the multiplier in (5) equals \(u_{s-t_1}\), bounded by one and tending to zero when \(s-t_1\to\infty\). For \(k\ge2\), induction from \(W_n(T_j)=O(n^{-1})\) gives
\[
 W_n(T)=O_k((l+1)^{k-3/2}n^{-k})=O_T(n^{-1-k/3}),
\]
since \(l=O(n^{2/3})\). This proves the induction bound and gives \(2nW_n(T)\to0\) for trees containing a branch or a diverging gap. For a chain within one group the widths must strictly increase from leaf to root. Its limiting normalized value \(2nW_n(T)\) is the corresponding \(w_J\).

**Reconstruction and moments.** For an ordered list of \(r\) maximal selected trees let \(M\) be the sum of their root widths. Reinsert them into the gaps of the unselected skeleton. The list's contribution to its monomial after dividing by \(C_n\) is
\[
 \frac{C_{n-M}4^M}{C_n}\binom{2(n-M)+r}{r}\prod_{j=1}^r W_n(T_j).
\]
For any fixed monomial the list lengths are bounded, \(M=O(n^{2/3})=o(n)\), and the ratio preceding the binomial tends to one by Catalan asymptotics. Consequently each list has limiting weight \(\prod_j \lim(2nW_n(T_j))/r!\). Summing over the finitely many lists and then grouping by monomial proves coefficientwise convergence of the binomial moments to the expansion in (4).

**Existence and uniqueness of the limiting law.** Inside each group identify the indices with their fixed integer offsets. A renewal process on the positive integers with interarrival probabilities \(f_d=C_d/4^d\) for \(d\ge1\) has renewal probabilities \(u_d\). Indeed \(\sum f_d z^d=C(z/4)-1\), which equals one at \(z=1\), and the renewal series is
\[
 (1-\textstyle\sum f_dz^d)^{-1}=\tfrac12\bigl(1+(1-z)^{-1/2}\bigr)=1+\sum_{d\ge1}u_dz^d.
\]
For each nonempty subset \(A\) of offsets in a group, choose one \(a\in A\) and let \(R_a\) be the union of \(a\) and independent leftward and rightward renewal processes starting there. Assign the nonnegative weight \(v_A=\lambda_H\Pr(R_a\cap H=A)\), regarding \(H\) here as its set of offsets. For \(J\ni a\), the probability that all of \(J\) occur in \(R_a\) equals \(w_J/\lambda_H\), by the renewal property across consecutive prescribed hits on both sides. Inclusion–exclusion gives \(v_A=\sum_{J\supseteq A}(-1)^{|J|-|A|}w_J\), where the sum runs within the group. In particular this weight is independent of the anchor \(a\) and \(\sum_{A\supseteq J}v_A=w_J\). Take independent Poisson variables of means \(v_A\) over all nonempty subsets of all groups. Add each variable to every coordinate of its subset. The resulting vector has (4), and finite exponential moments of every order. Thus its moments determine its law. Bounded first moments give tightness of the original count vectors. Bounded higher moments from coefficient convergence give uniform integrability of each fixed monomial along subsequences (use one higher moment of the sum of the coordinates). Every subsequential limit has all the moments just computed and hence the specified law.

## Spatial refinement

Place each closing of width \(s_{i,n}\) at its step index divided by \(2n\). In the preceding construction replace each independent Poisson variable of mean \(v_A\) by a homogeneous Poisson point process on \([0,1]\) of intensity \(v_A\). Add every point of this process at the **same position** in all coordinates indexed by \(A\). The resulting vector of point measures is the joint distributional limit of the width-specific closing positions. In particular a single critical width has homogeneous Poisson closing positions; two neighboring widths can produce a common limiting position.

To see this, fix a partition of \([0,1]\) into finitely many intervals \(I_b\), assigning boundary points to either neighbor. In the reconstruction for a fixed ordered list of \(r\) maximal selected trees, the \(r\) skeleton gap positions are a uniform weakly increasing list. For \(l=n-M\) there are \(\binom{2l+r}{r}\) lists. Those with coincident gaps account for \(O_r(1/l)\) of all lists, by comparing with the \(\binom{2l+1}{r}\) strictly increasing lists. Thus the rescaled gap positions converge to the order statistics of \(r\) independent uniform points. This follows, for example, by choosing \(r\) independent uniform grid points, whose probability of a collision tends to zero, and sorting. In the expanded word, the scaled closing positions of all selected nodes in one tree differ from the scaled skeleton gap by \(O(M/n)\), uniformly for the fixed monomial. The limiting uniform points hit partition endpoints with probability zero. Therefore all marks in one surviving chain receive the interval color of its common limiting gap.

More explicitly, give the variable \(x_{i,b}\) to width \(i\) in interval \(I_b\), and write \(b(t)\) for the interval index containing \(t\). At degree \(r\) in the number of outer trees, summing over the ordered lists of surviving chains integrates
\[
 \prod_{j=1}^r K(t_j)\quad\text{on }0<t_1<\cdots<t_r<1,
 \qquad K(t)=\sum_{J\ne\varnothing}w_J\prod_{i\in J}x_{i,b(t)}.
\]
The density \(r!\) of the order statistics cancels the reconstruction factor \(1/r!\). Symmetry of the displayed integrand gives \((\int K(t)\,dt)^r/r!\). Summing coefficientwise yields \(\exp(\sum_b |I_b|\sum_J w_J\prod_{i\in J}x_{i,b})\), the marked moment series for the Poisson point-process construction. The moment argument used for (4) applies to these interval counts. Finally the expectations of the total numbers of marks are bounded. Uniform approximation of any continuous test function by interval step functions then gives convergence of its integrals jointly in distribution; on compact \([0,1]\) bounded mean mass gives tightness. This proves weak convergence of the random point measures.

## Prior work and checks

Kroes and Spiro, *Random graphs induced by Catalan pairs*, Lemma 3.2, count noncrossing matchings conditional on any admissible set of prescribed arches by multiplying Catalan counts over the faces. In particular their lemma gives the count for a single prescribed arch. Cai and Devroye, *A study of large fringe and non-fringe subtrees in conditional Galton–Watson trees*, Theorem 1.4(ii), already gives the Poisson marginal at one critical width: under the contour bijection, the arch subtends a fringe subtree of that many vertices in the uniform plane tree with \(n+1\) vertices. This tree is the geometric-\((1/2)\) Galton–Watson tree conditioned on size: the product of the offspring probabilities is constant at fixed size because the outdegrees sum to \(n\). The unconditioned mass of size \(s\) is \(2 C_{s-1}/4^s\). The offspring law is critical, with positive finite variance and span one. These comparisons locate the marginal in the literature; (1)–(5) give a direct proof of the joint assertions. No priority claim is made for the formulas. [Kroes and Spiro](https://arxiv.org/abs/1902.08876) · [Cai and Devroye, final journal version](https://alea.math.cnrs.fr/articles/v14/14-29.pdf)

The two-size covariance also follows by specializing Janson, *Asymptotic normality of fringe subtrees and additive functionals in conditioned Galton–Watson trees*, Lemma 6.1 and equation (6.33). To see the connection, let \(S_j\) be the sum of \(j\) independent geometric offspring numbers, \(q_j=2C_{j-1}/4^j\), and let \(N=n+1\) denote the size of the whole tree. For \(k=m+d\) with fixed \(d\ge1\), the nested term in that equation equals \(Nq_m\Pr(S_d=d)\Pr(S_{N-k}=N-k)/\Pr(S_N=N-1)\), since \(\Pr(S_k=k-1)=kq_k\). The probability ratio tends to one by the central binomial estimate. The negative term of order \(Nq_kq_m(k+m)\) tends to zero, and the remaining difference of ratios tends to zero with prefactor \(O(N^2q_kq_m)=O(1)\). This gives \(\lambda\Pr(S_d=d)=\lambda\binom{2d}{d}/(2\cdot4^d)\). In particular the covariance for adjacent sizes already follows from that earlier general formula. [Janson, arXiv:1312.1211, p. 32](https://arxiv.org/pdf/1312.1211#page=32)

Other related results include the growing-size fringe-count estimates of Berzunza Ojeda, Holmgren and Janson, and the Poisson approximation of Kortchemski and Vetter, Theorem 1.1. The latter requires a pair non-clustering assumption for the marked count; simply marking both adjacent sizes retains the nested term computed above. These references provide context for the cluster calculation. [Berzunza Ojeda, Holmgren and Janson](https://arxiv.org/abs/2604.06012) · [Kortchemski and Vetter, §1.1](https://arxiv.org/html/2607.22291v1)

Run `python3 -B check_widths.py` here. Nine width sets were tested against independent stack matching of every Dyck word of semilength 0 through 10. The program compared all 99 resulting polynomials, comprising 1,407 nonzero coefficients; the enumeration used 23,714 distinct words. The check includes width sets where two incomparable children can occur and where nesting is forced to be a chain. The limiting statements use the proof above.
