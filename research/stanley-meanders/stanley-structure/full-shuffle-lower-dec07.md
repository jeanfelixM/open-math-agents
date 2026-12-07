# A logarithmic factor in the mixing lower bound for the full permutation

Let $W_i$ be independent uniform noncrossing perfect matchings on the cyclically ordered vertices $0,\ldots,2n-1$, regarded as permutations. Let $\Pi_t=W_t\cdots W_1$ and let $U_t$ be uniform on its attainable group coset at time parity $t\bmod 2$. The group and cosets are described in the linked proof. Define the positive constant
$$
 b_1=\frac1{4\sqrt\pi}\int_0^1\frac{1-\cos(2\pi x)}{[x(1-x)]^{3/2}}\,dx .
$$
For each $0<c<1/(4b_1)$, at $t=\lfloor c\sqrt n\log n\rfloor$,
$$
 \|\mathcal L(\Pi_t)-U_t\|_{\rm TV}\longrightarrow 1.
$$
This strengthens the single-card obstruction for Stanley's independent random-product question. The one-card mixing time at fixed accuracy is of order $\sqrt n$. The exact full-permutation mixing time remains open here. The proof uses Wilson's eigenfunction method and bounds its one-step fluctuation by the height of the Catalan matching. [Source question](https://mathoverflow.net/questions/479341/some-questions-related-to-meanders) · [Attainable cosets](../matching-walk.md) · [Single-card Fourier estimate](card-mixing-dec07.md) · [Wilson's eigenfunction method](https://arxiv.org/abs/math/0102193)

## A bound uniform over starting permutations

Set $N=2n$, $\omega=2\pi/N$, and $\Phi(\pi)=\sum_{a=0}^{N-1}\cos(\omega(\pi(a)-a))$. A fresh matching is rotation invariant. For a fixed position its displacement modulo $N$ has real Fourier coefficient
$$
 r_n=\sum_{j=0}^{n-1}\frac{C_j C_{n-1-j}}{C_n}\cos(\omega(2j+1)).
$$
The chord separates two free Catalan matchings, giving the weights, and reflection cancels the sine terms. Thus $\mathbb E[\Phi(W\pi)\mid\pi]=r_n\Phi(\pi)$ even though different cards use the same matching. The single-card estimate gives $1-r_n=b_1/\sqrt n+o(n^{-1/2})$.

For a matching $W$, write every chord as $(i,j)$ with $i<j$. Opening at $i$ and closing at $j$ gives a Dyck path, uniformly chosen when $W$ is uniform. At a cut between consecutive vertices the height counts its open chords. Consequently, writing $H$ for the largest height,
$$
 |\Phi(W\pi)-\Phi(\pi)|\le\omega\sum_{b=0}^{N-1}|W(b)-b|
 =2\omega\sum_{(i,j)}(j-i)\le 4\pi H .
$$
The first bound uses the Lipschitz constant of cosine and the fact that $\pi$ is a bijection. This holds for every $\pi$ without independence among the chords.

Here $\mathbb E H^2=O(n)$. To see this, choose a uniform simple-walk bridge of length $N+1=2n+1$ ending at $-1$. There is exactly one cyclic starting position from which the increments have nonnegative partial sums until the final step. Indeed, start immediately after the first global minimum of the partial sums, taking the end of the word as the same cut as its beginning. Before a wrap the path stays above that minimum, and after wrapping, earlier partial sums exceed the minimum by at least 1. Conversely those two conditions force the first minimum. Each orbit of cyclic rotations has size $2n+1$ because a repetition count must divide the total increment $-1$. The rotated path with its final step deleted is therefore a uniform Dyck path. Its maximum is at most the range of the original bridge, since partial sums after wrapping acquire the offset $-1$.

For integers $h\ge1$, reflection after first hitting $h$ yields the conditional upper-tail probability
$$
 \mathbb P(\max S\ge h\mid S_{2n+1}=-1)
 =\binom{2n+1}{n-h}/\binom{2n+1}{n}.
$$
Reflection after first hitting $-h$ gives the same formula with $h$ replaced by $h-1$. For $s\le n$, the binomial ratio is $\prod_{i=0}^{s-1}(n-i)/(n+2+i)\le\exp(-s(s+1)/(2n+1))$, by $1-u\le e^{-u}$, and it is zero for $s>n$. Summing these bounds shows that both squared extrema have expectation $O(n)$, hence so does the squared range. It follows that $\mathbb E[(\Phi(W\pi)-\Phi(\pi))^2\mid\pi]\le Cn$ uniformly.

## Separation in total variation

From the identity, $\mathbb E\Phi(\Pi_t)=2n r_n^t$. The conditional variance is at most the preceding conditional second moment around $\Phi(\pi)$. Total variance gives $V_{t+1}\le r_n^2 V_t+Cn$, hence $V_t\le Cn/(1-r_n^2)=O(n^{3/2})$. The same bound holds under either uniform coset law. In fact one fresh matching sends either uniform law to the other, so iterating the same two variance inequalities gives this bound on both. Both uniform means are zero, since an individual image is uniform on the allowed parity class and the corresponding $n$ roots of unity sum to zero for $n\ge2$.

At the stated times, $2n r_n^t=2 n^{1-c b_1+o(1)}$. If $c b_1<1/4$, the square of this mean dominates both variances. Chebyshev's inequality applied to the event that $\Phi$ exceeds half its time-$t$ mean shows that its probability tends to one under $\Pi_t$ and to zero under $U_t$. This proves the theorem.
