# Exact formula for the last $P$ positions of a simple random-walk bridge

Let $S$ be the simple symmetric walk from zero, conditioned on $S_T=X>0$, with $X\le T$ and $T-X$ even. For $0\le P\le T$, count the positive positions among $S_{T-P},\ldots,S_{T-1}$, excluding the observed endpoint. Denote this count by $N$. The formula below gives $\Pr(N=Q\mid S_T=X)$ by extracting one coefficient from explicit algebraic functions. This answers I Rom's question with the endpoint convention of the existing Lean statement. [MathOverflow question](https://mathoverflow.net/questions/163514/1d-random-walk-probability-of-previous-n-positions) · [Left to Solve record and audit](https://lefttosolve.com/p/mo-163514)

Let $B_n(a)=\binom n{(n+a)/2}$, interpreted as zero for an inadmissible lower index. Introduce the ordinary generating functions

$$
D(z)=\frac{1-\sqrt{1-4z^2}}{2z},\qquad
L(z,u)=\frac{1}{1-zD(z)-zD(zu)}.
$$

Here $D(0)=0$, and the square root has constant term one. For each integer $y$ put $H_y=D(zu)^y$ for $y>0$, $H_0=1$, and $H_y=D(z)^{-y}$ for $y<0$. Then

$$
\boxed{\displaystyle
\Pr(N=Q\mid S_T=X)=
\frac{1}{B_T(X)}
\sum_{y=-(T-P)}^{T-P} B_{T-P}(y)
\left[
\mathbf1_{\{y>0,\ Q=P\}}\{B_P(y-X)-B_P(y+X)\}
+[z^Pu^Q]\,\frac{D(zu)^X}{u}\,L(z,u)\,H_y
\right].}
$$

Since $X>0$, the numerator $D(zu)^X$ is divisible by $u$. All coefficient calculations are finite. For example, for $T=8,P=5,X=2$, the probabilities for $Q=0,\ldots,5$ are $(0,7,6,9,10,24)/56$.

**Proof.** Each of the $B_T(X)$ paths to $X$ has the same conditional probability. The free prefix ending at $y=S_{T-P}$ has $B_{T-P}(y)$ choices. Reverse the remaining $P$ steps. Their successive arrival positions are exactly $S_{T-1},\ldots,S_{T-P}$. Weight every step by $z$, with an extra $u$ on arrival at a strictly positive site.

The series for first passage across one level is $D$. A path that first reaches $1$ either takes one up step or starts with a down step followed by consecutive first passages from $-1$ to $0$ and from $0$ to $1$. This gives $D=z+zD^2$. Consecutive first passages across $r$ levels therefore have series $D^r$.

If the reversed path from $X$ avoids zero, it ends at $y>0$ and every arrival is positive. Reflection up to the first zero bijects the excluded paths from $X$ to $y$ with all paths from $-X$ to $y$. This yields the binomial difference in the formula.

Otherwise split at the first zero. On that first-passage segment all arrivals except the last are positive, giving $D(zu)^X/u$. Each subsequent completed excursion from zero has generating function $zD(z)$ on the negative side or $zD(zu)$ on the positive side. Indeed, a positive excursion of length $2j$ has $2j-1$ strictly positive arrivals. Concatenating an arbitrary sequence of completed excursions gives $L$. The remaining segment runs from zero to $y$ with no return. If $y>0$, reversing the order of its increments bijects it with a first passage from zero to $y$, since every noninitial position of the original segment is strictly positive. All of its arrivals carry a factor $u$, so its series is $D(zu)^y$. Sign reversal gives the $y<0$ case with no marks, and $y=0$ forces the empty segment. This proves the claimed coefficient. The argument includes $P=0$ and $P=T$.

**Verification.** Direct enumeration of all $2^T$ sign strings for each $1\le T\le12$ agreed with the independent expansion of the formula in all 2,149 reachable $(T,P,X,Q)$ cells, including zero-probability outcomes. This was an arithmetic cross-check of the proof. The result above has not been checked by Lean.

**Prior work.** Cammarota and Lachal’s general occupation kernel starts from a specified state and permits a specified set of endpoints. On the reversed segment, shift the walk down by one, start at $X-1$, and take the terminal set $\{y-1\}$. This makes membership in the nonnegative half-line count exactly the strictly positive arrivals here. Their Theorem 3.1 applies to that kernel. The formula above evaluates this specialization by first passages and sums over the free prefix. [Cammarota and Lachal, §2.2 and Theorem 3.1](https://arxiv.org/pdf/1503.08632#page=7)
