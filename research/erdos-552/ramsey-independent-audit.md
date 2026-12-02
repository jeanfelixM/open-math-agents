# Independent check of two finite cycle–star Ramsey numbers

The official problem desk credits an earlier infinite family due to mkieffer1107 covering both finite values. The checks below independently reproduce these instances. [Prior proof](https://github.com/mkieffer1107/open-math-agents/blob/9604f6e89cd3f7277433825746f5d7963c70e3a6/certificates/Erdos552/CyclotomicDefectTwo.md)

The argument checks out for both $R(C_4,K_{1,963})=995$ and $R(C_4,K_{1,16131})=16259$. In each case put $q=32$ or $128$, $N=q(q-1)+3$ and $n=N-q$. The result concerns two finite parameters of Erdős #552. Its $100 offer concerns unbounded deficits on an infinite sequence of parameters. [Erdős #552](https://www.erdosproblems.com/552)

**Upper bound.** A counterexample on $N$ vertices is $C_4$-free with minimum degree $q$ or larger. Starting at a vertex of degree $\Delta$, its neighbors give at least $\Delta(q-1)$ distinct endpoints of nonbacktracking two-edge walks. Any shared endpoint would make a four-cycle. Thus $\Delta\ge q+1$ would give $N\ge1+(q+1)(q-1)=q^2$. Both our values have $N<q^2$, so the graph is $q$-regular.

For its adjacency matrix $A$, let $F=J+(q-1)I-A^2$. The diagonal vanishes, every off-diagonal entry is zero or one and every row sum is two. Thus $F$ is the adjacency matrix of a disjoint union of simple cycles. On the rational space $\mathbf1^\perp$, if $A$ has eigenvalue $\lambda$, then $F$ has eigenvalue $\mu=q-1-\lambda^2$ on the same vector. Hence $\mu=\zeta+\zeta^{-1}$ for a root of unity of order $1\le s\le N$.

Let $K=\mathbb Q(\mu)$. The norm of $q-1-\mu$ equals $\psi_s(q-1)$ where $\psi_s$ is the minimal polynomial of $\mu$. It is a positive integer. If $q-1-\mu$ were a square in $K$, its norm would be a rational square and hence an integer square. For every $s$ below, independent integer arithmetic excludes this. Consequently $K(\lambda)/K$ has degree two and has the automorphism $\lambda\mapsto-\lambda$. As the characteristic polynomial of $A$ on $\mathbf1^\perp$ has rational coefficients, each such pair has the same algebraic multiplicity. This applies also to the rational $\mu$ and does not require the eigenspaces of individual cycle blocks to be invariant under $A$. The trace on $\mathbf1^\perp$ vanishes. The action on $\mathbf1$ contributes $q$, contradicting the zero diagonal of $A$.

**Independent exact integer scan.** Put $x=q-1$ and $U_0=0,U_1=1,U_{j+2}=xU_{j+1}-U_j$. For $s=2a$ the product of $\psi_d(x)$ over $d\mid s,d\ge3$ is $U_a$. For $s=2a+1$ it is $U_a+U_{a+1}$. These identities follow by pairing inverse roots of unity and removing $\pm1$ from the roots of $z^s=1$, or by using $x=z+z^{-1}$. The following check was run independently of both supplied scripts. For $q=32$ the 993 primitive values for $3\le s\le995$ contained zero squares. For $q=128$ the 16,257 primitive values for $3\le s\le16259$ likewise contained zero squares. Orders one and two gave $(29,33)$ and $(125,129)$, respectively, and their square tests were all negative.

```python
from math import isqrt

for q in (32, 128):
    x = q - 1
    N = q*(q-1) + 3
    U = [0, 1]
    for j in range(2, N//2 + 2):
        U.append(x*U[-1] - U[-2])
    G = [0, 0, 0] + [
        U[s//2] + (U[s//2+1] if s%2 else 0) for s in range(3, N+1)
    ]
    for s in range(3, N+1):
        for m in range(2*s, N+1, s):
            G[m], remainder = divmod(G[m], G[s])
            assert remainder == 0
    assert all(isqrt(w)**2 != w for w in [x-2, x+2] + G[3:])
```

**Lower bound.** In $\mathrm{PG}(2,q)$ take the simple dot-product orthogonality graph. Any two points have at most one common neighbor because their distinct polar lines have a unique intersection. In even characteristic the absolute points satisfy $x+y+z=0$, so their polars contain $P=[1:1:1]$. Use the two lines $x=y$ and $x=z$ through $P$. They contain $2q+1$ points altogether. Delete $2q-1$ of these, including both poles $[1:1:0]$ and $[1:0:1]$. Every retained vertex has a polar distinct from the chosen lines. A nonabsolute vertex has original degree $q+1$ and loses at most two neighbors. For an absolute vertex the two possible intersections coincide at $P$, so it loses at most one of its original $q$ neighbors. Of the original $q^2+q+1$ vertices, $N-1=q^2-q+2$ remain. Their red minimum degree is at least $q-1$, making the blue maximum at most $n-1$.

**Prior work.** Zhang–Chen–Cheng give an exact result for $(q-1)^2+t$ with even prime power $q$ and $t=1,0,-2$. Our parameters have $t=2$. Counting spokes matters when comparing Wu–Sun–Zhang–Radziszowski's wheel result: their $W_{m+1}$ has $m$ spokes. With $p=q-1$ prime the target is $p^2+2$ leaves, whereas their $W_{p^2+2}$ has $p^2+1$ spokes. Boza's recent upper bound addresses $m^2+3$ under a congruence condition. A prior public $n=51$ proof uses the same spectral norm obstruction at degree eight. Its published README, proof, and pull-request titles yielded no prior claim for the two parameters here. The search did not establish publication priority. [Zhang–Chen–Cheng](https://research.polyu.edu.hk/en/publications/some-values-of-ramsey-numbers-for-csub4subversus-stars/) · [Wu et al.](https://www.cs.rit.edu/~spr/PUBL/cws14.pdf) · [Boza](https://arxiv.org/abs/2409.12770) · [Prior spectral application](https://github.com/zach7036/c4-star-ramsey/blob/main/R_C4_K1_51.md)
