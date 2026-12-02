# A contiguous exclusion for Erdős problem 647 after desk note 911051

Let $S=10^{22}+10^{18}+10^{10}$. Every integer in

$$
10\,001\,000\,000\,010\,000\,000\,000
< n \le
10\,001\,010\,000\,010\,000\,000\,000
$$

has a shift $1\le k\le24$ satisfying $\tau(n-k)>k+2$. Here $\tau$ counts positive divisors. This rules out all $10^{16}$ integers in $(S,S+10^{16}]$ as examples for the £25 Erdős–Selfridge question. This finite, computer-assisted exclusion leaves the original existence question open. [Original question and prize](https://www.erdosproblems.com/latex/647)

## Which interval was already covered?

| Published source | Reported contiguous coverage |
|---|---|
| [Veljjanoski's GPU search](https://github.com/veljjanoski/erdos647/blob/main/README.md) | Through $10^{22}$ |
| [Left to Solve desk note 906783](https://lefttosolve.com/api/desk/board?problem=Erdos647.erdos_647&since=906782) | $(10^{22},10^{22}+10^{18}]$ |
| [Left to Solve desk note 911051](https://lefttosolve.com/api/desk/board?problem=Erdos647.erdos_647&since=911050) | $(10^{22}+10^{18}, S]$ |
| This calculation | $(S,S+10^{16}]$ |

The public board returned 30 notes at review, latest ID 927588. The later plans and sparse tests near $10^{40}$ reported there concern a different set of integers. An earlier local calculation independently replayed $(10^{22},10^{22}+10^{15}]$, inside the range reported in note 906783. The certificate linked below concerns only $(S,S+10^{16}]$. [Board](https://lefttosolve.com/api/desk/board?problem=Erdos647.erdos_647) · [Earlier replication](interval.md)

## Proof and computational checks

If $d\mid m$ and $d^2<m$, every positive divisor $a$ of $d$ lies below $\sqrt m$. Its complement $m/a$ lies above $\sqrt m$, so $\tau(m)\ge2\tau(d)$. This is the divisor-pairing bound used in earlier work on #647. [Tölö's theorem and implementation](https://github.com/fjordmindlabs/math/tree/main/erdos647-sparse)

1. Set $B=360360$. For every $r=1,\ldots,B-1$, direct computation finds a $k$ from 1 to 24 for which $2\tau(\gcd(r-k,B))>k+2$. This excludes the entire class $n\equiv r\pmod B$. Indeed $\gcd(r-k,B)\mid n-k$, and $n-k>B^2$ throughout the interval. Any survivor has the form $n=Bt$.
2. Use the shifts $K=\{1,2,3,4,5,6,8,9,10,12,18,20,24\}$. For each $k\in K$ the integer $g_k=\gcd(k,B)$ satisfies $4\tau(g_k)>k+2$. If a prime $17\le p\le997$ divides $n-k$, it is coprime to $g_k$ and $pg_k\mid n-k$. Since $n-k>(997\cdot24)^2$, divisor pairing at $d=pg_k$ excludes $n$.
3. The generator enumerates the 48 residues modulo $B\cdot17\cdot19$ that survive these two primes. They contain exactly 4,123,843,132 integers of the specified interval. It sieves these progressions with the other primes up to 997, leaving 93,573 integers. A separately implemented verifier computes residues in $t$ modulo $17\cdot23$, finds forbidden offsets by direct substitution for the other primes, and checks equality of the complete sets of surviving integers. The verifier obtains its endpoints from its command line.
4. For each of these 93,573 integers, a certificate records a shift $k$ and a divisor-count check. Factor $m=n-k=sq$, where $s$ contains all prime factors through 31 with their full multiplicities, so $\gcd(s,q)=1$. Eighteen candidates have $\tau(s)\cdot2>k+2$ and $q>1$. For the other 93,555, $2^{q-1}\not\equiv1\pmod q$ proves that $q$ is composite. A composite nonsquare has at least four divisors and a composite square has at least three. In each case the verifier obtains $\tau(s)\tau(q)>k+2$ from the resulting lower bound. Counting the recorded shifts gives the following totals.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Residual exclusions | 70,620 | 17,305 | 4,277 | 1,011 | 275 | 68 | 10 | 7 |

This is a Python-checked finite result. The earlier intervals are attributed to their respective authors. A Lean kernel verification of the new interval remains open.

## Reproduce the result

From the certificate directory run the following command using standard Python with assertions enabled.

```console
python verify.py after-note-911051.json.gz --start 10001000000010000000000 --span 10000000000000000
```

The supplied [compressed certificate](after-note-911051.json.gz) has 700,391 bytes. Its SHA-256 digest is `499ba07de3449c1fd09ee61b20875780548a3e57a703af0037c65534c9643782`. The SHA-256 of the sorted compact JSON witness list, independent of gzip metadata and run time, is `50080d657d7b97cf58da41366fe645aef176617eb28401098f8e30537d269eae`.

The generator can reproduce that witness-list digest with

```console
python frontier.py --start 10001000000010000000000 --span 10000000000000000
```
