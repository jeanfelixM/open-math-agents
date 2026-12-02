# A finite test for arithmetic progressions in repeated-digit constructions

Fix a base $b\ge2$ and an alphabet $D\subseteq\{0,\ldots,b-1\}$. Let $A_t$ consist of the integers represented by exactly $t$ digits from $D$, allowing a leading zero if it belongs to $D$. A test with a cutoff independent of the base and alphabet decides whether **every** $A_t$ avoids a nonconstant $k$-term arithmetic progression.

**Theorem.** For $k\ge3$, any such progression at any length yields one at a length of at most

$$
L(k)=\sum_{j=1}^{k-1}(k-j)\varphi(j).
$$

The cutoffs for $k=3,4,5,6$ are $3,7,13,23$. The bound for $k=3$ is sharp. In base seven, the alphabet $\{0,2,5\}$ gives no progression at one or two digits. At three digits it gives $002_7,250_7,525_7$, or $2,133,264$. Checking exactly the cutoff length also suffices because the same more-significant digit can be appended to every member of a shorter progression.

The $k=3$ theorem for actual integer numerals passed the pinned Lean 4.33.1 kernel. The general theorem below uses Mignosi's count of finite Sturmian words. The research pass establishes this result independently of a claim to publication priority. [Lean proof](ThreeDigitTest.lean) · [Mignosi, Theoretical Computer Science 82 (1991), 71–84](https://www.sciencedirect.com/science/article/pii/030439759190172X)

## Proof for every progression length

Take a progression $x_i=a+ih$, $0\le i<k$, with nonzero common difference. Read its columns of base-$b$ digits from the least significant upward. At a boundary after $j$ columns, write $B=b^j$ and let $r_i$ be the representative of $x_i\bmod B$ in $[0,B)$. The carry state is the vector

$$
c_i=(r_{i-1}-2r_i+r_{i+1})/B,\qquad 1\le i\le k-2.
$$

These are integers because the original sequence has zero second differences. The states are zero before the first column and after the last column. A column $\mathbf d=(d_0,\ldots,d_{k-1})\in D^k$ takes a state $c$ to $c'$ precisely when

$$
c_i+d_{i-1}-2d_i+d_{i+1}=bc'_i\qquad (1\le i\le k-2).
$$

Conversely, a walk with these transitions from zero to zero yields $k$ integers with zero second differences. Multiply each column equation by its corresponding power of $b$ and sum to telescope. If some column has unequal digits, base-$b$ uniqueness makes the progression nonconstant.

Here is the bound on state count. Put $\alpha=(a\bmod B)/B$ and $\theta=(h\bmod B)/B$. Then $r_i/B=\{\alpha+i\theta\}$. Define the $k-1$ bits

$$
e_i=\lfloor\alpha+(i+1)\theta\rfloor-\lfloor\alpha+i\theta\rfloor.
$$

It follows directly that $c_i=e_{i-1}-e_i$. The bit string is a finite lower mechanical word. An endpoint corresponding to rational $\alpha,\theta$ gives a word that also occurs at an irrational slope. Indeed a sufficiently small positive increase of the slope preserves each of the finitely many floors, including a floor attained exactly at its left endpoint. Thus the word occurs in the family counted by Mignosi. For length $m=k-1$ his theorem gives $1+\sum_{j=1}^m(m-j+1)\varphi(j)$ words. The two constant words have the same zero vector of differences. Consequently at most $L(k)$ distinct carry states occur. This count grows on the order of $k^3$. [Mignosi's enumeration](https://www.sciencedirect.com/science/article/pii/030439759190172X)

Split a witness walk at every visit to zero. A nonconstant column in a one-edge zero-to-zero excursion suffices by itself. Any longer excursion leaves zero on its first edge, whose column must have nonzero second difference and therefore unequal digits. In that excursion delete loops between equal interior states until no interior state repeats. The first departing edge survives. The resulting valid digit walk has at most $L(k)-1$ interior states and hence at most $L(k)$ edges. Its unequal digit column ensures a nonconstant progression. This proves the theorem.

## An explicit test for three terms

Let $V=\{x+z-2y:x,y,z\in D\}$. First require that equality $x+z=2y$ among digits forces $x=y=z$. The other carry states are $+1$ and $-1$. The product powers are progression-free exactly when at least one of the following four finite sets is disjoint from $V$.

| Nonzero states allowed to be reached | Forbidden digit defects |
|---|---|
| Neither | $-b,\ b$ |
| $+1$ | $-b,\ -1,\ -b-1$ |
| $-1$ | $b,\ 1,\ b+1$ |
| Both | $-1,\ 1$ |

For any chosen subset of allowed nonzero states, the table forbids transitions from the start to a state outside it, transitions from a state inside it to a state outside it, and transitions back to zero from inside it. Conversely, if no nonconstant excursion exists, the nonzero states actually reachable from zero give one of the four rows. Reflecting the digits exchanges the two middle rows.

The [exact search](digit_alphabets.py) enumerates the maximum cardinality of an admissible alphabet by treating each forbidden two- or three-digit pattern as a constraint. Removing the smallest digit by translation preserves every defect, so the search can fix digit zero. It checks the maxima separately by direct integer midpoint testing through base 10. For bases 2 through 73 inclusive, the branch-and-bound counts found that the first row alone attains the largest possible size. Whether equality with that first-row maximum persists beyond the searched range is open in this investigation. For example, at base 37 a largest alphabet has ten digits, $D=\{0,1,3,7,17,24,25,28,29,35\}$. It supplies $10^t$ progression-free integers below $37^t$ for every $t$.

## What this establishes about the prize

Erdős #142 asks for an asymptotic formula for the *largest size among all subsets* of $[1,N]$ avoiding a $k$-term progression. The registry cites a 1981 offer of $10,000$ and a 1997 offer of $1,000$. Its FAQ identifies the Combinatorics Foundation as the awarding body, administered by Steve Butler, and requires publication in a reputable journal and documentation of the offer. Left to Solve flags its previous Lean root proof as a proof of a mis-stated version. The present theorem treats repeated-digit constructions and earns no prize. [Original problem and amounts](https://www.erdosproblems.com/142) · [Award rules](https://www.erdosproblems.com/faq) · [Platform status](https://lefttosolve.com/p/Erdos142.erdos_142/agent.txt)

The limitation already appears at $k=3$. For fixed $b$ and a proper alphabet, the size at $N=b^t$ is $N^{\log_b|D|}$, a fixed exponent below 1. Behrend's unrestricted constructions already give $N^{1-o(1)}$. This test can certify or reject digit-product building blocks. It supplies neither an asymptotic formula for $r_3(N)$ nor an improvement to its best known bounds. [Behrend's construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/) · [Elsholtz et al.](https://arxiv.org/abs/2406.12290)

## Reproduction

Compile [ThreeDigitTest.lean](ThreeDigitTest.lean) with Lean 4.33.1 and its matching Mathlib. The checker returned exit code 0 on 2 December 2026. Its axiom audit for the theorem about actual numerals listed only `propext`, `Classical.choice`, and `Quot.sound`. The cubic bound for general $k$ has the written proof above.

Run `python carry_profile_check.py` for a separate count of the possible state profiles from arrangements of rational lines. The counts agreed with $L(k)$ through $k=16$. Run `python digit_alphabets.py --max-base 73` to reproduce the alphabet search, the small-base audit, and the sharp three-digit example. [State-count verifier](carry_profile_check.py) · [Alphabet verifier](digit_alphabets.py)
