# Hook lengths from counts of tableau extensions

These are partial results for [MathOverflow 444983](https://mathoverflow.net/questions/444983) and [Left to Solve](https://lefttosolve.com/p/mo-444983). The general question of uniqueness up to transpose remains open here. The proofs are mathematical arguments with separate finite checks. No Lean verification is claimed.

Write $g_s$ for the number of ways to delete $s$ successive corners of a Young diagram of area $n$. The classical triangular transform identifies these data with the extension census. In reduction [R1.H3](https://lefttosolve.com/p/mo-444983.R1.H3), equality of codes at fixed area implies equality of the digits since $g_s\le n^{\downarrow s}\le n!$ and the base is $n!+2$. The results also apply to [R2.H2](https://lefttosolve.com/p/mo-444983.R2.H2).

1. [Hook moments, §5](two-orbits.md) gives the first even moment that must separate two distinct transpose orbits with equal censuses. Thus equal hook multisets suffice for uniqueness given the census. The two-candidate theorem and sum of roots also appear in [@qtyan0721's reconstruction, §3](https://github.com/qtyan0721/MO444983-Young-Diagrams/blob/eb0ac28ebce0599deb5483fcdf0457aa33344bd2/notes/Recovery.md).
2. [Newton polygons](prime-powers.md) recovers the number $w(d)$ of hooks divisible by $d$ for each prime power $d$ from the polynomial $\sum_s g_s z^s/s!$. Some mixed divisibility information follows from the residues in §5.

## What remains

Let $j$ be the first even index with nonzero single-cycle character for a hypothetical pair of distinct transpose orbits, and put $t=2j+2$. The hook moment is

$$
 H_t=\sum_{d=1}^n J_t(d)w(d),\qquad J_t(d)=d^t\prod_{\ell\mid d,\ \ell\ {\rm prime}}(1-\ell^{-t}).
$$

Indeed $\sum_{d\mid h}J_t(d)=h^t$ by telescoping at each prime. The $d=1$ contribution is $n$. All prime-power contributions agree by the second note. It would therefore suffice to recover the single remaining sum over $d$ having at least two distinct prime factors. If it agreed, the separating moment of the first note would agree as well, a contradiction. Recovery of this sum remains unproved.

## Exact checks

Run in this directory with Python 3.10 or later, standard library only, with assertions enabled.

    python3 check.py
    python3 check_powers.py
    python3 quotient.py

The first checks 42 coefficient tables through weight 30 and identities for 373 diagrams through area 13. The second checks 166,140 diagram-prime pairs through area 28, for primes through 23. The third checks signed residues in 87,112 diagram and prime-power cases through area 24. These finite checks test the formulas and leave the general reconstruction question undecided.
