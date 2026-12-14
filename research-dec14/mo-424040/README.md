# Pattern avoidance with parity constraints

[Proof and recurrence](proof.md) · [MathOverflow source](https://mathoverflow.net/questions/424040/321-avoiding-and-parity-alternating-permutations) · [Left to Solve](https://lefttosolve.com/p/mo-424040)

The recurrence handles both patterns at every size. The paper also gives an $\exp(O(\sqrt n))$ algorithm for any fixed modular restrictions. The two practical implementations below use the simpler midpoint recurrence. The site statement checks only seven values of the 321 count. Peter Taylor gave a [previous recursion](https://gist.github.com/pjt33/395944ea3fc5dd6b02eca4d7e45c2f58) for 321 and tabulated the sequence through 50, credited in [OEIS A354208](https://oeis.org/A354208). The 123 table [A355089](https://oeis.org/A355089) runs through 42. Neither a Lean proof nor a priority claim is made here.

| $n$ | 321 | 123 |
|---:|---:|---:|
| 50 | 5,049,662,543,694,447 | 4,411,362,861,184,786 |
| 51 | 11,425,337,449,653,040 | 11,425,337,449,653,040 |
| 52 | 25,865,080,575,214,851 | 22,095,734,979,846,109 |
| 53 | 58,574,137,303,942,577 | 58,574,137,303,942,577 |
| 54 | 132,715,700,517,715,157 | 110,928,371,981,295,108 |

The growth constant for 321 lies in $[2.29078,2.3344901)$, as does the odd subsequence for 123. For even 123 the interval is $[2.27694,2.3344901)$. The proof uses a finite restriction for lower bounds and an inequality valid on the entire queue graph for upper bounds. The constants are certified, without numerical eigenvalue estimates.

## Reproduce

From this directory use Python 3.10+ and a C++17 compiler supporting `__uint128_t` and the checked-addition builtin. The small Python calculation is independent of the C++ program. The latter merges three ordered predecessor lists, uses a high sentinel bit and takes advantage of the involution reversing a queue. It counts unordered mirror pairs twice when the two strings differ, once on the diagonal. Counts stored at each boundary are checked 64-bit integers. Each product of two such values fits in 128 bits and sums use checked addition. An overflow aborts.

~~~sh
python3 -B count.py 42 >small.tsv
clang++ -O3 -std=c++17 fast.cpp -o ./pap424040
./pap424040 54 >raw.tsv
python3 -B check.py
python3 -B lower.py
python3 -B lower_roughness.py
python3 -B upper.py
python3 -B verify-queue-transducers.py --long
~~~

To check the supplied tables without regenerating them, run `python3 -B check.py`. For the additional OEIS checks use

~~~sh
curl -fsSL https://oeis.org/A354208/b354208.txt -o b354208.txt
curl -fsSL https://oeis.org/A355089/b355089.txt -o b355089.txt
python3 -B check.py b354208.txt b355089.txt
~~~

[check.py](check.py) compares independent direct permutations through size 12, recomputes the [Python table](small.tsv) through 42 and checks it against [the C++ output](raw.tsv). The latter lists two shifts for the 321 problem. At shift one and odd $n$ the count is zero. For 123, take shift one at even sizes and shift zero at odd sizes. The best bounds rely on the exact calculations in [lower_roughness.py](lower_roughness.py) and [upper.py](upper.py). The earlier height-only [lower check](lower.py) and [check.py](check.py) with [fast.cpp](fast.cpp) give independent weaker bounds. The all-size recurrence depends only on the argument in the proof. [The counterexample script](shortcut.py) checks when the simpler binary-word equivalence first fails.
