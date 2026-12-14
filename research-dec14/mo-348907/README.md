# Generalized Narayana numbers

**All dimensions, bijective proof on paper.** [The proof](proof.md) answers [Tri's request](https://mathoverflow.net/questions/348907/seeking-bijective-proof-of-a-recurrence-for-generalized-narayana-numbers) and also gives a Gaussian-binomial identity recording the sum of ascent positions. [Sulanke, 2004, Proposition 9, (10)](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r54/pdf/#page=16) proves the numerical identity. The [site's formal target](https://lefttosolve.com/p/mo-348907) checks $d=2,n=2,\ldots,5$ and $d=3,n=2$, and omits the request for a bijection. No priority claim or Lean formalization is implied.

For a concrete forward and reverse example, run in this directory

~~~sh
python3 -B -c 'from bijection import forward,backward; u=forward(3,2,(3,2,3,1,2,1),(0,0,0)); print(u,backward(3,2,*u))'
~~~

[The implementation](bijection.py) does no ranking or enumeration. In the shorter object it returns the actual ordered gap numbers, starting at gap zero, followed by the residual weak list. Signed cancellation can take a long time.

For the tests use Python 3.10+ without optimization.

~~~sh
python3 -B test.py
python3 -B independent.py --compare
python3 -B test.py --long
python3 -B independent.py --compare --size 2 5 4
~~~

The first suite exhausts 1,188 pairs and checks their grades. The long test exhausts all 630 pairs at $(2,5)$. The [independent implementation](independent.py) checks the maps and individual moves. Generality and termination follow from the mathematical proof.
