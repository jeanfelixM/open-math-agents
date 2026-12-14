# A check where the stalk dimension is two

Take dimensions \((1,2,1)\). Reverse the second arrow of \(1\to2\to3\) to obtain \(1\to2\leftarrow3\). In either space the five orbits are the zero pair, the two pairs with only the first or second map nonzero, a codimension-one orbit with both maps nonzero, and the dense orbit. The codimension-one condition is zero composition in the first orientation and proportional columns in the second.

The only singular orbit closure is the closure of the codimension-one orbit. After identifying a two-dimensional dual with the original space by a volume form, both such closures are the three-dimensional variety of pairs of columns of rank at most one. Record a line containing both columns. This resolution is a rank-two vector bundle on \(\mathbb P^1\), isomorphic over all nonzero pairs, with fiber \(\mathbb P^1\) at zero. It is small since \(2\cdot1<3\). By [the semismall decomposition theorem, Theorem 4.2.7](https://arxiv.org/pdf/0712.0349#page=57), its shifted direct image is the IC complex, so the stalk dimension at the origin is two. All other nonzero entries of the IC matrix are one. With rows and columns in the order above,
\[
 C=
 \begin{pmatrix}
  1&1&1&2&1\\
  0&1&0&1&1\\
  0&0&1&1&1\\
  0&0&0&1&1\\
  0&0&0&0&1
 \end{pmatrix}.
\]

Set \(H=h_3h_1\), \(E=e_3h_1\), \(B=h_2e_2\), and \(J=s_{22}=h_2^2-h_3h_1\). Direct substitution into \(R=CS\) gives the table.

| Orbit | \(R\) for right, right | \(S\) | \(R\) for right, up | \(S\) |
|---|---|---|---|---|
| Zero | \(h_1^4\) | \(E\) | \(h_1^4\) | \(B\) |
| First map only | \(h_2h_1^2\) | \(B\) | \(h_2h_1^2\) | \(H\) |
| Second map only | \(h_2h_1^2\) | \(B\) | \(e_2h_1^2\) | \(E\) |
| Codimension one | \(h_2^2\) | \(J\) | \(s_{21}h_1\) | \(J\) |
| Dense | \(h_3h_1\) | \(H\) | \(h_2e_2\) | \(B\) |

These are Schur positive by Pieri. In particular \(B=s_{31}+s_{211}\), \(H=s_4+s_{31}\), and \(E=s_{211}+s_{1111}\). The multiplicity-two stalk and the repeated value \(B\) occur for both orientations. The word-level multiplicities are stronger invariants than the specialized functions, so the table alone does not determine the permutation of the two indices specializing to \(B\).

The accompanying [exact check](check_example.py) evaluates both the flag vectors and the Schur products by enumeration. It verifies all ten entries in the \(S\) columns on four variables, sufficient for degree four, and pairs the five word vectors by the permutation \((1\ 3)(2\ 5)\) of the row numbers.
