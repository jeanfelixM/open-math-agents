# Exact exterior-pin bound for the 55 one-parameter eight-chord families

Let six sites on the unit circle form any one of the 55 geometric eight-chord families in the [one-parameter classification](oneparam.md). Retain six distinct sites and eight distinct positive chords. At **every real phase**, an eight-distance extension contains at most one noncentral site off the circle. Thus an extension having precisely the six given sites on that circle has at most eight sites, including the possible centre.

The exterior-pin bound is sharp. Put \(t=(1+i\sqrt{15})/4\) and take the six sites \(1,t,-t,-t^2,t^3,t^4\). Their squared chord lengths are
\[
  \{1/4,\,5/8,\,15/16,\,3/2,\,5/2,\,27/8,\,15/4,\,4\}.
\]
The point \(p=(21-3i\sqrt{15})/16\) has radius \(3/2\) and squared distances \((5/8,4,5/2,1/4,4,5/8)\) to the six sites in that order. The phase \(t\) has infinite order since \(t+t^{-1}=1/2\) is not an algebraic integer.

## Exact elimination on the real circle

Write the sites as \(\eta^b t^x\) with \(\eta=e^{2\pi i/e}\); integer offsets and exponents are in the [complete list](width-catalog.txt). With eight old labels, every pin-to-anchor distance must be old. Choose one fixed anchor triple and test all \(8^3\) assignments of its squared distances. Subtracting two pairs of distance equations determines the pin coordinates. The remaining norm identity and the three remaining assignments of an old label give univariate polynomial constraints. The determinant for the triple is nonzero at every admissible real parameter.

For \(e=1,2\), the coordinate \(s=t+t^{-1}\in[-2,2]\) expresses the doubled cosines by the recurrence \(C_{j+1}=sC_j-C_{j-1}\), \(C_0=2,C_1=s\). The corresponding normalized sines obey the same recurrence starting from \(0,1\). These give coefficients over \(\mathbb Q[s]\), with the abscissa and the ordinate multiplied by \(2\sin(\arg t)\) as the two unknowns in the linear system. The boundary phases are covered by the finite hosts below. [Real-coordinate formulas](../seven-variable/real.py)

For \(e\ge3\), set \(c=\eta+\eta^{-1}\), \(J=\eta-\eta^{-1}\) and \(\delta=4-c^2\), so \(J^2=-\delta\). Write \(t=(1+Ju)/(1-Ju)\). This parametrizes all unit \(t\ne-1\) by real \(u\). All coefficients lie in \(\mathbb Q(c)\), of degree at most three. For width \(W=\max x-\min x\), normalize \(\min x=0\) and clear the denominator \(H=(1+\delta u^2)^W\). Let \(P_i+JQ_i\) be \(H\) times each circle site, and \(a,b,d\) be \(H\) times the three assigned squared labels. For a pin \(p=X_0+JY_0\), the two linear equations yield \(X=2DX_0\) and \(Y=2\delta D Y_0\), where \(D\) is their two-by-two determinant after factoring out the twos and \(\delta\). At the first anchor put \(M=aD+P_iX+Q_iY\). The two identities are
\[
  M=HD(1+|p|^2),\qquad H(\delta X^2+Y^2)-4\delta D(M-HD)=0.
\]
The squared distance to another anchor \(j\), multiplied by \(HD\), is \(M-P_jX-Q_jY\). All these expressions are polynomials in \(u\) over the real coefficient field.

Intersect the norm equation with the remaining palette requirements. At one anchor a product of the eight differences from prescribed labels must vanish. Univariate gcd with that product therefore imposes the exact condition. A norm identity that holds for every parameter can instead start with the factors of a nonautomatic palette requirement. Remove roots of the determinant, zero denominators, and the central or circular pin conditions. Squarefree factorization of the resulting univariate support associates each irreducible factor with all possible positions in its quotient field. The [elimination procedure](../seven-variable/variable.py) uses polynomial remainders for the products. Distinct formal pins can be compared within that same quotient. Real-root tests over the rationals use \(-2<s<2\) or real \(u\), respectively.

The [cyclic host calculation](rigid-six.md) already gives at most one noncentral off-circle site for any eight-chord six-site core in a host through order 32, irrespective of angular dimension. During univariate elimination remove only roots where \(t^m=1\) for some \(m\le32\) divisible by \(e\). At these roots the entire core is on the tested host of order \(m\). In the \(u\) chart the condition is the vanishing of the \(J\)-coefficient of \((1+Ju)^m\). The missing chart point \(t=-1\) also has host order at most 14.

## Isolated fibers

Number the 55 eight-chord templates from zero in lexicographic order of \((e,W,8,\text{normalized pattern})\), after restoring geometric unit images as in [the catalogue checker](oneparam-catalog.py). Outside the bounded finite hosts, the exact elimination has nonempty real support only on rows 27, 31, 39, 47, 48, 49 and 50. At each parameter there is at most one position. One further branch on row 51 permits two formal positions over the quotient by \(u^2+u/2+1/6\); its discriminant is \(-5/12\), so neither position occurs at a real phase. The other 47 rows have no residual support even before the real-root test.

| Torsion order \(e\) | Number of geometric templates | Rows supporting an exterior pin outside the finite hosts |
|---:|---:|---|
| 1 | 22 | none |
| 2 | 12 | 27, 31 |
| 3 | 4 | none |
| 4 | 6 | 39 |
| 5 | 2 | none |
| 6 | 6 | 47, 48, 49, 50 |
| 7 | 3 | none |

From this manuscript's directory run `python -B oneparam-isolated.py 0 54` with SymPy. To recover the exact factor and coordinates of an individual row, use the same command with just the row index and `--details`. The cyclic host check is `python -B rigid-six.py`. [Exact fiber checker](oneparam-isolated.py)
