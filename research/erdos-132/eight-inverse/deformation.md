# A sharp bound for two independently variable circular angles

For \(m\) distinct sites on a circle let \(T\subset\mathbb R/\mathbb Z\) be their angles measured in turns and \(L=|T-T|\) their number of distinct directed angular differences, including zero. Rotate one labelled site to angle zero. Preserve every equality among the directed differences. These are linear congruences in the other \(m-1\) angles. Call the dimension of their real nullspace the number of independent angular parameters. This quantity counts deformations of the actual equality pattern. Equality between ordinary chord lengths amounts to equality of two directed differences with a suitable choice of signs.

**Theorem.** If the equality pattern has at least two independent angular parameters, then
\[
                          L\ \ge\ 9m/4 .
\]
Equality is possible for every \(m=4h\), and it forces the angles to be a translate of
\[
                      H+\{0,x,y,x+y\}
\]
where \(H\) is the cyclic subgroup of order \(h\) and the nine difference cosets are distinct. In particular at least \(\lceil(9m/4-1)/2\rceil\) ordinary positive chord lengths are necessary. If \(L<7m/3\), the points still occupy four nonempty cosets of a finite cyclic subgroup with a parallelogram of angular offsets, possibly filling only part of each coset. The four projected groups in the proof are forced. Three full cosets with independently variable offsets attain \(7m/3\) and give a triangular projected support.

For seven sites determining at most eight chord lengths, a separate layer count also rules out two independent angular parameters. A finite enumeration gives 46 one-parameter families, with all isolated cases on regular polygons of order at most 24. [Seven-site classification and exact enumerators](seven-classification.md)

## Counting the layers

Let \(E\) be the real nullspace of the directed-difference equations and \(v_i\in E^*\) the derivative of the \(i\)-th angular coordinate. The eight-point classification uses the same construction at \(m=8\). The lifted points \((v_i,t_i)\) have exactly \(L\) differences: any equality of the angular differences holds throughout \(E\) by definition. For \(\dim E\ge2\) take a linear projection of the \(v_i\) to a plane, chosen to preserve distinct support points, distinct difference vectors and one noncollinear triple. Write \(B\) for their projected support, \(c_b\) for the number of sites above \(b\), and \(B_j=\{b:c_b\ge j\}\). Above \(b-b'\) there are at least \(\max(c_b,c_{b'})\) different lifted differences, by fixing one endpoint at a time. Summing the resulting lower bound over projected differences gives
\[
        L \ \ge\ \sum_{j\ge1}|(B_j-B)\cup(B-B_j)|.
\]
[Eight-point version and references](classification.md)

For every nonempty \(S\subseteq B\), the union \((S-B)\cup(B-S)\) has at least \(9|S|/4\) elements. If \(S\) is collinear, choose a line containing \(S\) and some \(b\in B\) off it. The sets \(S-S,b-S,S-b\) lie on three distinct parallel lines and give at least \(4|S|-1\) vectors. A noncollinear triple has seven differences. For \(a=|S|\ge4\) noncollinear the planar difference theorem of Freiman, Heppes and Uhrin gives \(|S-S|\ge3a-3\ge9a/4\). Sum over the layers and use \(\sum_j|B_j|=m\). [Freiman–Heppes–Uhrin inequality and source attribution](https://www.its.caltech.edu/~dconlon/diffsets.pdf#page=1)

Equality requires every layer to have four sites with nine differences. Four noncollinear sites with nine directed differences form a parallelogram. Indeed their six undirected pairs supply just four displacement vectors up to sign. Equal displacements on disjoint pairs give a parallelogram. If three sites are collinear, only one repetition is possible because the displacements to the fourth site are distinct even up to sign and are transverse to their line. Thus all layers, including \(B=B_1\), are the same four-point parallelogram. Each fiber has size \(h=m/4\).

Its nine projected difference fibers each have at least \(h\) elements and so all have exactly \(h\). Above zero, the four within-fiber difference sets therefore coincide and have size \(h\). A set \(C\) of size \(h\) with \(|C-C|=h\) is a coset of a subgroup: translate \(0\) into \(C\), so \(C-C=C\). Thus the four angular fibers are cosets of the same group \(H\) of order \(h\). Comparing the two sides with the same projected displacement forces the fourth offset to be the sum of the two independent offsets modulo \(H\), after translation. Conversely choose \(1,x,y\) linearly independent over the rationals. The four full cosets then have precisely \(9h\) differences and allow two independent deformations.

For the strict \(7m/3\) statement, any layer of size \(a\ge5\) has at least \(7a/3\) vectors by the same planar inequality; for \(a=5\) it already gives 12. All collinear layers and all noncollinear triples also meet this stronger bound. A four-point layer can fall short only if it is a parallelogram with exactly nine vectors and \(B\) is that same parallelogram. In fact for the normalized parallelogram \(\{0,e,f,e+f\}\), its difference set has coordinates in \(\{-1,0,1\}^2\) in the basis \(e,f\). A point \(b\) for which all four vectors from \(b\) to its vertices belong to that set must itself be one of the four vertices. Any other point in \(B\) introduces further vectors.

Finally whenever an integral linear combination of the angles has zero derivative on \(E\), that linear form belongs to the rational row span of the congruence equations. In any fixed real lift, their right sides are integers, so the value of the linear combination is rational. Within each of the four fibers the angular differences are therefore rational, as is the parallelogram relation for their four chosen representatives. All these finitely many rationals lie in a single finite cyclic subgroup, giving the asserted containment.
