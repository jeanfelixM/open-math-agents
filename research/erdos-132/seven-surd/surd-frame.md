# A six-site frame with a unique twelve-site completion

Put \(t=\sqrt3,\ u=(t-1)/2,\ v=(t+1)/2\). Suppose a planar set contains a similar copy of

\[
 C=\{(-1,0),(0,0),(1,0),(t,0),(0,1),(0,-1)\}
\]

and has at most eight distinct positive distances. Then it has at most **twelve sites**. For the indicated copy of \(C\) the unique twelve-site extension consists of \(C\) and

\[
                 (u,\pm u),\qquad (v,\pm v),\qquad (t/2,\pm 1/2).
\]

Every extension with eleven or more sites is a subset of this one. The twelve-site set itself has no five collinear sites and no seven concyclic sites.

## All individual candidates

Work with squared distances. The six old labels realized by the frame are
\(O=\{1,2,3,4,4-2t,4+2t\}\). For each candidate site \(p=(x,y)\), group the six anchors into the anchors at old distances from \(p\) and one group for each new distance from \(p\). There are at most three groups. For two anchors \(a,b\) in the same group their squared-distance difference \(\delta=|p-a|^2-|p-b|^2\) belongs to \(O-O\), including zero. Hence

\[
               2(b-a)\mathbin{\cdot}p=\delta+|b|^2-|a|^2.
\]

Two of the four horizontal anchors must belong to one group. For every unordered pair of horizontal anchors substitute each \(\delta\in O-O\) in the equation. This gives 99 possible \(x\)-coordinates, all in \(\mathbb Q(t)\). If a same-group pair has different vertical coordinates, one further application of the equation gives \(y\in\mathbb Q(t)\) uniquely for each candidate \(x,\delta\). Test the six actual distances using rational arithmetic in this quadratic field and discard a point if it is in \(C\) or adds more than two labels.

If every same-group pair is horizontal, each group is confined to a horizontal row. The three occupied rows and the three-group limit put all four middle anchors in one group. They cannot all be at a single distance from \(p\), since a circle centered at \(p\) meets their line at most twice. All four distances must therefore be old. Write \(l=|p-(-1,0)|^2,\ m=|p-(1,0)|^2\). The 36 choices \((l,m)\in O^2\) give \(x=(l-m)/4,\ y^2=m-(x-1)^2\). Testing the other two row distances leaves just \((x,y^2)=(0,1)\), the two vertical anchors already in \(C\). In particular this argument covers all real coordinates.

The resulting table lists \(|y|\). A nonzero entry represents both signs of \(y\).

| \(x\) | \(\lvert y\rvert\) | New squared labels required by distances to \(C\) |
|---|---|---|
| \(-t\) | \(0\) | \(12\) |
| \(-v\) | \(v\) | \(8+2t,\ 2+t\) |
| \(-1\) | \(1\) | \(5+2t,\ 5\) |
| \(-u\) | \(u\) | \(2-t,\ 8-2t\) |
| \(0\) | \(t\) | \(6\) |
| \(u\) | \(u\) | \(2-t\) |
| \(t-1\) | \(0\) | \(5-2t,\ 7-4t\) |
| \(t/2\) | \(1/2\) | \(2-t,\ 2+t\) |
| \(1\) | \(1\) | \(5,\ 5-2t\) |
| \(v\) | \(v\) | \(2+t\) |
| \(1+t\) | \(0\) | \(5+2t,\ 7+4t\) |

Across the table there are eleven new labels. For each of their 55 unordered pairs count signed sites whose two added labels, or single added label, are permitted. The numbers of such palette pairs supporting \(0,1,2,3,4,5,6\) sites are respectively \(17,9,21,3,4,0,1\). The sole pair supporting six is \(\{2-t,2+t\}\), on the six displayed sites. Taking fewer than two new labels cannot increase the count. The 66 squared distances among these sites and \(C\) have multiplicities \(15,6,18,6,3,6,6,6\) at labels \(1,2-t,2,2+t,3,4-2t,4,4+2t\), respectively. Thus the construction realizes precisely eight labels, six of which occur at most twelve times.

The [standard-library checker](audit.py) implements the two linear equations, examines every subset of the 19 signed sites independently of the 55-palette upper bound, and verifies the maximum collinear and concyclic occupancies by exact determinants. Its counts of compatible subsets of sizes zero through six are \(1,19,30,21,15,6,1\).

A [second checker](frame.py) starts from two old hits on the horizontal line or from one old hit and a repeated pair there. Zero old hits would partition the four row sites into two pairs with the same midpoint, which these four coordinates forbid. From 238 distinct \((x,y^2)\) seeds it takes square roots in \(\mathbb Q(\sqrt3)\) when available. Otherwise the distances to the two vertical anchors would supply two distinct values outside this field, forcing all four row distances to be old. This yields the same 19 sites and the same unique maximum.
