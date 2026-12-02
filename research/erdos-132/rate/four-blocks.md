# A four-block incidence bound for the rare-distance argument

Fix $K\ge1$. Suppose $U_0,V_0,I,J$ are planar blocks of $w$ distinct sites each, all at positive distance from a common origin. For each of the four block pairs $U_0V_0,U_0 I,U_0J,IJ$, at most $Kw$ squared distances occur between the two blocks. Suppose $U_0$ and $V_0$ each have at least $w/(200K)$ points at one radius, whereas each individual radius in $I$ and $J$ carries fewer than $w/(100K)$ points in its respective block. Then
\[
                        w\ll K^{15}.
\]
The bound does not require angular doubling or a finite-rank phase group. It supplies the contradiction at the end of Gupta's rich/dark block argument whenever $w$ exceeds this polynomial bound. The four good pairs and the rich and dark blocks are exactly those furnished by the four-vertex selection in the existing formal proof. A good pair uses its own palette of at most $Kw$ labels, which may differ from the other three palettes. [Gupta, Section 8](https://github.com/rohanisgupta/erdos132-large-n/blob/f0bce0654656855f15f1071913e5b614c43530a9/erdos132_large_n_proof.md) · [shijc25, four-vertex selection and Section 8](https://github.com/lefttosolve2/open-math-agents/pull/164276)

## The incidence input

On the phase torus $\mathbb T^2$, consider translated curves $\cos(y+t)=a\cos(x+s)+b$ with $a>0$, $(a,b)\ne(1,0)$. For a fixed $a,b$ and finite sets of points and shift parameters of sizes $P,Q$, the number of incidences is $O((PQ)^{2/3}+P+Q)$ with an absolute constant. The uniform two-degrees-of-freedom proof cuts the torus into planar charts and handles simultaneous antipodal shifts and points with bounded multiplicity. We use both its ordinary incidence estimate and its form counting equal squared distances between two distinct unordered pairs of concentric radii. The published circle notes prove these forms, including the case $a=1$, $b\ne0$, and cases with repeated radii within one pair. [Translated cosine incidence, Sections 1–2](https://erdosproblems.ai/wiki/research/erdos_132/circle_incidence) · [Weighted chord energy, equation (1)](https://erdosproblems.ai/wiki/research/erdos_132/weighted_circle_energy)

## The dark blocks use few radii

Choose the stipulated single-radius subsets in $U_0,V_0$. Write $U,V\subset\mathbb T$ for their angle sets, and $h,h'$ for their cardinalities. Their sites are distinct, and $h,h'\ge w/(200K)$. The cosine formula and the good pair $U_0V_0$ give $|U-V|\le2Kw$, since each squared distance determines at most two phase differences.

For one pin at each of two different radii in $I$, consider the spectra of their distances to $U$. Squaring is bijective on lengths. Each pinned spectrum has at least $h/2$ labels. A common label gives phases $(x,y)\in U^2$ on a translated cosine curve with $a>0$, $a\ne1$, since the pin radii differ. For each common label select one such witness. Translate the chosen witnesses by every pair $(v_1,v_2)\in V^2$. The new points lie in $(U-V)^2$. The translated curves have $h'^2$ shift parameters, with the original constant phase shift added. A fixed parameter and translated point recover the original witness, so the incidence bound, divided by $h'^2$, gives a uniform overlap bound
\[
 T\ll (Kw)^{4/3}h'^{-2/3}+(Kw/h')^2+1
   \ll K^2w^{2/3}+K^4.                                      \tag{1}
\]
The use of the other anchor $V$ is important. Its cross-palette directly controls the two translated coordinate sets.

If there are $q$ occupied radii in $I$, take one pin per radius. The union of these spectra has size at most $Kw$ by goodness of $U_0 I$. Cauchy–Schwarz applied to their multiplicities gives
\[
 (qh/2)^2\le Kw(qh+q(q-1)T).
\]
For $w\ge C K^{15}$ with a sufficiently large absolute $C$, equation (1) gives $Kw T\le h^2/8$. Thus $q\le8Kw/h\le1600 K^2$. Goodness of $U_0 J$ gives the same bound for $J$.

## Count the equal-distance quadruples

For each squared-distance label $d$ between $I$ and $J$, let $m_d$ count pairs $(x,y)\in I\times J$ bearing the label. With $w^2$ pairs and at most $Kw$ labels, $\sum_d m_d^2\ge w^3/K$. We count that energy according to the ordered radii of the two edges.

For fixed radius groups of respective sizes $a_i,b_j$ in $I,J$ and a fixed distance, the degree at either endpoint is at most two: the opposite endpoints lie on the appropriate circle and also on a circle about the given noncentral endpoint. This includes distance zero. Thus at most $2\min(a_i,b_j)$ ordered edges have a specified label in that type. For a fixed first edge and label, at most two ordered radius types have the same unordered radius pair as that edge. By the dark group bound their total contribution is at most $4 w/(100K)$. Summed over the first edges, these energy terms are at most $4w^3/(100K)$.

For two differing unordered radial types $(i,j),(i',j')$, the cosine relation for two equal-length pairs has nondegenerate parameters. Degeneracy requires equality both of the products of their radii and of the sums of their squared radii, which together determine the unordered radius pair. The phase point set has size $a_i a_{i'}$ and the shift parameter set size $b_j b_{j'}$. The incidence input therefore bounds the number of equalities by
\[
 C_0\big[(a_i b_j a_{i'} b_{j'})^{2/3}+a_i a_{i'}+b_j b_{j'}\big].
\]
If $r,t$ radii occur in $I,J$, respectively, Hölder gives $\sum_i a_i^{2/3}\le r^{1/3} w^{2/3}$ and the analogous bound for $J$. Summing the upper estimates over all types shows that the contribution from unequal unordered pairs is
\[
 O\big((rt)^{2/3}w^{8/3}+(r^2+t^2)w^2\big)
       =O(K^{8/3}w^{8/3}+K^4w^2).
\]
For $w\ge C K^{15}$ the last expression is less than $w^3/(2K)$, upon increasing $C$. Together with the same-type contribution this contradicts the preceding lower bound.

## Substitution in the existing growth proof

In shijc25's source the four-vertex selection from the scale and edge estimates gives rich sizes $w/(2E)$ and dark caps $w/E$ with $E=100K$. Positivity of the radii, site injectivity and the four palette bounds are in the earlier-section data and the good edges. The threshold parameter $H_0$ is used in the original comparison of finite phase tables. The scale-selection argument before the four-vertex conclusion only needs the size and variation room inequalities and produces $w>H_0$. One may therefore run that selection with $H_0=\lceil C K^{15}\rceil$, omit the original phase-table comparison, and apply the result above. Formally this is a mathematical replacement of that step. The new threshold is proved here in writing. The earlier Lean file continues to certify the earlier theorem.

For the parameter audit with and without this substitution, see the accompanying rate manuscript. The finite requirement of a second rare length already at every $n\ge5$ is a separate assertion.

