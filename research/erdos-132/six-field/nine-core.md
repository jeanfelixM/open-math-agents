# Nine-site four-distance sets determine their extension field

Let $B$ be nine planar sites that determine exactly four distances, and let $X\supset B$ determine at most eight distances. Fix a baseline in $B$ and divide all squared distances by its squared length. Write $F(B)$ and $F(X)$ for the fields generated over $\mathbb Q$ by these normalized values.

**Theorem.** If $|X|\ge11$, then $F(X)=F(B)$. For the three nonregular cores in Erdős and Fishburn's classification this equality holds for all $|X|\ge9$. The threshold eleven is necessary for the regular nonagon. No collinearity or multiplicity hypothesis is required. [Erdős and Fishburn, Theorem 1 and Figure 1, pp. 116–117](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Erdos2.pdf#page=2)

## The regular nonagon

Use the ninth roots of unity $\mu_9$ on the unit circle, with $w=e^{2\pi i/9}$. Write $F=\mathbb Q(w+w^{-1})$ and $E=\mathbb Q(w)$. The real elements of $E$ form $F$. Write

$$
P=\{w^j+w^{-j}:0\le j\le4\},\qquad O=\{2-p:p\in P,\ p\ne2\}.
$$

$O$ comprises the four old squared distances. One is $3$, so the field of ratios is exactly $F$, and coordinates in $E$ always yield squared distances in $F$. Every observer outside the nine core sites lies on a perpendicular bisector of two core sites by the eight-distance bound. Each such line passes through the centre and a core vertex. A noncentral observer therefore has coordinates $r w^j$ for a unique nonzero *signed* real radius $r$. Its five distinct squared distances to the core are $1+r^2-pr$ for $p\in P$.

Suppose $r\notin F$. One of its five labels must be old, since at most four new labels are possible. Write that old label as $R=1+r^2-vr$ for $v\in P$. All the others are the four distinct non-$F$ values $R+(v-u)r$ for $u\in P\setminus\{v\}$. This exhausts eight labels. The centre cannot be a second added site, since its squared distance to the core is $1\notin O$. Nor can a second added site have nonzero signed radius in $F$, as it would see five distinct $F$ labels and only the four old ones are available.

A second added site would therefore have a signed radius $s\notin F$, one old label $R'$ at a level $v'$, and the same four non-$F$ labels as the first. Subtract two of the shared labels to obtain $s=c r$ with $c\in F\setminus\{0\}$. Comparing coefficients of $1,r$ in each shared label gives $R'=R$ and $v-P=c(v'-P)$ after adjoining the missing zero on both sides. A real affine permutation of a finite ordered set is the identity or its reflection about the midpoint of the extreme values. A reflection preserving the odd set $P$ would have its centre in $P$, equal to the arithmetic mean. This mean is $1/5$, since $\sum_{j=1}^4(w^j+w^{-j})=-1$ and hence $\sum_{p\in P}p=1$. All members of $P$ are algebraic integers. Thus $1/5\notin P$, and the affine permutation is the identity. In particular $s=r$.

The two added sites lie on distinct axes, so their mutual squared distance is $Lr^2$ for some $L\in O$. Since $r^2=vr+R-1$ with $v\ne0$, this value is outside $F$. Its constant coefficient must equal the common constant $R$ of the four non-$F$ values. Thus $L(R-1)=R$. No old pair satisfies this equation: the polynomial with root set $O$ is

$$
p(X)=(X-3)(X^3-6X^2+9X-3).
$$

The cubic follows by tripling the angles in $w^j+w^{-j}$ for $j=1,2,4$. The resultant of $p(X)$ and $(X-1)^4p(X/(X-1))$ is $729$. Alternatively, modulo two their reductions $X^4+X^3+X^2+1$ and $X^3+X^2+1$ are coprime. This precludes the second added site.

For sharpness take one site of radius $r=1+\sqrt L$ on the positive real axis, where $L=2-w-w^{-1}$. Its squared distance to $1$ is $L$. Its other four labels give at most eight in total. The cubic norm of $L$ is $3$ by the displayed polynomial, so $\sqrt L\notin F$. The difference of its two squared distances to distinct projection levels is a nonzero $F$-multiple of $r$, whence $F(X)\ne F(B)$.

## The three nonregular cores

Use real coordinates $(x,y)$ with squared norm $x^2+D y^2$. In the two triangular-lattice models take $D=3$ and $F=\mathbb Q$. Reading the three top configurations of Figure 1 from left to right gives the following exact models.

* The left core has $x=1,3,5$ at $y=0,2$ and $x=0,2,4$ at $y=1$.
* The middle core has rows $(y; x)$ given by $(0;4)$, $(1;1,3,5)$, $(2;0,2,4)$, and $(3;3,5)$.
* For the three triangles take $D=1$ and $F=\mathbb Q(\sqrt3)$. Scale the three vertices $(0,1)$, $(\sqrt3/2,-1/2)$ and $(-\sqrt3/2,-1/2)$ by each of $(1+\sqrt3)/2,-1,(1-\sqrt3)/2$. The middle triangle has unit circumradius. The other radii follow by equating respectively the largest and smallest lengths described on p. 116 of Erdős and Fishburn.

The lattice models each give squared labels $O=\{4,12,16,28\}$; the triangle model gives $O=\{3/2,3,3+3\sqrt3/2,3-3\sqrt3/2\}$. Thus $F$ is exactly the normalized squared-distance field in each case. It suffices to show every possible single additional site has both coordinates in $F$.

Suppose an observer outside $F^2$ exists. It lies on a pair bisector, which has a parametrization $o+td$ over $F$ with $t\notin F$. The squared distance to a site $a$ is $At^2+h_a t+g_a$, with $A=\langle d,d\rangle>0$, $h_a=-2\langle a-o,d\rangle$, $g_a=\langle a-o,a-o\rangle$, using the displayed metric. A single observed value occurs at most twice: three core sites equidistant to the observer are noncollinear, and subtraction of their equations solves for both observer coordinates in $F$. Nine observations therefore use at least five values, and at least one must be old. All $F$-valued observations occur at a single slope $h_0$, the slope at this old hit, since the difference between distinct slopes is a nonzero $F$-multiple of $t$ plus an element of $F$. Within every other slope, distinct constants give distinct labels. Between those slopes the observed values are distinct as well.

The following finite counts use **distinct geometric bisectors**. For each bisector and each observed slope $h_0$, count the distinct coefficient pairs $(g_a,h_a)$ outside $h_0$. Minimize this count over bisectors and slopes. Only counts at most four can matter. Every surviving count is four, so every label at $h_0$ must already be in $O$. If $g_0$ is any fixed constant on that slope, try the four $R\in O$, retaining it only when every $R+g_a-g_0$ on the slope is old. The candidate equation is $At^2+h_0t+g_0-R=0$.

| Core | Bisectors | Minimum outside count | Surviving slopes on bisectors | Candidate equations | Discriminants square in $F$ |
|---|---:|---:|---:|---:|---:|
| Lattice, left | 21 | 4 | 11 | 11 | 11 |
| Lattice, middle | 24 | 4 | 3 | 3 | 3 |
| Three triangles | 24 | 5 | 0 | 0 | 0 |

Each remaining equation therefore puts $t$ in $F$, a contradiction. The [exact checker](nine-core.py) uses rational arithmetic and $\mathbb Q(\sqrt3)$ arithmetic throughout. Its first enumeration constructs old-circle intersections directly on each unnormalized pair bisector; its second uses distinct normalized line equations and independently checks the table. Run `python -B nine-core.py` in this directory. The regular-nonagon argument is independent of these finite computations.
