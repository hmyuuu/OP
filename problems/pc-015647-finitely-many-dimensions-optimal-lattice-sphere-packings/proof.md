# A section obstruction to globally optimal lattice packings

**Partial Result for [Physics Commons PC-15647](https://openrsi.foundation/openrsi-physics/commons/p/PC-015647/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Normalize the minimum center distance to $\sqrt 2$. Write $V$ for the volume per center, $D=V^2$ and $\delta=2^{-n/2}/V$ for center density. For upper density, use the reciprocal of the upper point density for $V$. The usual packing density is $\delta$ times the volume of the unit ball. Boundary errors from counting centers instead of covered volume tend to zero by disjointness. For lattices $D$ is the Gram determinant.

**Theorem 1.** Suppose the center lattice contains an isometric copy of $E_7$ or $D_8$, with roots of squared length 2. The copy need not be primitive. Then

| $n$ | Lower bound on $D$ | Upper bound on $\delta$ | Attained within the class? |
|---|---:|---:|---|
| 9 | $1$ | $1/(16\sqrt2)$ | yes |
| 10 | $3/4$ | $1/(16\sqrt3)$ | yes |
| 11 | $27/64$ | $1/(12\sqrt6)$ | sharpness left open |

In dimension 10, **among lattices in the theorem, the equality case is unique up to isometry**. It is the lattice constructed from $E_8$ and a triangular base in Section 6.

In fact these bounds hold if the configuration consists of one translate of the fixed root lattice over every site of a full lattice in the orthogonal complement. **The translates can be chosen arbitrarily**, subject to separation. No periodicity or additivity of these choices is required. The nonprimitive lattice case is treated separately in Section 6.

**Theorem 2.** Let each layer be a translate of an independently orthogonally transformed copy of $D_8$, in parallel eight-dimensional flats. All centers across layers must be separated by at least $\sqrt 2$. The bounds of Theorem 1 still hold

* in dimension 9 with arbitrary heights, even allowing repeated heights,
* in dimension 10 with one layer per site of a planar lattice.

**Theorem 3.** In dimensions 10 and 11 no globally optimal lattice can even contain a linear image $TF$ of $F=E_7$ or $D_8$ with

$$
 (1-\eta)I\preceq T^*T\preceq(1+\eta)I,\qquad
 \eta_{10}=1/150,\qquad \eta_{11}=1/500 .
$$

Here $\eta=\eta_n$ and $T$ is a linear embedding from the span of $F$. All directions in the section are controlled. The complementary directions, gluing and index are unrestricted.

**Theorem 4.** In dimension 13 suppose a globally optimal lattice contains $E_7$. If $a$ is the squared minimum of the orthogonal projection off that copy, then

$$
                   17/20<a,\qquad a^6\le 256/243 .
$$

This is a necessary condition. It also holds for a globally optimal configuration with one arbitrary translate of $E_7$ per projected lattice site.

These are obstructions for families of candidates. The comparisons will use explicit nonlattice packings with $\delta=5/128$ in dimension 10 and $\delta=9/256$ in dimensions 11 and 13. We make no assumption that these packings are optimal. Theorems 1 and 3 do not require any classification of the ambient perfect lattices.

### Context and distinction from earlier results

The problem is [Conjecture 1.1(A) of arXiv:2212.05119](https://arxiv.org/abs/2212.05119). The lattice-only value in dimension 9 is already known by [arXiv:2508.20719, Corollary 1](https://arxiv.org/pdf/2508.20719). The interest of Theorem 2 is its freedom in the nonlattice case. [Linear Programming Bounds for Fibered Sphere Packings, Sec. 3.2](https://arxiv.org/pdf/2607.25254) gives a sharp four-phase certificate in dimension 9 and discusses continuous phases and independently rotated layers after Theorem 13. We bound the actual packings by three-layer geometry. We leave sharpness of the continuous linear program undecided. For dimensions 10 and 11 the new claim concerns entire section classes, with a quantitative neighborhood, beyond comparing the tabulated lattice and nonlattice examples. See also the unrestricted lattice bounds in [arXiv:2610.35830](https://arxiv.org/abs/2610.35830).

## 2. Counting, projection and the comparison packings

Put $d_F(x)=\min_{\ell\in F}|x-\ell|$. For aligned translates with shifts $y_i$ and base points $p_i$, the separation conditions between different layers are exactly

$$
       d_F(y_i-y_j)^2\ge 2-|p_i-p_j|^2.                              \tag{1}
$$

For a lattice base $P$ with one translate per site,
$D=\det(F)\det(P)$, where henceforth $\det$ on lattices means the Gram determinant. Indeed, around each center put a product of a fundamental tile of $P$ with a fundamental tile of its fiber. These tiles partition space up to boundaries, have equal volume and bounded diameters. This also gives the density formula for arbitrary shifts. For a lattice containing $F$, the projected group is a lattice by extending a basis of the saturated section to a basis of the ambient lattice. When $F$ equals that section there is one translate per site.

We use the classical Hermite bounds $\det(P)\ge H_j a^j$ for rank $j$ and squared minimum $a$, with

$$
 (H_1,H_2,H_3,H_4,H_5,H_6)=(1,3/4,1/2,1/4,1/8,3/64).
$$

These are external theorem inputs. See [the historical results and references on pp. 1–2](https://arxiv.org/pdf/2508.20719) and the [low-dimensional density table](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html). At minimum distance **one**, the ball radius is $1/2$, so $H_j=1/(4^j\delta_j^2)$ using the optimal **lattice** center densities. Only Theorem 4 uses ranks 5 and 6.

For a shortest vector $u$ of $P$, put $a=|u|^2$. It is primitive. Projection along $u$ gives a lattice $Q$ of one lower rank and $\det(P)=a\det(Q)$. For any nonzero projected vector of squared length $m$, reduce its lift $v$ modulo $u$ and choose sign so that $\langle v,u\rangle=at$ with $0\le t\le1/2$. The triangle $0,u,v$ has squared sides

$$
          a,\quad b=m+at^2\ge a,\quad c=m+a(1-t)^2.                 \tag{2}
$$

### Explicit competitors

For a binary code $C$ of length $j$ and minimum distance 4, use $C+2\mathbb Z^j$ at minimum distance 2. The center density is $|C|/2^j$ by counting in the period cube. If the size is not a power of two the set cannot be a translated lattice, since its reduction modulo 2 would have to be an affine subspace.

* In length 10 take all cyclic rotations of $(c-d,b,c,d,b+c)$ over $\mathbb Z/4$, with $b,c,d\in\{1,3\}$. Map $0,1,2,3$ respectively to $00,01,11,10$. See the [quaternary construction](https://neilsloane.com/doc/Me185.pdf). There are 40 words.
* In length 12 start with zero and all eleven cyclic shifts of $11011100010$, each padded by a zero in coordinate 12. Number bits from the right starting at 1. Take the 66 pairwise exclusive-or sums of distinct rows, add the six indicators of successive disjoint coordinate pairs, and adjoin the complements of these 72 words. The result has size 144. Shortening at the padded coordinate, keeping bit zero, gives size 72 in length 11.
* In dimension 13 place the length-12 packing at every integral height $j$, shifted by $j(1/2,\ldots,1/2)$. Adjacent levels have squared separation at least $1+12/4=4$, and larger height differences suffice alone. The section at height zero rules out a lattice. The volume per center is unchanged from length 12, since each height interval of length 1 contributes one layer.

See [Sphere Packings and Error-Correcting Codes, Secs. 2 and 4.3](https://doi.org/10.4153/CJM-1971-081-3) for the binary and stacking constructions. The verifier generates all three finite codes and exhausts their distinct pairs. On rescaling to minimum distance $\sqrt2$, the comparison values are

$$
           D_{10}^*=16/25,\qquad D_{11}^*=32/81,\qquad D_{13}^*=8/81.    \tag{3}
$$

## 3. Three layers of type $D_8$

Write $D_8=\{z\in\mathbb Z^8:\sum z_i\text{ is even}\}$, of covolume 2. For a shift $x$ put $f_i=\operatorname{dist}(x_i,\mathbb Z)$, $g_i=1/2-f_i$, $G=\sum g_i$, $w=\min g_i$. Nearest-integer rounding, changing parity in the cheapest coordinate if necessary, gives

$$
 d_{D_8}(x)^2\le \sum f_i^2+2w,\qquad
 2-d_{D_8}(x)^2\ge \sum g_i(1-g_i)-2w\ge G/2+(2-G)w.                \tag{4}
$$

The last step uses $g_i(1/2-g_i)\ge w(1/2-g_i)$. If $G\ge2$, the last expression is at least 1 since $w\le1/2$. Otherwise it is at least $G/2$. This also proves $d_{D_8}^2\le2$, with equality possible only at all-half-integer shifts.

For three aligned layers whose three squared base distances $a,b,c$ are all below 1, (4) gives $G\le 2a$ on the first pair and likewise for the others. In each circle coordinate the three shorter arc lengths sum to at most 1, by comparison with the three cyclic gaps. Hence the three values of $G$ sum to at least $8(3/2-1)=4$. We have proved

$$
                    \max(a,b,c)<1\quad\Longrightarrow\quad a+b+c\ge2.   \tag{5}
$$

This also works if only two layers are aligned. Choose a single point of the third layer and use its horizontal coordinates as its shift. Comparisons to both full aligned layers still imply (1).

### Independent rotations

First we show two layers with squared base gap $b<3/8$ have the same underlying lattice orientation, modulo symmetries. Fix the first as $D_8$. Every point $x$ of the second horizontal translate $y+U D_8$ has $d_{D_8}(x)^2\ge2-b$, so $G\le2b<3/4$.

Average over large integer boxes in a basis of $U D_8$. In each coordinate the limiting marginal modulo 1 is uniform on a translated finite cyclic group or on the whole circle. Indeed, for each Fourier character the box average factors into geometric sums, tending to zero unless the character is trivial on the subgroup. Trigonometric approximation gives the assertion for the continuous functions used here. No independence of the coordinates is assumed.

A constant coordinate modulo 1 corresponds to a unit vector in $D_8^*$ after rotating back. The dual consists of the integer and all-half-integer vectors, by testing $e_i\pm e_j$ and the even-sum condition. Its only unit vectors are signed coordinate vectors. Thus these constant coordinates are matched axes. For a nonconstant coordinate of order $r\ge2$ the mean of $f$ is at most $1/4+(r\bmod 2)/(4r^2)$ and the mean of $f^2$ is at most $1/12+1/(6r^2)$. On an interval of translates with no point crossing a half-integer, both sums are convex, so evaluate at a translate containing $1/2$. The sums there are $\sum_{j=0}^{r-1}|1/2-j/r|$ and $\sum_{j=0}^{r-1}(1/2-j/r)^2$, divided by $r$. For the full circle use the limits.

Each unmatched axis therefore contributes at least $2/9$ to mean $G$. There are at most three such axes. The matched axes account for the full $2w$ in (4) since each gives $g_i(1-g_i)\ge w/2$. Three unmatched axes would then cost at least $3(1/4-1/8)=3/8$ in mean deficit. One unmatched axis is impossible by orthogonality.

With two unmatched axes, permute the coordinates on both sides to isolate a planar orthogonal block $R$. The projection of the second lattice onto these axes is $R\mathbb Z^2$ since a matched coordinate can always correct the parity. The group $B=\mathbb Z^2+R\mathbb Z^2$ is invariant under a quarter-turn $J$, as $JR=\pm RJ$. For every nonzero $v\in B$, the square grid generated by $v,Jv$ has squared covering radius $|v|^2/2$. If $B$ is nondiscrete, it therefore comes arbitrarily close to any point. Otherwise take a shortest nonzero $v\in B$. This grid is all of $B$, since subtracting a nearest grid point from a point outside the grid would give a shorter vector. Thus $1/|v|^2$ is an integer represented as a sum of two squares, by expressing a coordinate unit vector in the grid basis. For values at most 4, only $1,2,4$ occur and in each case there are just four unit vectors. The coordinate axes and their rotated images would then coincide, contrary to the definition of the block.

In either remaining case the infimum of the sum of the two unmatched $f_i^2$ on the translated layer is at most $1/10$, by distance to $B$. Since the matched axes already account for the parity cost, (4) implies $b\ge2/4-1/10=2/5$. This contradiction establishes the orientation claim.

For arbitrary orientations a weaker version of (5) holds,

$$
     \max(a,b,c)<1\quad\Longrightarrow\quad a+b+c\ge16/9.           \tag{5a}
$$

Regard each frame as a set of eight unoriented coordinate axes. For each pair use one layer's frame and average (4) in the other layer as above. The squared gap is at least half the mean $G$. On a common axis the coordinate modulo 1 in each layer is constant, up to an overall choice of sign. Each of the $k$ axes shared by all three frames thus contributes at least $1/4$ to the sum of squared gaps by the circle inequality. On each unmatched axis in a pair the contribution is at least $1/9$. Axes belonging to exactly two frames are mutually orthogonal, since any two such axes belong together to at least one frame. They are perpendicular to the $k$ common axes as well. There are at most $8-k$ of them. Summing over the three pairs therefore counts at least $24-3k-(8-k)=16-2k$ unmatched axes with multiplicity. The lower bound $k/4+(16-2k)/9$ proves (5a).

Now three ordered heights in a span less than 1 have a gap below $1/2$. The aligned pair lets us apply (5), whereas the sum of squared gaps and squared span is at most twice the squared span, a contradiction. There are at most two layers per half-open interval of length 1. This gives upper point density at most $2/2=1$ even with independent rotations. For example, in each unit height slab assign to each center a horizontal fundamental cell and the full height interval. Their multiplicity is at most two and the cells have uniformly bounded diameters. This proves the upper bound of Theorem 2.

## 4. Lattice bases for $D_8$

Applying (5) to $0,u,2u$ shows $a\ge1/4$, since otherwise all three squared lengths would be below 1 and their sum $6a<2$. This already suffices in dimension 9.

In (2), either $c\ge1$ or (5) applies. In both cases

$$
        m\ge1-a+a t(1-t),\qquad m\ge a(1-t^2).
$$

For the first inequality when $c\ge1$, use $m\ge1-a(1-t)^2$. Minimizing the maximum of the increasing and decreasing bounds gives

$$
 m\ge h(a)=
 \begin{cases}
  1-a & 1/4\le a\le1/2,\\
  a-(2a-1)^2/a & 1/2\le a\le2/3,\\
  3a/4 & a\ge2/3.
 \end{cases}                                                        \tag{6}
$$

The middle crossing occurs at $t=(2a-1)/a$. In dimension 10, $am\ge3/16$ follows from $a(1-a)$ on the first interval and $3a^2/4$ thereafter. Thus $D\ge4(3/16)$.

For the independently rotated version in dimension 10, choose $m$ to be the squared length of the rank-one generator after projection, so that $\det(P)=am$. Again $a\ge1/4$ by applying the three-height argument along the line of $u$. For $a<3/8$ the layers at $0,u$ are aligned and (5) still applies to their triangle with $v$, so the same proof works. For $a\ge1/2$ the bound $m\ge3a/4$ is enough. On $3/8\le a\le1/2$, if $am\le3/16$, then

$$
          c\le a+3/(16a)\le7/8,\qquad
          a+b+c\le2a+2m\le7/4<16/9
$$

by convexity and the endpoint values. Since $a\le b\le c$ this contradicts (5a). The product tile counting argument allows independent rotations throughout.

In dimension 11 we prove $\det(P)\ge J=27/256$. From $\det(P)\ge3a h(a)^2/4$ this follows for $a\le2/5$ and $a\ge2/3$. On the first interval $a(1-a)^2$ has its minimum at an endpoint. The following small rational interval certificate handles the middle range.

Suppose $\det(P)<J$. In the projected plane choose a shortest vector and a reduced companion, with squared lengths $x\le y$, inner product $0\le l\le x/2$, and squared difference $z=x+y-2l$. Such a basis is obtained by reducing the lift of a generator of the rank-one quotient modulo the shortest vector and choosing its sign. Write $d=xy-l^2$.

On an interval $[A,B]$ to one side of $1/2$, put $H=1-B$ on the left and $H=A-(2B-1)^2/A$ on the right. Thus $x\ge H$ and $d<U=J/A$. If $3H^2/4\ge U$ we are done. When $U<H^2$ we have

$$
 y\le p=U/H+H/4,\qquad z\le Z=2H-2\sqrt{H^2-U}.
$$

Indeed $y< U/x+x/4$, decreasing over $x^2<4U/3$. Also $z\le x+y-2\sqrt{xy-U}$, decreasing in each argument on the rectangle from $(H,H)$ to $(x,y)$. There the radical is at most its endpoint value, which is at most $l\le x/2\le H$ since $x^2<4U/3<4H^2/3$.

For the two reduced lifts the absolute height fractions are at most

$$
 T=\tfrac12-\sqrt{\tfrac14-\max(0,p+B-1)/A}
$$

when defined, by the first inequality preceding (6). Their difference has height fraction at most $2T$. Consequently if

$$
 p+BT^2<1,\qquad Z+4BT^2<1,\qquad 2p+Z+6BT^2<2,
$$

the triangle of these lifts and zero violates (5). The verifier bisects from $[2/5,1/2]$ and $[1/2,2/3]$ until one of the two contradictions holds. It uses nine terminal intervals. This gives $D\ge4J=27/64$.

## 5. A triangle inequality and a four-point obstruction for $E_7$

Let $F$ have basis $\alpha_0,\ldots,\alpha_6$ with Gram matrix $A$ of diagonal 2, entry $-1$ on consecutive pairs in the chain $0,\ldots,5$ and on $(2,6)$, and zero on remaining distinct pairs. This is $E_7$. It is positive definite, even, has determinant 2 and squared minimum 2. Let $\omega_i$ be the dual basis and put

$$
 h=\omega_5,\quad r=(2,3,4,3,2,1,2),\quad
 \theta=\sum r_i\alpha_i=\omega_0 .
$$

Here $|h|^2=3/2$, $2h\in F$ and $|\theta|^2=2$. In this section $h$ is a vector.

Let $W$ be generated by the reflections in the simple roots $\alpha_i$. It is finite since its elements map a fixed lattice basis to vectors of fixed lengths in a discrete lattice. It fixes $h$ modulo $F$. Define

$$
 p(x)=\max_{w\in Wh}\langle x,w\rangle,\qquad
 L(x)=\min_{\ell\in F}p(x+\ell).
$$

The orbit is centrally symmetric and spans, as checked below. Thus $p$ is a norm, so the minimum is attained and $L$ is even and subadditive on the torus. In particular $L$ is invariant under $W$.

### Reduction to one simplex

The verifier forms $B=A^{-1}$, enumerates the orbit of the column $B_{\cdot5}$ by simple reflections, and finds 56 vectors closed under negation. Its span contains $\alpha_5$ by reflection of $h$, and propagating along the edges gives all simple roots.

We also need the reflection in $\theta$ to belong to $W$. Start with the nonnegative integral coefficients of $\theta$. A nonsimple positive vector of norm squared 2 has positive inner product with some simple root in its support, by expanding its norm. The product is then 1 by integrality and strict Cauchy–Schwarz. Reflection subtracts that root, retaining nonnegative coefficients, until a simple root is reached. Conjugate its reflection back.

Choose a minimizing representative for $L(x)$ of least Euclidean length among minimizers. By applying $W$ we may work with a vector $v$ having all $\langle v,\alpha_i\rangle\ge0$. Indeed, maximize its inner product with $\sum\omega_i$ over the orbit. The transformation preserves $d_F(x)$, $d_F(x-h)$ and $L(x)$, since $W$ fixes $h$ modulo $F$. If $\langle v,\theta\rangle=s>1$, reflecting in the affine hyperplane at height 1 gives

$$
 v'=v-(s-1)\theta.
$$

It belongs to the reflected coset since it differs from the ordinary reflection by $\theta\in F$. Its squared norm drops by $2(s-1)$. It is a convex combination of $v$ and that ordinary reflection, so $p(v')\le p(v)$. Undoing the linear reflections contradicts the choice. Thus $v$ lies in the simplex with vertices $v_i=\omega_i/r_i$ and $v_7=0$.

Write $q=|v|^2$ and $s=\langle h,v\rangle$. Vertex checks give

$$
 p(v)=s,\qquad p(h-v)\le3/2-s,\qquad d_F(x)^2\le q\le3/2 .
$$

For each orbit vector $w$ the first two checks reduce at vertex $i$ to
$w_i/r_i\le s_i$ and $w_5-w_i/r_i\le3/2-s_i$, with $s_i=\langle h,v_i\rangle$ and the fraction interpreted as zero for vertex 7. The coefficients of $w$ here are in the simple root basis. The first inequality is tight for $w=h$. In particular $s=L(x)$ and

$$
                   L(h-x)\le3/2-L(x).                                \tag{7}
$$

If $x,y,z$ are successive directed phase differences around any triangle, then $x+y+z=0$ on the torus. Since $(h-y)+(h-z)=x$ there, (7) implies

$$
                         L(x)+L(y)+L(z)\le3.                          \tag{8}
$$

### Exact scalar envelope

The vertex data in index order are

| $i$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $s_i$ | $1/2$ | $2/3$ | $3/4$ | $5/6$ | $1$ | $3/2$ | $3/4$ | $0$ |
| $\lVert v_i\rVert^2$ | $1/2$ | $2/3$ | $3/4$ | $5/6$ | $1$ | $3/2$ | $7/8$ | $0$ |

For $s\le1$ we use three simultaneous inequalities

$$
 q\le\max(s,7/8),\qquad
 q\le\max(s,3s/2-1/4),\qquad q\le s+1/8.                            \tag{9}
$$

Each fixed-height slice is a polytope with vertices on simplex edges, including original vertices. This follows also by using barycentric coordinates with two linear equalities. For each edge with unequal endpoint heights the squared norm along it is convex quadratic in height. It suffices to test endpoints and breakpoints of the affine pieces, using $v_i\cdot v_j=B_{ij}/(r_i r_j)$ for nonzero vertices. Constant-height edges require just their endpoints. The 100 exact tests in `check_alcove` include these vertices via incident edges.

For $1\le s\le3/2$, the slice vertices lie on segments from $h$ to other vertices. At each other vertex $|h-v_i|^2\le2(3/2-s_i)^2$, and this scales quadratically along such a segment. Convexity on the slice gives

$$
 |h-v|^2\le2(3/2-s)^2,\qquad q\le1+2(s-1)^2.                        \tag{10}
$$

For the second inequality expand $q=2s-3/2+|h-v|^2$.

Inverting these bounds under (1), a pair with squared base distance $b$ has $L(x)\ge\tau(b)$ for its phase difference $x$, where

$$
 \tau(b)=\begin{cases}
 1+\tfrac12\sqrt{2-2b},& b<1,\\
 2-b,&1\le b<9/8,\\
 \max\{0,15/8-b,\min(2-b,3/2-2b/3)\},& b\ge9/8 .
 \end{cases}                                                        \tag{11}
$$

Indeed $q\ge2-b$, and if $q>1$ then (9) forces $s>1$. If $7/8<q\le1$ then $s\ge q$. For $q\le7/8$ use the other two inequalities of (9) or $s\ge1$. The function is nonincreasing, including its downward jump at $9/8$. Combining with (8) gives $\tau(a)+\tau(b)+\tau(c)\le3$ for (2). Also every squared base distance is at least $1/2$.

### Four points

For $a,b<1$ in (2) we have a second necessary condition

$$
                    \sqrt{2-2a}+\sqrt{2-2b}\le1.                     \tag{12}
$$

Indeed, (10) and (11) give $d_F(x-h)\le\rho(b)=(1-\sqrt{2-2b})/\sqrt2$ on an edge of squared length $b$. Consider the four phases at $0,u,u+v,v$ in cyclic order. Subtract $h$ at the second and fourth vertices. Diagonals are unchanged and the four new edges admit representatives of lengths bounded alternately by $\rho(a),\rho(b)$ since $2h\in F$. If (12) failed, their total length would be below $\sqrt2$. Their sum is in $F$, hence zero. This gives a closed Euclidean quadrilateral. The sum of squared diagonal lengths is at most the sum of squared sides, by subtracting four times the squared distance between diagonal midpoints. By (1) and $|u+v|^2+|u-v|^2=2(a+b)$ we obtain

$$
 4-2(a+b)\le 2\rho(a)^2+2\rho(b)^2 .
$$

Expanding gives precisely (12), a contradiction. In particular the four phases need not be related by a homomorphism.

### Squared volume certificate

Use (2) for a shortest vector of the projected lattice $Q$, now of rank $k=n-8$. Then

$$
               D\ge 2H_{k+1}a^{k+1},\qquad D\ge 2a H_k m^k.          \tag{13}
$$

The following table gives the finite bounds. On each closed interval shown the verifier proves $2a m^k>g$. The three counts are terminal boxes eliminated by $b\ge a$, (8) with (11), and (12), in that order.

| $n$ | $k$ | range of $a$ | $g$ | counts |
|---|---:|---|---:|---|
| 9 | 1 | $[51/100,41/50]$ | $1$ | 0, 13, 1 |
| 10 | 2 | $[51/100,91/100]$ | $1$ | 1, 24, 3 |
| 11 | 3 | $[51/100,24/25]$ | $27/32$ | 4, 16, 2 |
| 13 | 5 | $[1/2,17/20]$ | $64/81$ | 0, 77, 4 |

For clarity, the complete interval algorithm assumes $2a m^k\le g$. Begin with the indicated $a$ interval and $[0,1/2]$ for $t$. On $[A,B]\times[S,T]$ compute

$$
 M=\left\lceil10^7(g/(2A))^{1/k}\right\rceil/10^7,\quad
 b_+=M+BT^2,\qquad c_+=M+B(1-S)^2 .
$$

Reject the box if $b_+<A$, if $\tau(B)+\tau(b_+)+\tau(c_+)>3$, or if $B,b_+<1$ and the left side of (12) at $B,b_+$ exceeds 1. Otherwise bisect the wider interval, splitting $t$ in a tie. Both children include the midpoint. Every square root used in a rejection lower bound is rounded **down** to a multiple of $10^{-7}$ by integer square root. Power-root rounding up uses integer comparisons. The depth limit is a failure condition. No sampling or tolerance is involved.

For the first three rows the first bound in (13) suffices above the displayed right endpoints. Here is the remaining endpoint argument, since equality matters. Put $a=1/2+e$, $0\le e\le1/100$. We prove $m\ge1-e/2$. Suppose the reverse strict inequality. Then $b<9/8-e/4$. If $c<9/8$, (11) gives $a+b+c\ge3$ since $\tau(x)\ge 2-x$ for $1/2\le x<9/8$, impossible as $a+9/4<3$.

Use $\tau(a)\ge3/2-e$ and

$$
 \tau(b)>1+e/2-at^2,\qquad
 \tau(c)\ge1/2-e/2+(2/3)at(2-t)
$$

from $c<3/2+e/2-at(2-t)$ and (11). Their sum exceeds $3-e+at(4-5t)/3\ge3-e+t/4$, ruling out $t\ge4e$. Otherwise $e>0$ and $b<1-e/2+16ae^2\le1-2e/5$. Now $\tau(b)>1+\sqrt{e/5}$, giving a sum greater than $3-3e/2+\sqrt{e/5}>3$. This proves the bound. For $k\le3$, $(1+2e)(1-e/2)^k\ge1$ by checking the endpoints for $k=3$ and using concavity of the logarithm. Thus (13) completes the first three rows.

In dimension 13 the second bound in (13) and the last row give $D>8/81$ for $a\le17/20$. The first bound gives $D\ge3a^6/32$, strictly exceeding $8/81$ when $a^6>256/243$. This proves Theorem 4.

## 6. Saturation and equality examples

For $E_7$ the bound $d_F^2\le3/2$ excludes every extra coset in its span. For $D_8$, no three cosets can share one site by (5). A second coset must be all-half-integral by (4). After a sign change if necessary the section is

$$
 E_8=D_8\ \cup\ ((1/2,\ldots,1/2)+D_8).
$$

This lattice has covolume 1 and squared minimum 2. It contains the required $E_7$, for instance with simple roots

$$
 \tfrac12(1,-1,-1,-1,-1,-1,-1,1),\quad
 e_2-e_1,\ e_3-e_2,\ e_4-e_3,\ e_5-e_4,\ e_6-e_5,\ e_1+e_2 .
$$

Their Gram matrix is $A$. Thus the $E_7$ result also covers nonprimitive $D_8$ in an ambient lattice.

For equality in dimensions 9 and 10, take $E_8$ over a rank-one unit lattice or the planar triangular lattice of minimum 1. Use shifts additive in the base basis, generated by $p=e_1$ and, in rank two, $q=(1/2,1/2,1/2,1/2,0,0,0,0)$. Choose the basis at angle $60^\circ$. The shifts $p,q,p-q$ all have squared distance 1 from $E_8$, and the only nonzero base vectors of squared length below 2 are the unit vectors in those directions and their negatives. This last fact follows from $i^2+ij+j^2=(i+j/2)^2+3j^2/4$. Thus $D=1$ and $3/4$ respectively. These are also examples for Theorem 2 in dimension 9 upon splitting each $E_8$ layer.

For equality even with one $D_8$ translate per site, take an orthogonal base with squared lengths $1/4,3/4$, dropping the second vector in dimension 9. The respective shifts have halves in positions $\{1,\ldots,7\}$ and $\{1,2,3,4,8\}$, zeros elsewhere. For $0<i^2+3j^2<8$ the verifier tests all 14 base displacements. In computing the distance of a half-integral vector to $D_8$, each nonintegral coordinate costs $1/4$, with rounding parity freely adjustable if any such coordinate occurs. For integral vectors the cost is the parity. The product volumes give the same equalities.

### Rigidity for lattices in dimension 10

First we force an $E_8$ section. In the $E_7$ case the strict interval bounds, the strict direct bound at and above $91/100$, and the strict endpoint product for $e>0$ force $a=1/2$. A lift of this shortest base vector has shift of squared distance at least $3/2$ from $E_7$. In the simplex reduction only $h$ has squared length $3/2$, by convexity and the vertex table. Since $W$ fixes its coset, the shift is $h$ modulo $E_7$. In the displayed seven-root model a further vector $e_7-e_6$ has projection $-h$ onto their span by its pairings and complementary squared length $1/2$. Thus after an orthogonal identification and a change of lift we have these eight roots in the lattice. Their Gram determinant is 1, so they generate $E_8$.

In the primitive $D_8$ case $am=3/16$ forces $a=1/4$. Indeed $a(1-a)$ is strictly larger for $1/4<a\le1/2$, and $3a^2/4$ is strictly larger for $a>1/2$. Let $x$ be the shift of a lift of $u$. We have $G(x)\le1/2$ by (4). Doubling the nearest all-half-integer vector to $x$ gives a vector of $D_8$. Additivity of lattice shifts now gives

$$
 1\le d_{D_8}(2x)^2\le4\sum_i g_i^2\le4G^2\le1.
$$

Exactly one $g_i$ is $1/2$ and the others vanish. By permutation, sign changes and a change of lift, $x=(1/2,\ldots,1/2,0)$. Indeed a sign change in a half-integral coordinate toggles the parity of the integer correction. In the first seven coordinates and the unit direction of $u$ the lattice contains $D_7$ at level zero and the all-half vector in eight coordinates. These generate $E_8$, since doubling the latter supplies an even-sum vector at unit height and hence generates $D_8$ together with $D_7$. The nonprimitive case already contains $E_8$.

We give the needed hole calculation for $E_8$. Insert $e_7-e_6$ just before the final root in the seven-root model. In this ordered basis the dual weight at zero-based index 6 has coefficients $(2,4,6,5,4,3,2,3)$ and squared length 2. Take a representative nearest zero of any torus point and make it dominant by simple reflections as in Section 5. Its pairing with this norm-two lattice vector is at most 1 by nearestness. Thus it lies in the simplex obtained by dividing each dual weight by the corresponding coefficient and adjoining zero. The nonzero vertex squared lengths, checked by exact inversion, are

$$
                  1,\ 7/8,\ 5/6,\ 4/5,\ 3/4,\ 2/3,\ 1/2,\ 8/9 .
$$

The first vertex is $e_8$ by its pairings. Consequently every shift has squared distance at most 1, and all attaining 1 are equivalent under lattice symmetries and translation by $E_8$.

The copy of $E_8$ is therefore saturated. Its projected plane lattice has squared minimum at least 1 and squared area $3/4$. A reduced basis has squared lengths $x\le y$ and inner product in $[0,x/2]$, so the area forces $x=y=1$ and angle $60^\circ$. Carry the first shift to $e_8$. The other shift must have squared distance at least 1 to both $E_8$ and $e_8+E_8$. Their union is $\mathbb Z^8\cup((1/2,\ldots,1/2)+\mathbb Z^8)$. With the fractional distances $f_i$ of Section 3,

$$
            2\le\sum_i \big(f_i^2+(1/2-f_i)^2\big)\le8/4 .
$$

Equality forces four halves and four integral coordinates. Adding the all-half vector if necessary puts the last coordinate in the integral set. Permuting the first seven coordinates and changing signs in one half-integral and one integral position among those seven if necessary allows reduction by $D_8$ to the first four halves. These symmetries fix $e_8$ and preserve $E_8$. A final coordinate permutation sends the two shifts to $p,q$ above. Additivity determines all other shifts, proving uniqueness for lattices. No equality classification for arbitrary assignments of phases is asserted.

## 7. Transferring the obstruction to deformed sections

Take $s=1+\eta$ as in Theorem 3. In coordinates pulled back by $T$, any extra coset in the saturated section must have squared distance at least $2/s$ from $F$. For $E_7$ this is impossible. For $D_8$, at most one extra coset is possible. In fact for three such cosets all three deficits in (4) would be at most $2-2/s<1$, and their sum would have to be at least 2 by the same circle argument as in (5), a contradiction. With just one extra coset it has order two, so its representative has half-integral coordinates. The threshold $2/s>7/4$ forces all eight to be nonintegral by the distance calculation of Section 6. Thus the lattice contains an image of $E_7$ with the same distortion bounds, after the possible sign change. We may therefore work with a primitive copy of $TF$ in either rank.

Let $a$ be the squared minimum of the base. We claim

$$
 a\ge a_0=\begin{cases}
   2-3s/2,&F=E_7,\\
   (2-s)/4,&F=D_8 .
 \end{cases}
$$

Indeed, for a pair over squared distance $b$, the ideal squared fiber distance $d^2$ after pulling back obeys $s d^2+b\ge2$. This immediately handles $E_7$. For $D_8$ use $0,u,2u$ as before. Each ideal deficit is at most $(b+2\eta)/s$. If $a<a_0$, all three upper bounds are below 1 and their sum is at most $(6a+6\eta)/s<2$. This contradicts the circle inequality.

Apply $T^{-1}$ on the fiber and multiply the base by $\sqrt R$ with

$$
                       R=(1+2\eta/a_0)/s .
$$

The new packing has squared separation at least 2. This holds inside a fiber by definition, and between distinct fibers because

$$
                    d^2+Rb\ge (2-b)/s+Rb\ge2 .
$$

If $r$ is the fiber rank, then $D_{\rm new}=D R^{n-r}/\det(T^*T)$. With $C_{10}=3/4$ and $C_{11}=27/64$, Theorem 1 implies

$$
                  D\ge C_n (1-\eta)^r/R^{n-r}> D_n^* .
$$

All four last comparisons are rational and are checked by `perturbation`. This proves Theorem 3.

## 8. What is left open

For dimension 10 the strict comparison in Theorem 3 excludes a neighborhood of the section families, including the equality examples in Section 6. For dimension 11 it excludes the stated families without claiming the optimal restricted value. No step forces a competing lattice to have one of these sections. In dimension 13 the projected minimum in Theorem 4 is constrained only when an $E_7$ section exists. Even then the displayed interval remains. These results do not prove that any of these three dimensions lies outside $\mathrm{OPT}_{\rm Latt}$, and they provide no threshold in dimension. Finiteness and its negation remain open.

The executable checks the finite arithmetic, including all boxes in Sections 4–5. It is not a formalization of the geometric arguments, the limiting density statements or the classical Hermite theorems. Its negative controls are tests of rejection, independent of the mathematical deductions.

