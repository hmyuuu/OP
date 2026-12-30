# Two bounds for foams containing unit balls

**PC-1624 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Write $Q_L=(-L/2,L/2)^3$, let $P$ denote whole-space De Giorgi perimeter, and take a partition $(E_i)$ of $\mathbb R^3$ up to null sets. Assume $P(E_i)<\infty$, $\operatorname{diam}(E_i)\le D<\infty$ for a common $D$ within the partition, and $B_i=B(c_i,1)\subset E_i$ up to null sets. Use

$$
 I_L=\{i:B_i\subset Q_L\},\qquad N_L=|I_L|,\qquad
 s(E)=\liminf_{L\to\infty}\frac{\sum_{i\in I_L}P(E_i\cap Q_L)}{N_L},
 \qquad \sigma=\inf_E s(E).
$$

Either convention for balls just tangent to the cube works in the arguments below. The obstacle centers are 2-separated, so every bounded region meets only finitely many cells by the diameter bound.

**Theorem.** For the [problem on the live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001624/),

$$
 15.607283309475 < \sigma < 16.949764163673 .
$$

The upper endpoint comes from a specific polyhedral tiling. Its mean is more than $0.007765836327$ below $16.95753$, the value for a modified Williams foam reported by personal communication in [the posing paper, §1, final paragraph](https://arxiv.org/pdf/1111.3092#page=4). No hypothesis on the precision, optimality or reproducibility of that earlier construction enters the bound.

The lower endpoint uses a published weighted kissing inequality. Section 5 also gives a weaker version independent of that input. Section 6 proves a quantitative reduction to bounded clusters. Neither endpoint identifies the infimum. It remains unknown here whether the infimum is attained and what geometries minimize the functional.

For context, the bound $24/\sqrt{3}$ in [the original Theorem 1.1](https://arxiv.org/pdf/1111.3092) assumes convexity. The [fixed-inradius periodic existence theorem, Theorem 3.2](https://arxiv.org/pdf/2407.07534) treats a lattice fundamental domain. The [parallelohedron result, Theorem 1.1](https://arxiv.org/pdf/2610.13975) treats convex translational tiles. The upper construction below uses unequal volumes and the lower argument allows all the cells in the question.

## 2. Upper bound by a four-position periodic construction

### 2.1. Geometry and choice of interfaces

Work first in a cube $C=[0,1]^3$ with obstacle radius $1/\sqrt 2$. Place four centers at

$$
 b_0=(0,0,0),\quad b_1=(1,1,0),\quad b_2=(1,0,1),\quad b_3=(0,1,1).
$$

The other four corners are $v_i=(1,1,1)-b_i$. Reflect the cube repeatedly in its faces, identifying pieces with the same physical center. The centers form the even-sum integer lattice. Multiplying every length by $\sqrt 2$ gives unit obstacles on the face-centered cubic packing.

Here is the geometric idea behind the data. In the ordinary Voronoi diagram, six cells meet at an octahedral hole $v_i$ in the reflected construction. Select one opposite pair of those cells to share a new face through the hole. In this cube the selected cell has index

$$
 (o_0,o_1,o_2,o_3)=(1,0,0,0).
$$

Its partner is its reflection across the wall through $v_i$ perpendicular to $b_{o_i}-v_i$. In particular, type 0 gains space at three holes and types 2 and 3 gain no such faces. The cost of enlarging type 0 is offset by the savings for the smaller cells. This asymmetry is central to this example.

The interior interfaces were found by deforming a triangular mesh, allowing its triple lines and central junction to move, minimizing area numerically with penalties for violations of the ball constraints, then symmetrizing under interchange of the first two coordinates and rounding. Only the final rational points and the finite rules below define the example. Numerical convergence and stationarity are irrelevant to its validity.

### 2.2. Exact construction from the embedded table

Use integer coordinates in units $1/H$ of the cube side, $H=10^6$. The table DATA in [verify_all.py](verify_all.py) is part of the construction. Each three-digit header $ijk$ gives the half of the interface between $j$ and $k$ near $v_i$, with $i,j,k$ distinct and $j<k$. Its 21 rows $R_2,\ldots,R_{22}$ have lengths $3,\ldots,23$. Each entry is an integer coordinate triple. The last row runs from the contact of balls $j,k$ to the common interior junction. Complete the seven stored patches to twelve by swapping the first two coordinates, permuting labels $2\leftrightarrow 3$, and sorting the last two labels of the header. The row order and the order of points within rows are unchanged. The checker verifies agreement for fixed patches.

Build triangular bases by the following rules, using indices starting at zero.

1. For consecutive rows $R,S$ of lengths $l,l+1$, include $(R_h,S_h,S_{h+1})$ for $0\le h<l$. Also include $(R_h,S_{h+1},R_{h+1})$ if $h+1<l$ and $R_h\ne R_{h+1}$. Give each of these bases both labels $j,k$.
2. If $o_i\in\{j,k\}$, include $(H v_i,(R_2)_h,(R_2)_{h+1})$ for $h=0,1$ with the single label $o_i$. These lie on a cube wall.
3. For every label $a$ on a base, take the tetrahedron joining the base to $H b_a$. Label it $a$. The part of cell $a$ in $C$ is the union of the tetrahedra carrying that label, expressed back in cube units.

The following facts are exact outputs or acceptance conditions of the functions patches, triangles and upper. They suffice even without any geometric assumptions about the starting mesh.

| Quantity | Verified value |
|---|---:|
| Two-label bases | 5,752 |
| One-label bases | 16 |
| Nondegenerate tetrahedra | 11,520 |
| Distinct paired interior facets | 22,780 |
| Single facets in cube walls | 520 |
| Sum of absolute tetrahedron determinants | $6H^3$ |
| Ball versus base distance tests | 23,072 |

### 2.3. Why the finite tests certify a tiling

Every vertex belongs to the closed cube. For each tetrahedron the absolute determinant is positive. Group its four facets by the unordered triple of vertices, recording the label, whether the facet is the base, and the sign of the determinant against the opposite vertex in a common ordering. Every facet away from the cube walls occurs twice with opposite signs. Both occurrences are bases with different labels or both are sides with the same label. Every facet on a wall occurs once. The wall base count equals the single-label count. In fact a two-label base cannot be on a wall, by the incidence count.

To see why this rules out holes and overlaps, sum the characteristic functions of all tetrahedra in $C$. In the open cube its distributional derivative vanishes by cancellation of all interior facet measures. Hence the sum is constant almost everywhere by connectedness. Its integral is 1 by the determinant sum in cube units. It follows that the tetrahedra have multiplicity exactly one almost everywhere. Being a finite closed union, they also cover the entire closed cube. This argument avoids assuming in advance that the surface mesh is embedded.

Reflection matches the wall subdivisions exactly. An unpaired side facet contains its apex in the wall, so on reflection the cell center stays the same. A wall base has apex off that wall by nondegeneracy and separates two distinct reflected centers. Interior base pairs separate different centers as well. Thus the cell boundaries that contribute perimeter are precisely the bases, with edges and vertices negligible. Each cell is contained in the eight cubes incident to its center. Its scaled diameter is at most $2\sqrt 6$. All pieces have finite perimeter.

### 2.4. Ball containment

For each base $[a,b,c]$ and each of the four centers $p$ in grid units, the checker proves

$$
 \operatorname{dist}(p,[a,b,c])^2\ge H^2/2.
$$

Here are the details of the integer test. Let $u=b-a$, $v=c-a$, $w=p-a$, $n=u\times v$, $d=n\cdot n>0$ and $R^2=H^2/2$. If $(n\cdot w)^2\ge R^2d$ even the full plane is clear. Otherwise the orthogonal projection has coordinates
$((w\times v)\cdot n,(u\times w)\cdot n)/d$ in basis $u,v$ from $a$. If both coordinates are nonnegative and their sum is at most one, reject. For a projection outside the triangle the closest point is on an edge. Check the vertices and for each edge starting at $q$ with vector $e$ check

$$
 (|p-q|^2-R^2)|e|^2\ \ge\ ((p-q)\cdot e)^2
$$

whenever $0<(p-q)\cdot e<|e|^2$. This exhausts all locations of a closest point.

The intersection of the open ball with the open cube is connected and contains points of a positive-volume tetrahedron with the appropriate apex arbitrarily close to that apex. No label-changing interface meets the intersection. Equivalently, the derivative of that label's indicator vanishes there by the facet test. Hence this entire octant belongs to the correct cell up to null sets. Reflection fills all eight octants. Closure gives closed-ball containment for the closed polyhedral representatives.

As usual a partition may share null boundaries. If disjoint representatives containing **closed** balls are required pointwise, dilate the whole construction by any factor $1+\epsilon$ after scaling and keep the radius equal to one. Now every designated closed ball has clearance, and ties elsewhere can be assigned measurably. The means converge to the stated one from above, giving the same upper bound on the infimum. For example $\epsilon=10^{-12}$ still beats $16.94977$.

### 2.5. Perimeters and the mean

For a base with grid normal $n$ as above, its area in the final scaled cube is $|n|/H^2$, since the length scale $\sqrt 2$ cancels the triangle area factor $1/2$ after squaring. The perimeter of a type $j$ cell is therefore

$$
 P_j=\frac{8}{H^2}\sum_{\text{bases carrying }j}|n|.
$$

Each summand counts the side of an interface belonging to this cell. In particular a new wall base belongs to only one label in the cube and the adjacent cube accounts for its partner. For $M=10^{12}$ the checker takes $h=\lfloor\sqrt{M^2(n\cdot n)}\rfloor$ by integer square root and encloses $|n|$ between $h/M$ and $(h+1)/M$. All subsequent sums are rational.

| Type | Fraction of one cube, truncated | Enclosure for full cell perimeter |
|---|---:|---:|
| 0 | 0.284470487108 | $[19.076954684,19.076954685]$ |
| 1 | 0.249821704799 | $[16.937134618,16.937134619]$ |
| 2 | 0.232853904045 | $[15.892483675,15.892483676]$ |
| 3 | 0.232853904045 | $[15.892483675,15.892483676]$ |

The full volume of a cell is its fraction times $16\sqrt 2$. Each parity class occurs once per period cube of side $2\sqrt 2$. The count for each class in $I_L$ is $L^3/(2\sqrt 2)^3+O(L^2)$. Only $O(L^2)$ cells near the boundary can be clipped, and their clipped perimeters are uniformly bounded. For example, intersecting each tetrahedron with a cube gives a convex polyhedron with at most ten faces of uniformly bounded diameter, and the number of tetrahedra per cell is bounded. Consequently the limit exists, with

$$
 16.949764163672\ \le\ \frac14\sum_{j=0}^3P_j
 \ <\ 16.949764163673 .
$$

The checker uses the unrounded sums to obtain this interval. Its upper endpoint is a strict bound because the upper estimates for each radical are strict.

## 3. Passing between tilings and finite clusters

For a finite family of disjoint bounded finite-perimeter chambers $F_1,\ldots,F_N$, each containing a designated unit ball, write $U=\bigcup F_i$ and

$$
 \mathcal E(F)=\sum_i P(F_i)+P(U).
$$

Here and below disjointness and containment are up to null sets unless otherwise specified. The exterior is one additional uncharged label in the count of balls, but its perimeter is included. Thus every interface costs twice its area, exactly as in the tiling. Let $\tau$ be the infimum of $\mathcal E(F)/N$ over such families with $N\ge1$.

**Proposition.** The unrestricted infimum $\sigma$, the infimum for cubic-periodic tilings with any finite number of cells per period and $\tau$ coincide.

First fix a tiling. All of the smaller cube $Q_s$, $s=L-2(D+2)>0$, is covered almost everywhere by the cells in $I_L$, since the center for a point of a cell is at distance at most $D$ from the point. In particular
$N_L\ge s^3/|B(0,D)|$. Intersect the counted cells with $Q_s$, initially keeping even the pieces whose balls are lost. For $A_i=E_i\cap Q_L$ one has

$$
 \sum_{i\in I_L}P(A_i\cap Q_s)
 \le \sum_{i\in I_L} P(A_i)+6s^2.
$$

Indeed, multiply the indicators by a common Lipschitz cutoff rising linearly from 0 to 1 over an inner layer of width $\eta$ in $Q_s$. The product rule for variation, $\sum 1_{A_i}\le1$ and lower semicontinuity give the claim as $\eta\downarrow0$, since the integral of the cutoff gradient norm tends to $6s^2$. The exterior term is now $6s^2$ as well. Remove every piece whose ball is not inside $Q_s$. This can only lower $\mathcal E$, since removing a piece $F$ raises the perimeter of the union by at most $P(F)$ by the triangle inequality for variation. At most $O_D(L^2)$ counted centers are lost, by disjoint unit balls in a shell of bounded thickness. Therefore

$$
 \tau (N_L-O_D(L^2))\le
 \sum_{i\in I_L} P(E_i\cap Q_L)+12s^2 .
$$

Division by $N_L$ and the lower limit prove $\tau\le s(E)$. In particular no uniform bound on the individual perimeters of the boundary cells has been used.

Conversely place a fixed finite cluster strictly inside a cube of side $b$ with space for a separate unit ball in its complement. Make $m^3$ translated copies in a cube of side $mb$, one per small cube. Use **one** further cell for all the leftover space in the large cube, with one designated ball there. Repeat the large cube periodically, with a distinct leftover cell in each translate. The diameter bound is finite for each $m$ and disconnected chambers are allowed. The mean is

$$
 \frac{m^3\mathcal E(F)+6m^2 b^2}{m^3 N+1}.
$$

The $6m^2b^2$ is the entire outer surface of the large cube. The union of the copied chambers stays away from its boundary. To justify this mean for general finite-perimeter pieces, there are finitely many types per period, and each clipped perimeter is uniformly bounded for fixed $m$. For a cell in a ball of fixed radius, the same cutoff proof as above bounds the extra variation from the six clipping planes by six disk areas of that radius. The boundary cells are again only $O(L^2)$ among $\Theta(L^3)$. Let $m$ grow. This proves the proposition since every periodic example used is admissible. If pointwise disjointness and closed balls are required, first dilate with arbitrarily small slack and choose representatives, as in §2.4.

## 4. A pairwise bound for radial vector fields

The aim is to pay for the flux out of each ball by the interfaces. A single field bounded by one would give only $4\pi$. An interface between two chambers pays twice, and only the difference of their fields crosses it in the signed flux sum. This allows a larger field in directions with no close neighbor.

### 4.1. The profile

Use exact constants
$$
 t_0=\frac{663}{5000},\qquad f(t)=1+3t+\frac{14}{5}t^2-22t^3,\qquad
 A=f(t_0)=1.395739300528,
$$
$$
 g(t)=
 \begin{cases}
 A-f(t)&0\le t\le t_0,\\
 0&t_0<t\le 2 ,
 \end{cases}
 \qquad
 L(h)=\max\left(0,\frac{1.26-h}{0.26}\right)\quad(h\ge1).
$$

The derivative $f'$ is concave and positive at both ends of $[0,t_0]$, so $g$ is nonnegative and Lipschitz. Put $t_*=(1.52^2-1)/4=0.3276$. On $[t_0,t_*]$, $f''<0$ and $f(t_*)\ge A$, so $f\ge A$ there. In particular $A-g(t)\le f(t)$ on $[0,t_*]$.

For a finite cluster with centers $c_i$ define $d_{ij}=|c_j-c_i|\ge2$, $e_{ij}=(c_j-c_i)/d_{ij}$, and for $u\in S^2$ set

$$
 a_i(u)=A-\max_{j\ne i} L(d_{ij}/2)\,g(1-u\cdot e_{ij}).
$$

The empty maximum is zero. These angular functions are Lipschitz and take values in $[1,A]$. For $x=c_i+r u$ define

$$
 X_i(x)=
 \begin{cases}
 r\,a_i(u)u & 0<r\le 1,\\
 r^{-2}a_i(u)u & r\ge 1,
 \end{cases}
 \qquad X_i(c_i)=0 .
$$

The homogeneous extension inside is Lipschitz even at the center, by bounding the angular difference times the smaller radius by twice the Cartesian distance. The two formulas agree on the sphere. Radial differentiation, or integration by parts along rays, gives $\operatorname{div}X_i=3a_i(u)$ inside the ball and zero outside it, almost everywhere, without a singular measure at $r=1$.

### 4.2. Pair lemma

**Lemma.** At a point exterior to both open balls,
$|X_i(x)-X_j(x)|\le2$.

Put $r=|x-c_i|$, $s=|x-c_j|$, $d=d_{ij}$. For $r+s\ge2.52$, $r,s\ge1$ imply
$$
 |X_i-X_j|\le A(r^{-2}+s^{-2})
 \le A(1+1/1.52^2)<2.
$$
Indeed at fixed sum the convex function on the left of the second bound is largest at an endpoint, and that maximum decreases with the sum.

It remains to take $2\le d\le r+s\le2.52$. The angular arguments for the two rays are
$$
 t=\frac{s^2-(r-d)^2}{2dr},\qquad
 t'=\frac{r^2-(s-d)^2}{2ds}.
$$
They are nonnegative by the triangle inequalities. To bound $t$, write $1-t=(r^2+d^2-s^2)/(2dr)$. This increases with $d\ge2$ because $d^2>r^2-s^2$. At $d=2$ and fixed $r$ take $s=2.52-r$ to maximize $t$. This gives
$$
 t\le \frac{(2.52-r)^2-(r-2)^2}{4r}
 =\frac{0.52(4.52-2r)}{4r}\le t_*.
$$
By symmetry the same bound holds for $t'$.

Write $w=(d-2)/0.52$. The field magnitudes are bounded respectively by
$$
 x_1=\frac{1+(A-1)w+(1-w)(f(t)-1)}{r^2},
 \qquad x_2=\frac{1+(A-1)w+(1-w)(f(t')-1)}{s^2}.
$$
Indeed retaining only the other center in each maximum gives an upper estimate, then $A-g\le f$ applies. The squared norm of the difference, evaluated at the actual magnitudes, has cross coefficient $(d^2-r^2-s^2)/(rs)$ by the cosine law. It is positive here since $r^2+s^2\le 1+1.52^2<4$. Hence it suffices to prove
$$
 x_1^2+x_2^2+\frac{d^2-r^2-s^2}{rs}\,x_1x_2\le4. \tag{1}
$$

### 4.3. Exact coefficient certificate for (1)

By symmetry take $r\ge s$. Introduce four nonnegative variables $U,X,Y,Z$ whose sum $T$ is positive. Define
$$
 R=25T+13(X+Y),\quad S=25T+13Z,\quad D'=50T+13W,
 \qquad W=Y\ \text{or}\ W=Y+Z.
$$
Set $(r,s,d)=(R,S,D')/(25T)$ so $w=W/T$. This substitution covers the whole required domain. In fact set
$p=(r-1)/0.52$, $q=(s-1)/0.52$. Then $0\le q\le p$, $0\le w\le p+q\le1$. Take $T=1$, $Z=q$, $U=1-p-q$. If $w\le p$ use $Y=w$, $W=Y$. Otherwise use $Y=w-q$, $W=Y+Z$. In both cases $X=p-Y\ge0$.

Let $B$ be the least common multiple of the denominators of $A$ and $14/5$. Define $N=S^2-(R-D')^2$, $M=2D'R$ and
$$
 J(R,S)=625T\left[
  (BT+B(A-1)W)M^3+
  (T-W)\left(3BNM^2+\frac{14B}{5}N^2 M-22BN^3\right)
 \right].
$$

With $a=J(R,S)$ and $b=J(S,R)$, direct substitution using $t=N/M$ gives
$x_1=a/[B(2D')^3R^5]$, $x_2=b/[B(2D')^3 S^5]$.
The positive denominator $B^2(2D')^6 R^{10}S^{10}$ times the slack of (1) is

$$
 4 B^2(2D')^6 R^{10} S^{10}
 -a^2 S^{10}-b^2 R^{10}
 -ab\big((D')^2-R^2-S^2\big) R^4 S^4. \tag{2}
$$

This homogeneous polynomial of degree 26 is coefficientwise nonnegative in both cases. Here are the complete zero lists in exponent order $(U,X,Y,Z)$.

| $W$ | Positive coefficients | Zero exponents |
|---|---:|---|
| $Y$ | 3,651 | $(26,0,0,0),(25,1,0,0),(25,0,0,1)$ |
| $Y+Z$ | 3,652 | $(26,0,0,0),(25,1,0,0)$ |

This is a finite computer-assisted step. The function pair expands (2) by exact integer convolution, starting with the four monomials of degree one. Addition adds coefficients at identical exponent tuples. Multiplication adds the product of coefficients into the entry indexed by the sum of exponents. The code checks the total degree of each entry, checks that all $\binom{29}{3}=3654$ entries are present and tests their minimum. Thus the check includes the boundary of both parameter regions. Nonnegativity proves (1) and the pair lemma.

## 5. Paying for flux by perimeter

### 5.1. Finite-perimeter argument

For clarity, the standard geometric measure theory inputs are compactness and lower semicontinuity for bounded sets of uniformly bounded perimeter, the Euclidean isoperimetric inequality, and the representation of the perimeter measure on the reduced boundary with half-space blow-up. See [Sets of Finite Perimeter and Geometric Variational Problems, §§12.1, 12.4 and chapters 14–16](https://cvgmt.sns.it/media/doc/paper/1880/Maggi_extract.pdf). We spell out how the interface rule follows here.

Add the exterior $F_0=\mathbb R^3\setminus U$ to the finite cluster, with field $X_0=0$. The distributional derivatives of the indicators sum to zero. Their densities with respect to surface measure on the union of reduced boundaries are minus the outward unit normals on each reduced boundary and zero elsewhere. At almost every such point at least two of these normals occur, by cancellation. At most two can occur, since each corresponding set has density $1/2$ there and the sets are disjoint. Thus the normals pair with opposite signs, and $\mathcal E$ counts every interface twice. The total area of interfaces incident to the exterior is $P(U)$.

Every interface lies outside the open designated balls up to surface-null sets, since the chamber indicators are constant almost everywhere in each open ball. Gauss–Green on the bounded chambers gives
$$
 \int_{\partial^* F_i} X_i\cdot\nu_i\,d\mathcal H^2
 =\int_{F_i}\operatorname{div}X_i
 =\int_{S^2} a_i(u)\,d\omega(u).
$$
The last identity uses $\int_0^1 3r^2\,dr=1$. The Lipschitz fields may be cut off outside a neighborhood of the bounded cluster and mollified. Uniform convergence of the fields and local $L^1$ convergence of their divergences justify this version of Gauss–Green directly from the perimeter measure formula.

On summing, the signed contribution per unit interior area is at most $|X_i-X_j|\le2$. On exterior interfaces it is at most $A$. Consequently
$$
 \mathcal E(F)\ge
 \sum_{i=1}^N\int_{S^2} a_i\,d\omega +(2-A)P(U). \tag{3}
$$
There is no assumption that a chamber is star-shaped about its ball, that its volume is prescribed, or that its interfaces are smooth.

### 5.2. Integrating the angular loss

Put
$$
 G=\int_0^{t_0}(A-f(t))\,dt
  =(A-1)t_0-\frac32t_0^2-\frac{14}{15}t_0^3+\frac{22}{4}t_0^4
  =\frac{32031491053887}{1250000000000000}.
$$
For fixed $e\in S^2$, integration of $g(1-u\cdot e)$ over the sphere gives $2\pi G$ by the surface area element in polar coordinates. Bounding a maximum of nonnegative terms by their sum gives
$$
 \int_{S^2}a_i\,d\omega\ \ge\ 4\pi A-2\pi G m_i,\qquad
 m_i=\sum_{j\ne i} L(d_{ij}/2).
$$

The non-elementary packing input is the **local annulus inequality** in [Remark 4, equation (L12)](https://arxiv.org/pdf/1110.0402#page=5), also stated in [A formal proof of the Kepler conjecture, §4.2, equation (1)](https://arxiv.org/pdf/1501.02155#page=6). For a finite set of mutually 2-separated points in the closed annulus of radii 2 and 2.52 about the origin it bounds the sum of $L(|v|/2)$ by 12. The vectors $c_j-c_i$ within that annulus satisfy exactly these hypotheses. Omitted terms vanish. We use this published result externally and do not reverify it.

Combining with (3) yields the stronger finite inequality
$$
 \mathcal E(F)\ge
 4\pi(A-6G)N + 2\pi G\sum_i(12-m_i)+(2-A)P(U). \tag{4}
$$
In particular $P(U)\ge4\pi N^{2/3}$ by the isoperimetric inequality and $|U|\ge4\pi N/3$. By §3, $\sigma\ge4\pi(A-6G)$. The exact rational enclosure of this last constant is
$$
 15.607283309475 < 4\pi(A-6G) < 15.607283309476 .
$$
For the enclosure the code uses $\pi=16\arctan(1/5)-4\arctan(1/239)$ and the alternating sums of 16 and 17 terms. The identity follows by applying the tangent doubling formula twice, giving $\tan(4\arctan(1/5))=120/119$, then subtracting $\arctan(1/239)$ to obtain an angle in $(0,\pi/2)$ with tangent one.

### 5.3. An elementary packing alternative

Here is a version free of the computer-assisted packing theorem. About the direction of each neighboring center at distance $2r$, $1\le r\le1.26$, take a spherical cap of angular radius
$$
 \alpha(L(r)),\qquad \alpha(z)=\arccos(1-kz),\qquad k=1-\sqrt3/2 .
$$
The interiors are disjoint. Indeed the angle $\theta$ between two directions with half-distances $r,s$ has
$$
 \cos\theta\le \frac{r^2+s^2-1}{2rs}
 \le \tfrac12+\tfrac12(r+s-2)=\tfrac12+0.26(1-m),
 \qquad m=\tfrac12(L(r)+L(s)).
$$
The second inequality follows by increasing each coordinate from 1, since the partial derivative in $r$ is $(1+(1-s^2)/r^2)/(2s)\le1/2$ and the other is symmetric. The function $\alpha$ is concave on $[0,1]$. Thus the two radii sum to at most $2\alpha(m)$. The convex quadratic
$$
 \cos(2\alpha(m))=1-4km+2k^2m^2
 \ge \tfrac12+4k(1-k)(1-m)
$$
lies above its tangent at 1. Since $4k(1-k)>2k>0.26$, the radii sum to at most $\theta$, as claimed. Each cap has area $2\pi k L(r)$, giving $m_i\le 2/k=8+4\sqrt3$. Substituting in (3) gives
$$
 \sigma\ge4\pi\big(A-(4+2\sqrt3)G\big)>15.135819644878.
$$
The last inequality uses the rational upper bound $1.73205081$ on $\sqrt3$, verified by squaring.

## 6. Quantitative bounded-cluster approximation

The periodic reduction in §3 can be made uniform even when near-optimal tilings are allowed arbitrarily large diameter bounds. Let $b(\ell)$ be the minimum of $\mathcal E(F)/N$ for clusters supported in a closed cube of side $\ell\ge2$, still counting the entire exterior interface. There are at most $3\ell^3/(4\pi)$ chambers. A minimum exists. In a minimizing sequence we can fix the number of chambers along a subsequence, pass to limits of the centers and use $L^1$ compactness for each chamber. Disjointness and support persist, and the balls converge in $L^1$ too, preserving containment. Lower semicontinuity applies to all chambers and their union, whose indicator is the sum.

**Proposition.** For $T>17$ and $\ell>2$,
$$
 \sigma\le b(\ell)\le
 \sigma\,\frac{1+2\sqrt T/(\sqrt\pi\,\ell)}
 {(1-17/T)(1-2/\ell)^3}. \tag{5}
$$
In particular $b(\ell)-\sigma=O(\ell^{-2/3})$ by taking $T=\ell^{2/3}$ for sufficiently large $\ell$.

Take any finite cluster of cost $\mathcal E=aN$ with $a<17$, available arbitrarily close to $\sigma$ by §§2–3. Remove the chambers with perimeter larger than $T$. At least $N(1-17/T)$ chambers remain, and the cost does not increase by the deletion argument of §3. For the remaining union $V$ the isoperimetric inequality gives
$$
 |V|\le\frac{1}{6\sqrt\pi}\sum_{\rm retained} P(F_i)^{3/2}
 \le \frac{\sqrt T}{6\sqrt\pi}\,\mathcal E.
$$

Cut by a cubic grid of side $\ell$ with offset uniform modulo $\ell$ in each coordinate. First keep all nonempty pieces as separate chambers in their respective cubes, including pieces with no ball. Over all cubes the expected total cost is at most $\mathcal E+12|V|/\ell$. To see the coefficient, apply the inner cutoff of §3 separately in each cube to the chambers and once to the union. The sum of the original variation terms is bounded by the retained cost. The two cutoff errors together are bounded by twice the integral on $V$ of the gradient norm of the cutoff in the cube of each point. Its expected norm at any point is
$$
 \frac{1-(1-2\eta/\ell)^3}{\eta}\ \longrightarrow\ \frac6\ell
$$
as the layer width $\eta$ goes to zero. Lower semicontinuity and Fatou's lemma give the asserted bound. Only finitely many cubes can meet the bounded cluster for any offset.

Now delete all pieces without an entire designated ball inside the same cube. Again the costs cannot increase. The expected total count is at least $N(1-17/T)(1-2/\ell)^3$ because the distance of each center from all grid planes must be at least 1. Every cube with a positive count has cost at least $b(\ell)$ times that count. Sum and take expectations, using zero for empty cubes. Substituting the volume bound gives
$$
 b(\ell)N(1-17/T)(1-2/\ell)^3
 \le \mathcal E+12|V|/\ell
 \le aN\left(1+\frac{2\sqrt T}{\sqrt\pi\,\ell}\right).
$$
Divide by the count bound and let $a$ tend to $\sigma$. The lower estimate follows from §3.

This supplies finite-domain variational problems with explicit approximation error. The number of chambers is bounded at each size, but their shapes still range over finite-perimeter sets. Formula (5) does not compute those minima or establish attainment for an infinite tiling with a single finite diameter bound.

## 7. Verification boundary

The [standalone checker](verify_all.py) reconstructs the geometry from its own integer table, performs the distance, facet, volume and radical tests of §2, expands the pair polynomials of §4 and encloses the constants of §5. It checks nine negative controls, including a one-grid-step displacement of a contact point, missing or duplicated bases and invalid polynomial profiles. The [recorded stdout](verification_output.txt) is the result of the command in [README.md](README.md).

The finite certificates are exact. The continuum deductions, the standard finite-perimeter results and the external annulus theorem are mathematical inputs to be reviewed independently. This is a partial solution with an explicit improved competitor and a universal lower bound. There is no optimality or uniqueness claim for the constructed mesh.
