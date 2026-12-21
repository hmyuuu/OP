# How many regular tetrahedra can share a vertex? A sharp bound with triangular enclosures

## Result and scope

Let $T(q)$ be the equilateral spherical triangle of side $\arccos q$ on the unit sphere. Write $T=T(1/2)$. A **tile** here is a closed geodesically convex polygon in an open hemisphere, with positive area and redundant collinear vertices suppressed. A tiling covers the sphere with disjoint tile interiors. An **enclosure** of a packing is a tiling with one tile per piece, each containing its assigned piece. The pieces may be rotated independently in the tiles. A tile corner can lie in the relative interior of another tile's side unless the tiling is specified to be edge-to-edge.

**Theorem 1.** The exact maximum for copies of $T$ admitting an enclosure by triangles is **20**. This holds even if the tiles need only contain copies of $T(0.5102)$, of side between $59.3228^\circ$ and $59.3229^\circ$. For $T(0.5249)$, of side between $58.3384^\circ$ and $58.3385^\circ$, the triangular enclosure bound is **21**.

**Consequence for arbitrary packings.** Assign the pieces of any hypothetical 21- or 22-piece packing bijectively to the cells of any triangular tiling of the same size. For 21 pieces at least one spherical vertex must lie more than $0.238^\circ$ outside its assigned tile. For 22 pieces the corresponding distance exceeds $0.581^\circ$. This allows the tiling and assignment to be chosen after seeing the packing.

**Theorem 2.** At side $60^\circ$ the following extra restrictions hold.

* In an enclosure of 22 pieces, at least **three** tiles must be nontriangular, even allowing corners on sides.
* In an edge-to-edge enclosure of 21 pieces, at least **two** tiles must be nontriangular.
* In any packing, suppose six pieces can be separately enlarged to convex tiles meeting at a common corner, leaving the other pieces unchanged and preserving disjoint interiors. Then the count is at most **20**. The same conclusion holds if a seventh or further piece is also incident at that point. For a half-plane of directions at a point occupied by three such corners, the bound is **21**. These local statements require no tiling of the rest of the sphere.

The third statement follows from a sharp lower bound on the area needed to reduce a corner angle. There is also a quantitative overlap version below. No enclosure hypothesis is part of the original problem. In particular the arguments do **not** exclude general packings of 21 or 22, or prove that every packing has one of the enclosures excluded here.

### Comparison with the problem and sources

A tetrahedron with a vertex at the origin gives $T$ by radial projection. Conversely, three unit vertices of $T$ have mutual dot product $1/2$, so with the origin they give a regular tetrahedron. An interior direction common to two cones gives shared interior points sufficiently near the origin. Boundary contacts are permitted throughout.

The [proposal for PC-90498](https://github.com/OpenRSI-Foundation/physics-commons/issues/3742) gives $20\le M\le22$. The [paper of de Oliveira Filho, Spomer and Vallentin](https://arxiv.org/abs/2604.21451), Figure 1, Table 2 and p. 36, gives the icosahedral lower bound and reports a degree-20 numerical upper bound of about $22.512$. [Hass and Schlafly](https://arxiv.org/abs/2612.01131), p. 2, list the same three possibilities. [Torquato and Jiao](https://doi.org/10.1103/PhysRevE.81.041310), Figure 5(b), discuss the 20-piece cluster. The lower bound used here is that known construction. The improvements here are conditional integer upper bounds, a quantitative extension to smaller triangles, and local restrictions. The unrestricted integer bounds remain $20\le M\le22$.

## 1. Geometry and the lower bound

We use the spherical cosine law and spherical excess. For clarity, the cosine law follows by taking dot products of the two unit tangent directions at a vertex. A lune of angle $b$ has area $2b$ by rotational symmetry. For three great circles bounding a triangle, the three lunes containing it count the triangle three times and each of its three edge neighbors once. The triangle and those neighbors have area $2\pi$ by antipodal pairing. This gives area equal to the angle sum minus $\pi$. Triangulation gives the polygon formula.

Use radians and $1/2\le q\le0.5249$. Put

```math
 \alpha=\arccos\frac{q}{1+q},\quad L=\pi-\alpha,\quad
 A=3\alpha-\pi,\quad h=2\pi-5\alpha,\quad G_n=4\pi-nA.
```

Here $\alpha$ and $A$ are the angle and area of $T(q)$. For $q=1/2$ we have $`G_{22}>0>G_{23}`$. Thus area alone gives the general upper bound 22.

For the lower bound put poles at the north and south poles of the sphere. Use five points $U_i$ at height $1/\sqrt5$, longitude $2\pi i/5$, and five $D_i$ at height $-1/\sqrt5$, longitude $(2i+1)\pi/5$, with indices modulo 5. Call the poles $P,Q$, respectively. Join pairs with dot product $1/\sqrt5$. The cyclic neighbor lists, up to a simultaneous reversal, are

```math
\begin{array}{c|l}
 P&U_0,U_1,U_2,U_3,U_4\\
 Q&D_4,D_3,D_2,D_1,D_0\\
 U_i&P,U_{i-1},D_{i-1},D_i,U_{i+1}\\
 D_i&U_i,D_{i-1},Q,D_{i+1},U_{i+1}.
\end{array}
```

These follow from $\cos(2\pi/5)=(\sqrt5-1)/4$. Each of the 20 mutually adjacent triples is a supporting face. Its vector sum has dot product $1+2/\sqrt5$ on the triple and at most $3/\sqrt5$ elsewhere. They exhaust the faces since a convex polyhedron with 12 vertices has at most 20 faces by Euler's formula. The origin is interior by antipodal symmetry and full dimension. Radial projection therefore gives an edge-to-edge tiling. In each face move the three vertices equal distances toward the normalized vector sum along their geodesics. The common side length varies continuously from $\arccos(1/\sqrt5)$ to 0, so all sizes used here fit. The entire smaller triangle stays inside by convexity.

## 2. The cost of small angles

For a convex spherical polygon $K$, take its polar

```math
 K^*=\{x\in S^2:x\cdot y\le0\ \text{for every }y\in K\}.
```

Its vertices are the outward unit normals of the sides, in cyclic order. Indeed the inequalities from the vertices suffice by positive linear combination, and a vertex of the polar makes two adjacent inequalities tight. At a corner of angle $\beta$ the two normals subtend $\pi-\beta$ in the tangent plane. The same correspondence in reverse gives $`K^{**}=K`$ and

```math
 \mathrm{per}(K^*)=2\pi-|K|,
```

where $|K|$ denotes area. In particular, if $K\supset T(q)$, then $`K^*`$ lies in an equilateral triangle $`D=T(q)^*`$ of side $L$ and angle $\pi-\arccos q$.

Define $c(y)$ for $0\le y\le L$ by

```math
 \cos c(y)=\cos L\cos y-q\sin L\sin y
          =-d\cos(y-L/2),\qquad d=\sqrt{2q^2/(1+q)} .
```

Let $w=\arccos d$. On the first half interval $c$ increases from $L$ to $\pi-w$. There $c'(0)=q$ and $`c''=\cot c\,(1-(c')^2)<0`$, since $`c>\pi/2`$ and $`|c'|<1`$ by differentiation of the cosine formula. Write

```math
 g(x)=y-x \quad\text{where}\quad c(y)=L+x,\quad 0\le y\le L/2 .
```

This defines an increasing convex function on $[0,\alpha-w]$ with $g(0)=0$ and $g(x)\ge(1/q-1)x$.

**Angle lemma.** For any tile $K\supset T(q)$ with angles $\beta_i$,

```math
 \beta_i\ge w,\qquad
 |K|-A\ \ge\ \sum_i g\big((\alpha-\beta_i)_+\big),\qquad z_+=\max(z,0).
 \tag{1}
```

First consider a chord between two points of the boundary of $D$. If the points lie on distinct sides, let $u,v\in[0,L]$ be their distances to the shared vertex and put $s=u+v$. The chord length $l$ satisfies

```math
 \cos l=\tfrac{1+q}{2}\cos s+\tfrac{1-q}{2}\cos(u-v).
```

For $s\le L$, $l\le s\le L$. For $s\ge L$ the greatest possible $|u-v|$ is $2L-s$, so $l\le c(s-L)$. Thus $l\le\pi-w$. This is also the diameter bound for all of $D$, since any segment can be extended to a boundary chord. When $`l>L`$, the symmetry $c(L-y)=c(y)$ gives

```math
 \min(s,3L-s)\ \ge\ L+c^{-1}(l)
                    =l+g(l-L)
```

using the first-half inverse. A chord of length at most $L$, including one on a side, is no longer than either boundary path. Consequently the function $F(l)=l+g((l-L)_+)$ is bounded by the length of either boundary path. Summing gives $\sum F(l_i)\le3L$ for any polygon inscribed in the boundary.

Here is a justification for polygons with interior vertices. Among polygons contained in $D$, containing the given positive-area polygon $`K^*`$, and with at most as many vertices as $`K^*`$, maximize $\sum F(l_i)$. A maximum exists. Indeed take a maximizing sequence, fix the vertex count on a subsequence and pass to limits of its cyclic vertex lists in compact $D$. Central projection onto a plane in a hemisphere chart turns the polygons into ordinary convex polygons. The limit still contains $`K^*`$, and repeated vertices can be removed. Suppressing straight vertices only increases or preserves the sum since convex $F$ with $F(0)=0$ is superadditive within its domain. If a true vertex is interior to $D$, move it a small distance along its outward angle bisector. The polygon stays convex and contains the previous one, since the old vertex lies in the triangle of the new vertex and its neighbors. Each adjacent length has positive derivative $\cos(\beta/2)$ for interior angle $`\beta<\pi`$ at the moving vertex, by the cosine law. This contradicts maximality. The boundary result thus applies to the maximum. Using $`l_i=\pi-\beta_i`$ for the original polar now proves (1).

The one-angle cost is sharp. In $D$ take a chord joining the far endpoint of one incident side to a point at distance $y\le L/2$ on the other. Keep the triangle obtained by cutting off the boundary path of length $L+y$. Its perimeter loss is $L+y-c(y)=g(c(y)-L)$, and its other sides have length at most $L$. Taking the polar gives equality.

## 3. Local consequences and the triangular tiling theorem

Set $B=g(\alpha-\pi/3)$. If $k$ tile corners fill angle $b$, with $b/k\le\pi/3$, their contributions to (1) sum to at least $kB$ by convexity. Contributions at different vertices can be added even if a tile is used repeatedly. For the values of $q$ below, $`w>\pi/4`$. In particular, at a point with a flat tile, at most three other corners fit, and three cost at least $3B$. Six or more corners without a flat tile cost at least $6B$.

At $q=1/2$, $B=2\pi/3-3\alpha/2$, as one checks by putting $y=\pi/3-\alpha/2$ in the chord formula. Thus $`6B>G_{21}`$ and $`3B>G_{22}`$. This proves the local statements of Theorem 2. Six equal-angle extremizers can be placed in the six consecutive $60^\circ$ lunes about a point, so the local area cost itself is attained. Each lies in its corresponding lune by the two supporting sides at its corner.

More generally, in an arbitrary packing, enlarge six pieces to convex polygons with a common corner and interior-disjoint angular sectors there, keeping the other pieces unchanged. If $m(x)$ is the resulting multiplicity, then

```math
 \int_{S^2}(m(x)-1)_+\,dx\ \ge\ 6B-G_n .
```

This follows by subtracting the area of the union from the sum of areas. Thus even allowing overlap with the remaining pieces costs over $0.498$ steradians of multiplicity excess for $n\ge21$. For three corners in a half-plane the analogous lower bound is $`3B-G_n>0.305`$ for $n=22$.

Now take a tiling by $n$ triangular tiles containing $T(q)$. At a tiling vertex either all incident tiles have corners or one is flat there. Insert all such vertices in the edge graph. Let $t$ count the flat incidences. The graph has $2E=3n+t$ and $V=2+(n+t)/2$ by Euler's formula. The graph is connected since the sphere is tiled by disks. A vertex cannot have two flat incidences and a corner, so the flat incidences are at distinct vertices.

Suppose $`G_n<6B`$. Every vertex without a flat tile has at most five corners. If $z$ flat vertices have three corners each, then $z\le1$, and

```math
 3n\le 5(V-t)+2t+z,\qquad z\ge(n-20+t)/2. \tag{2}
```

This rules out $n\ge22$, since $z\le t$. For $n=21$ it forces $t=z=1$ and equality throughout, hence all other vertices have five corners.

Consider the three triangles meeting the unique flat side at that junction. Their total excess area is at least $3B$. At the junction their combined signed angular deviation from $\alpha$ is $\pi-3\alpha=-A$. For a triangular tile its three signed deviations sum to its excess area. Therefore their six other corners contribute at least $3B+A$ in signed deviation. These corners belong to at most four vertices, the ends of the four edges radiating from the junction. No other side can be subdivided away from the junction. Those vertices each have total signed deviation $h$, so the remaining corners there have total negative part at least $3B+A-4h$. There are at most $4\cdot5-6=14$ of them, belonging to tiles outside the chosen three. Padding with zeros and using (1) gives the necessary inequality

```math
 G_{21}\ \ge\ 3B+14g\big((3B+A-4h)_+/14\big). \tag{3}
```

If the argument exceeds the domain of $g$, the required deficits are already impossible.

The following strictly rounded bounds certify the exclusions. A dash indicates a test unnecessary for that row.

| $q$ | lower bound $B_0$ for $B$ | $x_0$ | lower bound $b_0$ for $g(x_0)$ |
|---|---:|---:|---:|
| 0.5 | 0.24795 | 0.05582 | 0.05961 |
| 0.5102 | 0.22694 | 0.04346 | 0.04381 |
| 0.5249 | 0.20038 | — | — |

All rows satisfy $`G_{22}<6B_0`$. The first two satisfy $`G_{21}<6B_0`$, $`3B_0+A-4h>14x_0`$, and $`3B_0+14b_0>G_{21}`$, contradicting (3). This proves Theorem 1. A larger equilateral piece can always be shrunk concentrically inside itself. In particular a hypothetical 21- or 22-piece packing cannot be assigned triangular tiles even after the corresponding concentric shrinkage in that theorem.

### How far a vertex must fall outside an assigned tile

Write the three original vertices of a piece as $`p_i=\cos R\,z+\sin R\,u_i`$, where $z$ is its unit center, $\sin R=1/\sqrt3$, and the $u_i$ are unit vectors separated by $120^\circ$ in the tangent plane. The concentric copy of $T(q)$ has the same formula with $R'$ satisfying $\sin^2 R'=2(1-q)/3$. Set

```math
 t=\frac{\tan R'}{\tan R}=2\sqrt{\frac{1-q}{1+2q}},\qquad
 \eta=\sqrt{\frac{2}{3}}\frac{1-t}{\sqrt{8+t^2}} .
```

If this smaller copy fails to lie in a tile, some inward unit side normal $n$ has negative dot product with one of its vertices. Put $n\cdot z=\sin a$, with $-\pi/2\le a\le\pi/2$. Since the tangential component has length $\cos a$, and at least one $u_i$ lies within $60^\circ$ of its opposite direction, the minimum of $n\cdot u_i$ equals $-k\cos a$ for some $1/2\le k\le1$. Thus $`a<\arctan(k\tan R')`$. On this interval

```math
 \min_i n\cdot p_i=\cos R\sin a-k\sin R\cos a
 \ \le\ -\frac{k\sin R(1-t)}{\sqrt{1+k^2\tan^2 R'}}\ \le\ -\eta .
```

Indeed the only interior critical point as a function of $a$ is a minimum at $\arctan(k\tan R)-\pi/2$, so the maximum on the closed interval is at an endpoint. The left endpoint gives $-\cos R$, which is smaller than the right endpoint value displayed above. The last bound uses $k\ge1/2$. The vertex realizing the minimum is at least $\arcsin\eta$ from the supporting hemisphere and hence from the tile. Theorem 1 forces failure of containment for some smaller copy. For $q=0.5102,0.5249$, respectively, even $\eta$ in radians exceeds the claimed distances. Moreover a sector of angle $\arccos(1/3)$ of the original piece out to that claimed distance lies outside the tile, since the distance to its opposite great circle is $\arcsin\sqrt{2/3}$.

## 4. Allowing exceptional tiles at side $60^\circ$

From here on $q=1/2$, $w=L/2$ and $g(x)\ge x$. Reserve $b$ tiles as exceptional, and assume the other $m=n-b$ tiles are triangles. An exceptional tile can itself be triangular. Write $\Delta$ for the sum of the excess areas of the ordinary triangles. Over their corners let $D_+$ and $D_-$ denote the sums of positive and negative parts of $\beta-\alpha$, respectively. Then

```math
 D_+-D_-=\Delta,\qquad D_-\le\Delta,\qquad D_+\le2\Delta\le2G_n. \tag{4}
```

For $n=21,22$ there are at most five corners at any vertex by Section 3. For $n=22$ there are at most two corners at a flat incidence.

### Two length estimates

For a side of length $l$ of an ordinary triangle, let $`\beta_1,\beta_2`$ be its endpoint angles and $`\delta_i=(\beta_i-\pi/2)_+`$. In its polar the angle $\pi-l$ lies between sides of lengths $`\pi-\beta_1,\pi-\beta_2`$. On these sides take points at distances $\pi/2-\delta_i$ from the shared endpoint. Extending the two radii to $\pi/2$ would give separation $\pi-l$, and the original points have separation at most $\pi-w$ by the diameter bound. The triangle inequality gives

```math
 l\ge w-\delta_1-\delta_2. \tag{5}
```

For $n=22$, even summing over **all** ordinary sides, counted per tile,

```math
 \sum (w-l)_+<0.40. \tag{6}
```

Indeed, each obtuse corner uses $\pi/2-\alpha+\delta_i$ of $D_+$, which is below $0.877$ in total. Since $`\pi/2-\alpha>0.339`$, there are at most two. With two, the sum of their $\delta_i$ is below $0.20$, and (5) counts each twice. With just one, $`\delta<0.54`$. On either incident side the two polar points used above have cosine of separation $-\cos\delta\cos l$, so $\cos\delta\cos l\le\cos w$. As $`\cos(0.54)\cos(w-0.20)>\cos w`$, each loss is below $0.20$.

For any tile $K\supset T$ we will also use

```math
 |K|\ge (3-2\sqrt2)\mathrm{per}(K). \tag{7}
```

The disk about the normalized sum of the vertices of $T$ with radius $r=\arcsin(1/3)$ lies in $T$. Indeed the sum has norm $\sqrt6$ and dot product $\sqrt{2/3}$ with each inward unit side normal, using the height of the unit-vertex triple above the span of the other two. Thus the center is at distance $d'\ge r$ from each supporting great circle of $K$.

Triangulate from this center. For a base of length $l$, the area $E'$ of the corresponding triangle satisfies

```math
 E'\ \ge\ 4\arctan\big(\tan(d'/2)\tan(l/4)\big)
       \ \ge\ l\tan(r/2).
```

For the first inequality, let $u$ be the angle along the base circle from its midpoint to the foot of the center, arbitrary when $d'=\pi/2$. Then

```math
 \cot(E'/2)=\frac{\cos(l/2)+\cos d'\cos u}{\sin d'\sin(l/2)}.
```

One derivation is to use unit vertices $a,b,c$ in positive order, put $X=b\cdot c,Y=c\cdot a,Z=a\cdot b$ and $`J=\det(a,b,c)>0`$. By tangent projection the angle at $a$ has complex exponential $(X-YZ+iJ)/\sqrt{(1-Y^2)(1-Z^2)}$, and cyclically. Multiplying and using $J^2=1+2XYZ-X^2-Y^2-Z^2$ gives $e^{iE'}=(1+X+Y+Z+iJ)/(1+X+Y+Z-iJ)$. Substitution of the base and center yields the cotangent formula. Its right side is largest for $u=0$, giving the stated bound by the half-angle identity. The second inequality uses $\arctan(kz)\ge k\arctan z$ for $0\le k\le1,\ z\ge0$, by concavity. Summing and using $\tan(r/2)=3-2\sqrt2$ proves (7).

### Two exceptional tiles for 22

Assume $n=22,b=2,m=20$. A pure vertex is incident only to ordinary tiles. Let $v$ count these, including flat incidences. Each contributes at least $h$ to $D_+$, since the angle available is $2\pi$ for at most five corners or $\pi$ for at most two, and $`\pi-2\alpha>h`$. Thus

```math
 vh\le 2\Delta,\qquad v\le6
```

as $`7h>2G_{22}`$.

Split edges at all tiling vertices. Let $f,e,u$ be the numbers of edges with two, one, zero ordinary incident tiles, respectively, and let $t_o$ be the number of flat incidences in ordinary tiles. Then $2f+e=3m+t_o$. The number of vertices incident to exceptional tiles is at most $e+u$, since the union of their boundary graphs has minimum degree two. Euler's formula yields

```math
 v\ge2-n+f,\qquad e-t_o\ge20-2v.
```

At least $e-t_o$ distinct whole ordinary sides are covered entirely by interface edges. In fact an ordinary side split into $p$ segments contributes at most $p-1$ interface edges unless all $p$ qualify, and the sum of $p-1$ is $t_o$. Consequently (6) gives a lower bound on the combined perimeter of the two exceptional tiles. Their total area is $2A+G_{22}-\Delta$, so (7) yields

```math
 (20-2v)w-0.40
 \ <\ \frac{2A+G_{22}-vh/2}{3-2\sqrt2}.
```

For each $0\le v\le6$ the left side exceeds the right side by more than $0.48$. This contradiction proves the 22-piece assertion.

### One exceptional tile for 21, edge-to-edge

Assume $n=21,b=1,m=20$, in an edge-to-edge tiling. Removing the open exceptional tile leaves a triangulated disk. Let $e$ be its boundary length in edges. It is even since $3m-e$ is even. Each boundary edge belongs to a different ordinary triangle, since two convex tiles with disjoint interiors cannot share two noncollinear sides. Thus (5) and (4) bound the exceptional perimeter below by $ew-2G_{21}$. Its perimeter is at most $2\pi$ by polarity. As $`10w-2G_{21}>2\pi`$, only $e=4,6,8$ remain.

The number of interior vertices is $11-e/2$ by Euler's formula, at least seven. If even one had fewer than five incident triangles, their combined positive deviations at interior vertices would be at least $`2\pi-4\alpha+6h>2G_{21}`$. Hence every interior vertex has degree five. Write $j_i$ for the number of triangles at boundary vertex $i$. Then

```math
 j_i\in\{2,3,4\},\qquad \sum_i j_i=60-5(11-e/2)=5+5e/2. \tag{8}
```

The lower bound uses the strict convex angles of the two tiles that would have to fill $2\pi$ if $j_i=1$. The upper bound includes the exceptional corner in the limit of five.

There is a useful finite obstruction to (8). Map one triangle to an oriented icosahedral face from Section 1. Propagate across each interior edge by taking the other face of the icosahedron at the mapped edge. This gives a consistent map even if distinct triangles have the same image. Indeed, going around an interior vertex traverses a link of length five once, with no change of the initial face labeling. These loops generate all path relations in the disk's triangle adjacency graph. To see this, draw the graph by joining face centers to shared edge midpoints. Its bounded complementary regions go around the interior vertices, while the regions touching the boundary belong to the exterior. Filling the bounded regions in this connected plane graph kills every loop, as also follows by successively peeling the regions inside a simple cycle. Thus the labeling is independent of path.

Traverse the boundary with a fixed orientation so that the interior fan is read in the cyclic direction of the neighbor lists. An incoming oriented edge $(a,b)$ changes to $(b,c)$ by advancing $j_i$ places from $a$ in the list at $b$, modulo 5. The edge must return to its starting label after the full word. The following enumeration checks every possibility, without assuming an injective map or any symmetry of the packing.

| $e$ | words satisfying (8) | initial oriented edges per word | returns |
|---:|---:|---:|---:|
| 4 | 4 | 60 | 0 |
| 6 | 90 | 60 | 0 |
| 8 | 1016 | 60 | 0 |

This contradicts closure and proves the remaining assertion of Theorem 2.

## 5. Replaying the checks

Run `python3 -B -IS -W error verify_all.py` in the deliverables directory. The program uses only the standard library. Its output is recorded verbatim in `verification_output.txt`. It checks the icosahedral incidence and support calculations, the disk enumeration, angle and area comparisons, and the seven perimeter comparisons. The geometric reductions above are mathematical arguments, not a numerical search over orientations.

All decimal inputs in the checks are rationals. For cosine on $[0,4]$ the degree-41 Maclaurin polynomial has error at most $x^{42}/42!$. Signs at the half endpoints of the proposed $\pi$ interval bracket the first cosine zero. Other inverse cosines are bracketed by monotonicity. To certify $`g(x)>b`$, the program checks $`0<x+b<L/2`$ and

```math
 \tfrac12\big((1+q)\cos(L+x+b)+(1-q)\cos(L-x-b)\big)>\cos(L+x).
```

This is exactly $`c(x+b)<L+x`$. As negative controls, the verifier requires rejection of a reversed icosahedral link and of an inflated value $`B>0.248`$ for $q=1/2$.
