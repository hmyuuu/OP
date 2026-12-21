# A logarithmic gain up to the fourth root of the coupling for three-dimensional SU(2) Wilson rectangles

**[Physics Commons PC-141 · YM-C2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/) · Partial result for expert review**

## 1. The bound and its range

Identify $SU(2)$ with the unit quaternions. Write $\mathrm{sc} q=\mathrm{ReTr}(q)/2$ for the scalar part, $|q|$ for the Euclidean quaternion norm, and $`q^*=\bar q`$. Put

```math
 d_p=1-\mathrm{sc}U_p=\tfrac12|1-U_p|^2,\qquad
 E(B)=\sum_{p\subset B} d_p .
```

Here $B$ is a vertex box with its induced lattice cells. The Wilson density is proportional to $\exp(-b E)$ against independent probability Haar measures on positive links, with inverse on reversal. Thus $b$ is the usual $\beta_W$, multiplying **half** the real trace. Each unoriented square occurs once. If the coefficient multiplies the full real trace, double that coefficient to obtain $b$. Let $W=\mathrm{sc} U_{\partial(R\times T)}$, $P=2(R+T)$, $m=\min(R,T)$.

**Theorem.** Uniformly over all free-box subsequential limits $\mu$ on $\mathbb Z^3$, all positions and coordinate orientations and all integers $R,T\ge1$, one has, with an absolute finite $C$,

```math
 |\mu W|\ \le\
 \exp\left[-\frac{P}{b}
 \left\{\frac{3}{4\pi}\log\big(\min(m,b^{1/4})\big)-C\right\}\right],
 \qquad b\ge1 .                                                    \tag{1}
```

There are also explicit bounds, valid for every $`b>0`$,

```math
 \begin{split}
 |\mu W|&\le (1+3/(4b))^{-\max(R,T)/2},\\
 |\mu W|&\le (1+123/(116b))^{-\{2(R-6)_++2(T-6)_+\}/2}
                  \qquad(m\ge6).
 \end{split}                                                       \tag{2}
```

Section 8 gives a total variation bound for the full holonomy with the same logarithmic coefficient. The estimates hold for finite free boxes with a sufficiently large buffer, specified below. The proof is local and allows arbitrary exterior links beyond that buffer. It does not assume a unique state, translation invariance, positivity of the expected loop or existence of a static potential. Multiply the bounds by two for the unnormalized trace.

For example, with $-\log0=+\infty$, (1) implies

```math
 \liminf_{T\to\infty}\frac{-\log|\mu W(R,T)|}{T}
 \ \ge\ \frac{3}{2\pi b}\log\min(R,b^{1/4})-\frac{2C}{b}.           \tag{3}
```

For $R\ge b^{1/4}$ this gives $(3/(8\pi))(\log b)/b-O(1/b)$ as $b\to\infty$. More generally the lower limit of $-b\log|\mu W|/(P\log\min(m,b^{1/4}))$ is at least $3/(4\pi)$ along every sequence with $b,m\to\infty$. The coefficient is one-sided. No matching asymptotic is claimed. The additive constant in (1) is existential. For fixed $b$ the gain stops growing. **An area law and even divergence in $R$ at fixed large $b$ remain open here.**

### Strategy

Condition on all links except a collection of disjoint sets of parallel links in one-step slabs. Rotate the unfixed links with three infinitesimal quaternion generators whose strengths vary in the transverse plane. The exact integration by parts inequality is in section 2. A small stencil exploits the fixed axis of each adjoint rotation and gives (2). For (1), a logarithmic profile has energy $2\pi\log n+O(1)$ in a disk of radius $n$. The errors from noncommutation are controlled by the **actual** plaquette deficits, including those involving the unfixed links.

The main uniformity problem is to control exponential moments of those deficits along tubes in a free box. Sections 4–6 give a boundary extension and conditional energy estimate. The basic scale is a cube of radius $r$ with energy of order $r^{-1}+r^3/b$ in the upper estimate. The terms balance at $r=b^{1/4}$. We prove the estimates below without using a small-field assumption on the exterior. Section 7 assembles the rectangles. Section 8 extends the logarithmic bound to total variation of the full loop law from Haar. Throughout, $C,c$ denote finite positive absolute constants that can change between displays. All logarithms are natural.

## 2. A conditional inequality for a single loop edge

Choose its positive coordinate direction as the slab direction. Write $V_x$ for the link across the slab at transverse site $x\in\mathbb Z^2$, with the loop edge at 0. A reversed traversal uses $`V_0^*`$. Leave a finite set of $V_x$ unfixed, including $V_0$, and condition on the other links. Write $B_{xy}$ and $T_{xy}$ for the lower and upper in-plane links. The varying plaquettes have scalar parts

```math
 \mathrm{sc}Q_{xy},\qquad Q_{xy}=V_x T_{xy} V_y^* B_{xy}^*
                                                                  \tag{4}
```

for nearest neighbors $x,y$, one orientation per bond, including bonds out to frozen spins. In a collection of slabs we require that no face contain unfixed links from different sets. The conditional laws then factor. Write $`\mathbb E_*`$ for a single conditional law.

For $a=1,2,3$ choose pure imaginary quaternions $L_x^a$, zero off the unfixed set, using only conditioned data. Let $D_a$ act by $`V_x\mapsto\exp(t L_x^a)V_x`$ simultaneously. Require $`L_0^a=h I_a`$ for an orthonormal imaginary basis and $`h>0`$. For a bond abbreviate $L=L_x^a$, $`J=B_{xy}L_y^a B_{xy}^*`$. Under the flow $Q\mapsto\exp(tL) Q\exp(-tJ)$. Thus

```math
 -D_a^2\mathrm{sc}Q
 =\mathrm{sc}\big[Q\,(|L|^2+|J|^2+2JL)\big]
 =(\mathrm{sc}Q)|L-J|^2+2\mathrm{sc}(Q\,\mathrm{Im}(JL)).
                                                                  \tag{5}
```

In particular the last term can have either sign. Define

```math
 D=\tfrac13\sum_a\sum_{xy}\mathbb E_*[-D_a^2\mathrm{sc}Q_{xy}].
```

If $D\le D_0$ with $`D_0>0`$, then

```math
 |\mathbb E_* V_0|\le
        \left(1+\frac{3h^2}{bD_0}\right)^{-1/2}.                   \tag{6}
```

Indeed let $`S_a=D_a\log\rho`$ for the conditional density $\rho$. Product Haar invariance gives $`\mathbb E_* S_a=0`$, $`\sum_a\mathbb E_* S_a^2=3bD`$, and $`\mathbb E_*[(V_0-v)S_a]=-h I_a v`$, where $`v=\mathbb E_*V_0`$. For $v\ne0$ the three vectors $I_a v/|v|$ are orthonormal over the reals. Project each identity onto its own vector, sum and apply Cauchy–Schwarz. This gives

```math
 9h^2 |v|^2\le (1-|v|^2)3bD.
```

This proves (6), also trivial for $v=0$. For independent conditional sets each containing just one loop edge, replace these edges in order by their conditional means, using adjoints where required. The quaternion norm is multiplicative and bounds the absolute scalar part. This yields the product of the bounds **without a factor per matrix component**.

### 2.1 Explicit finite stencils

A singleton with $h=1$ has $D_0=4$ by (5). Choose the $\max(R,T)$ edges on one longer side. Different edges on that side never share a plaquette. This proves the first line of (2).

For the second, take the transverse $\ell^1$ ball of radius two, 13 sites. Assign the center the three unit axes. At its four neighbors transport those axes out along the bond using the lower links (so transport back by $B_{xy}$ cancels it) and multiply by $a_1$. At the four axial distance-two sites continue the same transport with amplitude $a_2$ in place of $a_1$.

For a diagonal site there are two shortest routes from the center. Their two outward transports on imaginary quaternions differ by a rotation in $SO(3)$. Choose a unit vector $n$ at the center on which the transports agree, and put $\Pi=nn^{\mathsf T}$. Such a vector exists by the axis property of a three-dimensional rotation. Transport $`a_3\Pi I_a`$ by either route to the site. If a choice is needed one can project the first coordinate vector with nonzero projection on the fixed space and normalize. The axes only have to be orthonormal at the center.

On each bond the sum of $\mathrm{Im}(JL)$ over the three tests vanishes. On an axial bond the vectors are parallel. On the two incoming bonds to a diagonal, in the common frame the sum is proportional to $`\sum_a(\Pi I_a)\times I_a=0`$ by symmetry of $\Pi$. Hence $D$ is bounded by the average squared vector differences, using $\mathrm{sc}Q\le1$. The four neighbors and four axial tips each have full rank, the four diagonals have one third of the mean squared length of a full frame with the same amplitude. Counting the degree four at each site and both cross terms of each internal bond gives

```math
 D\le 4+16a_1^2+16a_2^2+\tfrac{16}3a_3^2
               -8a_1-8a_1 a_2-\tfrac{16}3 a_1a_3 .
```

With $a_1=12/41$, $`a_2=a_1/4`$, $`a_3=a_1/2`$, the bound is $116/41$. In (6) the coefficient is $3/(116/41)=123/116$.

On a side of length $D_s$ take every edge except its first and last three, with these transverse balls. For opposite sides the separation of the sets is at least $m-4\ge2$ in the transverse plane. Perpendicular sets have disjoint vertices since their own longitudinal coordinates are at least three from the corner and their transverse reaches are at most two. Perpendicular edges sharing a plaquette would meet. Parallel consecutive slabs cannot share a face involving both parallel links. Each set meets the loop in only the intended edge. This proves (2) with, for example, four sites of buffer.

## 3. The logarithmic test in a transverse plane

Fix an integer $k\ge2$ and take the unfixed set $`\{|x|_\infty<k\}`$. Write $F_k$ for the sum of deficits on the lower planar square $[-k,k]^2$ and $G_k$ for the sum on the crossing plaquettes (4) over all bonds within that square. Put $H=\log k$ and use the Euclidean profile

```math
 h_x=\left(\log\frac{k}{\max(1,|x|_2)}\right)_+ .
```

It vanishes on the frozen rim and $h_0=H$. We claim

```math
 D\le D_0=2\pi H+C\left(1+k^2(F_k+\mathbb E_*G_k)\right).           \tag{7}
```

First, the scalar Dirichlet sum over unoriented bonds is at most $2\pi\log k+C$. For $2\le |x|_2\le k-2$ the two forward squared differences sum to $`|x|_2^{-2}+O(|x|_2^{-3})`$ by Taylor's formula for $\log |x|_2$. The sum of the latter errors is bounded by counting $O(j+1)$ sites per unit annulus, by disjoint unit squares. Integrating $|z|_2^{-2}$ over those squares changes the main sum by another bounded error, leaving the polar integral $2\pi\log k+O(1)$. Near the origin there are finitely many bounded differences, and near the outer rim $O(k)$ differences of order $1/k$ for $k\ge4$. The two smaller cases are absorbed in the constant.

Choose a lower-slice axial gauge on the square, making all horizontal links and the vertical links on column zero equal to 1. It is just a choice of frames for $`L_x^a=h_x I_a`$, transported back to the original gauge. This depends only on conditioned links. Across the row of plaquettes between heights $j$ and $j+1$ consecutive vertical links differ by a chord of length $\sqrt{2d_p}$. If $F^{\rm row}_j$ is the sum of deficits in that row, telescoping gives

```math
 |1-B_{(i,j),(i,j+1)}|^2\le 2|i| F^{\rm row}_j .
```

Consequently for $p=2,4$,

```math
 \sum_{xy}(h_x h_y)^{p/2}|1-B_{xy}|^2\le C k^2 F_k.               \tag{8}
```

Indeed $`\sum_{i=1}^k i\log^p(k/i)\le C_p k^2`$ by summing over $`k2^{-l-1}<i\le k2^{-l}`$. The links on $i=0$ have no error.

For each axis,

```math
 |L-J|^2=(h_x-h_y)^2+h_xh_y|I_a-B_{xy}I_a B_{xy}^*|^2
 \le (h_x-h_y)^2+4h_xh_y|1-B_{xy}|^2 .
```

Also $`|\mathrm{Im}(JL)|\le2h_xh_y|1-B_{xy}|`$ and $|\mathrm{Im} Q|\le\sqrt{2d_{xy}}$ for the crossing deficit $d_{xy}$. The last term of (5) is bounded above by $`C[(h_x h_y)^2|1-B_{xy}|^2+d_{xy}]`$ using the elementary product inequality. Summing and taking the conditional expectation proves (7). This is where discarding the commutator without a bound would be unjustified.

From (6) and (7), for $2\le k\le b^{1/4}$,

```math
 |\mathbb E_* V_0|
 \le\exp\left\{-\frac{3}{4\pi b}\log k+
        \frac{C}{b}\big[1+k^2(F_k+\mathbb E_*G_k)\big]\right\}.      \tag{9}
```

In fact for $u=3H^2/(bD_0)$ use $\log(1+u)\ge u-u^2/2$, $u\le 3H/(2\pi b)$ and $H^2/b\le C$. For $v\ge0$, $H^2/(2\pi H+v)\ge H/(2\pi)-v/(2\pi)^2$. These estimates preserve the leading coefficient without a smallness hypothesis on the deficits.

## 4. Filling the boundary of a lattice cube

Let $B_r=[-r,r]^3\cap\mathbb Z^3$, or any translate, and let $\Sigma_r$ be its cubical boundary, including all edges and squares on the six faces. Write $`E_\partial(r)=\sum_{p\subset\Sigma_r}d_p`$.

**Extension lemma.** For arbitrary prescribed links on $\Sigma_r$ and each integer $1\le s\le r/4$, there is a filling, agreeing exactly on the boundary, with

```math
 E(B_r)\le C\left(\frac{r^2}{s^3}+s E_\partial(r)\right).           \tag{10}
```

We give details because a boundary-area error independent of the smoothing length $s$ would be too large. We first build a gauge on the surface. We then construct links on the abstract product $`\Sigma_r\times\{0,\ldots,s\}`$, with the surface at level zero and trivial links at level $s$. Finally we pull this field back to the actual cube. A vertex gauge changes a link $U_{xy}$ to $`g_x U_{xy} g_y^*`$ and preserves every deficit.

### 4.1 Surface grid and subdivision

On each coordinate interval of length $2r$ partition into $\lfloor 2r/s\rfloor$ intervals of lengths differing by at most one. The lengths are between $s$ and $2s$ and the partitions agree across seams. Grid rectangles on the faces share edges consistently. Assign gauges at the grid corners, for instance the identity. On a grid segment of length $l$, assign gauges at its internal vertices so all links in the segment's direction equal a single $l$-th root of the endpoint-gauged product, of angle at most $\pi/l$. This is possible by successive multiplication, with the last endpoint correct by the product constraint. In particular each chord is at most $\pi/l$.

For a cell let $u$ be its larger side and $E_Q$ its sum of plaquette deficits. Subdivide into four at integer midpoints (floor from the low end) if $u\ge4$ and $`E_Q>u^{-2}`$. Keep the rim gauges, choose a gauge at the new intersection, and normalize just the four new internal segments between the intersection and rim as above. This operation requires no changes to neighboring cells. A child inherits some old rim links and their chord bounds. At every depth the two lengths within a cell differ by at most one, as follows by rounding halves. New segment lengths are at least $u/4$. On the rim of each final cell all link chords are therefore at most $C/u$ in its own scale. Each unassigned vertex now lies inside one final cell.

The final cells obey

```math
 \sum_{\text{final }Q} \frac1{u_Q}
       \le C\left(\frac{r^2}{s^3}+s E_\partial(r)\right).          \tag{11}
```

The initial sum is bounded by the first term. A split of size $u$ adds at most $16/u\le16u E_Q$. For each individual face plaquette the sum of ancestral sizes is at most $Cs$, since each split reduces the larger length by a factor at most $3/4$. Summing the charges proves (11). No comparability of the sizes on opposite sides of a shared segment is required.

### 4.2 A gauge inside each final rectangle

Fix the rim gauges and use horizontal and vertical coordinates within this face. We can achieve both estimates below for the transformed links of the cell.

```math
 \max_{\rm horizontal}|1-U_e|\le C/u,\qquad
 \sum_{e\subset Q}|1-U_e|^2\le C.                                  \tag{12}
```

For $`u<4`$ the bounds are automatic. For the other final cells $E_Q\le u^{-2}$. Start afresh in an auxiliary axial gauge with horizontal links and the left column equal to 1. As in (8), the chords of the vertical links on row $j$ are at most $\sqrt{2u E_j}$, where $`\sum_j E_j=E_Q`$. Their total squared sum is at most $C u^2 E_Q\le C$. On the two vertical rims the squared sum is at most $C u E_Q\le C/u$.

Let $g$ be the gauge change on rim vertices from this auxiliary gauge to the already specified one. Each difference $`|g_v-g_w|`$ along the rim is at most the sum of the two link chords, by the transformation law. Horizontal differences are at most $C/u$, vertical differences have squared sum at most $C/u$, and the sum of all rim difference lengths is bounded by an absolute constant by Cauchy–Schwarz. We extend $g$ to all cell vertices preserving the horizontal difference bound and with total squared differences bounded by $C$.

Here is an elementary extension argument. Join successive rim values by shortest arcs in the unit sphere $S^3$ of quaternions. The curve length is bounded since the arc is at most $\pi/2$ times its chord. There is a point of $S^3$ at distance at least a fixed $`\epsilon>0`$ from that curve. In fact a curve of length at most $L$ can be covered by $1+\lceil L/\epsilon\rceil$ balls of radius $\epsilon$, and a spherical ball of radius $2\epsilon$ has volume at most $C\epsilon^3$ by polar coordinates. Choose $\epsilon$ small enough. Stereographic projection from this point maps the rim into a bounded ball of $\mathbb R^3$, with all chord differences enlarged by at most a constant. This follows from the formula $q'\!/(1-q_4)$ after rotating the pole to the last axis. The inverse has bounded derivative on bounded sets.

Parameterize the rectangle by normalized coordinates $x,y\in[0,1]$. Write $l(y),r(y),d(x),a(x)$ for the projected left, right, bottom and top data on the grid. Use the Euclidean extension

```math
 (1-x)l(y)+x r(y)+(1-y)d(x)+y a(x)-B(x,y),
```

where $B$ is the bilinear interpolation of the four corner values. The expression matches each side and stays bounded. Horizontal differences are at most $C/u$. Squaring the vertical differences and summing over all vertices costs at most $C$ since the two vertical side difference sums of squares are $O(1/u)$, replicated in at most $u+1$ columns, and the other terms change by $O(1/u)$ per step. Project back to $S^3$. Applying that gauge to the axial links gives (12), including the prescribed rim. All changes here are changes of frames on the surface. They will be undone at the end.

### 4.3 Interpolating through a collar

For each unoriented surface link choose a shortest logarithm $A_e$ of its transformed value $U_e$, with opposite sign on reversal, even at $-1$. Write $`U_e(t)=\exp(t A_e)`$ for $0\le t\le1$. Then $`|A_e|\le(\pi/2)|1-U_e|`$. Put $t=1-j/s$ on product level $j$ and give all links between levels the identity. By (12), summing over the $s$ steps, interlevel squares over one final cell cost at most $C/s$.

For the tangential squares we need a bound uniform in $t$,

```math
 \sum_{p\subset Q} d_p(t)\le C/u^2.                               \tag{13}
```

For $u$ below a fixed absolute constant this follows just by increasing $C$. Otherwise the construction of (12) ensures that all chords are small. Indeed for the vertical links one may use the stronger rowwise estimate from the construction. Each auxiliary vertical chord is at most $\sqrt{2/u}$. The squared sums on the vertical rims give individual gauge changes at most $C/\sqrt u$, which the projected extension preserves in each column up to $C/u$. Thus transformed vertical chords are at most $C/\sqrt u$.

Write a face in horizontal-then-vertical and vertical-then-horizontal order as $h v$ and $w k$, respectively. Put $\delta=|h v-w k|$, $a=|1-h|+|1-k|$. For small chords,

```math
 |h(t)v(t)-w(t)k(t)|\le C\{\delta+a^2+a|1-v|\}.                 \tag{14}
```

To verify this let $\Phi_t(q)=\exp(t\log q)$ near 1. It has uniformly bounded first two derivatives there in local coordinates for $t\in[0,1]$. In $\Phi_t(w)$ replace $w$ by $`h v k^*`$ at cost $C\delta$, using the chord metric and shrinking the neighborhood if necessary. The smooth difference

```math
 \Phi_t(h)\Phi_t(v)-\Phi_t(h v k^*)\Phi_t(k)
```

vanishes for $h=k=1$ at every $v$. Its first derivatives in $h,k$ vanish at the triple identity because the differential of $\Phi_t$ there is $t$ times the identity. Taylor in $h,k$ and the mixed derivative bound in $v$ now give (14). This cancellation avoids a fourth-power cost for the possibly larger vertical links. Squaring (14), use $\sum\delta^2=2 E_Q\le 2/u^2$, $a\le C/u$, the $O(u^2)$ count and (12) to get (13).

The tangential cost for one cell over the $s+1$ levels is at most $Cs/u^2$. Even when some cells are much smaller than $s$, a common depth works because the final cells satisfy

```math
 \sum_{\rm final} \frac{s}{u_Q^2}
          \le C\left(\frac{r^2}{s^3}+s E_\partial(r)\right).          \tag{15}
```

In (15), the unsplit initial cells contribute at most $Cr^2/s^3$. The sum for the other leaves is bounded by $64s$ times the sum of $1/u^2$ over split cells, by charging the children to their parents. For every split cell choose one descendant that is a **last split**, including itself if none of its children split. For any fixed last split, all cells charging it are on a single ancestral path. Along this path the weights $1/u^2$ going upward decrease by at least a geometric factor $(3/4)^2$. Last splits are disjoint in plaquettes, and each satisfies $`1/u^2<E_Q`$. This proves (15) with no logarithmic loss. Equations (11) and $u\le2s$ absorb the $C/s$ interlevel costs. This proves (10) on the product collar.

### 4.4 Pullback to lattice edges, including the corners

Use coordinates centered at 0. For $r-s\le \rho=|x|_\infty\le r$ send a vertex to

```math
 f(x)=\left(\mathrm{round}(rx/\rho),\,r-\rho\right)
       \in \Sigma_r\times\{0,\ldots,s\}.                           \tag{16}
```

Round coordinates to nearest integers with fixed tie breaking. On the outer boundary the map is the identity at level zero. Neighbors have level distance at most one and surface coordinate differences at most four in each component. Indeed $r/\rho\le4/3$ and the change of radius is at most one. Connect their images by a path of at most 13 edges, changing the level first and then moving in surface coordinates one at a time. When the endpoints do not share a saturated signed coordinate, first reach a target saturated coordinate while keeping a source one, and then keep the target one. Opposite saturations of the same coordinate cannot be required for large $r$. Use the reversed path for the reversed bond. Choose the single edge on the outer boundary. On the inner boundary both endpoints are at level $s$, so the assigned surface transport is 1. Use identity links everywhere further inside, including edges entering the inner cube from that boundary.

Assign to a collar link the ordered transport along its chosen path. A unit square in the collar maps to a loop of uniformly bounded length. It can be reduced by uniformly many elementary squares and immediate backtracks within a bounded distance in the product complex. For detail, first move all level changes past surface steps to bring the loop to one level, using product squares. Fix a signed saturated coordinate of one of its vertices. For $r$ larger than twice the length bound the opposite sign cannot occur. Push the remaining surface loop to the chosen face one unit at a time in that coordinate, keeping vertices already on the face there. A point off that face has some other saturated coordinate. For an edge parallel to the push, the two moved paths agree up to cancellation. For an edge perpendicular to the push and off the face, its endpoints share another saturated coordinate, so the swept square is on the surface. This shared saturation follows for adjacent lattice surface vertices since they differ in just one coordinate by one. Within the chosen flat face a coordinate sweep reduces the loop to backtracks. The number of moves and their distances are bounded by constants depending only on the path length bound. Bounded $r$ can be handled in (10) by any filling, increasing the absolute constant.

Each square move changes a transport by a chord of length $\sqrt{2d_p}$, by bi-invariance. Squaring the sum bounds the pulled-back deficit by a constant times the sum of the deficits used. There is uniformly bounded multiplicity. Indeed a product point $(z,j)$ within bounded distance of $f(x)$ forces $x$ within bounded distance of $(1-j/r)z$ by (16). Only a bounded number of original square corners can occur there. A square with a vertex strictly deeper than the collar lies entirely at or below the inner level and has identity transport. This proves (10) for the gauged data. Undo the surface gauges, extending them by arbitrary vertex values inside. The original boundary links are recovered exactly and the energy is unchanged.

## 5. Conditional energy in a cube

For $B_\rho$ inside the volume, condition on the links on $\Sigma_\rho$ and all links outside, leaving free exactly the edges in $B_\rho$ off its surface. Every square meeting a free edge is inside the cube, since such an edge has at least one interior endpoint. Squares with only pinned edges may be included in the energy. Let $Z_\rho(t)$ denote the integral of $\exp(-tE(B_\rho))$ against the remaining product probability Haar measure with that boundary. We need matching powers of the coupling in an upper and a lower estimate. Omitting this matching would introduce a volume times $\log b$ error.

### 5.1 The powers of Haar volume

Let $M$ be the number of free links, $I$ the number of strict interior vertices and $K$ the number of links of the strictly interior cube minus its number of vertices plus one. Then

```math
 0\le M-I-K\le C\rho^2.                                           \tag{17}
```

Indeed the difference is the number of links joining the interior to the surface minus one.

For $b\ge1$, drop the non-interior squares and integrate only the strictly interior cube in $Z_\rho(b/2)$. This gives

```math
 Z_\rho(b/2)\le (C b^{-3/2})^K.                                  \tag{18}
```

For a derivation choose a spanning tree in this smaller free cube, consisting of all direction-three links, direction-two links in the bottom layer and direction-one links in its first row. Set the tree links to identity by vertex gauges. In Haar integration this removes one Haar integral per tree edge, with independent Haar on all remaining edges. Indeed, conditional on the tree, the other edges are just left and right multiplied by fixed group elements, and the integrand is gauge invariant. Each remaining horizontal link above the bottom layer can be paired with its parallel predecessor one layer below by a vertical square. The remaining direction-one links in the bottom layer pair with their predecessors in the preceding row by horizontal squares. Keep just these $K$ squares. Integrating from the highest layer down and then from the last row back gives one factor

```math
 \int_{SU(2)}e^{-(b/2)(1-\mathrm{sc}U)}\,dU\le C b^{-3/2}
```

per link. In polar angle $\theta\in[0,\pi]$ Haar has density $(2/\pi)\sin^2\theta$, and $1-\cos\theta\ge 2\theta^2/\pi^2$. The same density gives a lower bound $c b^{-3/2}$ on the mass of a chord ball of radius $b^{-1/2}$.

For the lower estimate take the filling of (10). Use a forest with one parent for each interior vertex, for instance its next neighbor toward the negative first face. This has $I$ links and each component roots on the pinned surface. Interior gauges set forest links to identity keeping surface gauges fixed. Conditional on the original forest values, Haar invariance again leaves independent Haar on the other free links. Make the same gauge choice for the filling. Restrict the $M-I$ remaining links to balls of chord radius $b^{-1/2}$ around the filling. Each square chord changes by at most $4b^{-1/2}$. Thus, writing $E_{\rm fill}$ for its energy,

```math
 Z_\rho(b)\ge(c b^{-3/2})^{M-I}\exp(-2bE_{\rm fill}-C\rho^3).      \tag{19}
```

The binary factors in the exponent follow by squaring the chord bound and using $(a+d)^2\le2a^2+2d^2$. Equations (17)–(19) imply

```math
 \log\mathbb E\left[e^{b E(B_\rho)/2}\mid\text{exterior of }B_\rho\right]
 \le C_0\left[
       b(\rho^2/s^3+s E_\partial(\rho))+\rho^3+\rho^2\log b
        \right]                                                  \tag{20}
```

by taking the ratio $`Z_\rho(b/2)/Z_\rho(b)`$. Throughout this section “exterior” includes the surface links.

### 5.2 Choosing the shell after getting simultaneous estimates

Write $`E_r=E(B_r)`$. Fix $q=2^{-8}$. There is $C_1$ such that for every $r\ge1$ and $t\ge0$, except on an event of probability at most $e^{-t}$,

```math
 E_r\le q E_{2r}+C_1\left(\frac1r+\frac{r^3}{b}\right)+2t/b.       \tag{21}
```

The same probability estimate holds conditionally on the exterior of $B_{2r}$ or any larger concentric cube. To see this, take $s=\lfloor\epsilon r\rfloor$ with a fixed sufficiently small $`\epsilon>0`$ and first assume $r\ge2/\epsilon$. Use (20) and Markov at each integer $\rho\in(r,2r]$, adding $t+\log r$ to the log bound before multiplying by $2/b$. The union bound gives simultaneous estimates with the indicated probability, also conditionally by the tower property. Now take the shell of smallest $E_\partial(\rho)$. Its energy is at most $E_{2r}/r$ since distinct shells share no squares. Use $`E_r\le E_\rho`$, $\epsilon r/2\le s\le\epsilon r$, and $2C_0\epsilon\le q$. The cost $r^2\log b/b$ is bounded by $C(1/r+r^3/b)$, by splitting at $r=b^{1/4}$ and using $`\sup_{b\ge1}b^{-1/4}\log b<\infty`$. The $\log r$ cost fits as well. For bounded $`r<2/\epsilon`$ increase $C_1$ using $E_r\le C r^3$. This proves (21). There is no conditioning on a shell selected for its low energy.

### 5.3 From a finite iteration to an exponential moment

Let $J=\lceil\log_2 r\rceil$. Use (21) at the successive radii $2^i r$, $`0\le i<J`$, with error parameters $t+i+1$. The sum of the probabilities is at most $e^{-t}$. The terminal contribution is bounded by

```math
 q^J E_{2^J r}\le C r^3(8q)^J\le C/r
```

since $8q=1/32$. The geometric series for the other terms converge, including the one weighted by $i+1$. With $A_r=r^{-1}+r^3/b$, this gives

```math
 \Pr(E_r>C_2 A_r+C_2 t/b\mid\text{exterior of } B_{2r^2})
                  \le e^{-t}\qquad(t\ge0).                      \tag{22}
```

Here $2^J r\le2r^2$ and $r=1$ is covered by the deterministic bound. The conditional statement holds for every exterior by the finite-volume estimates, or almost surely when viewed under a larger measure. The exponential tail implies

```math
 \log\mathbb E(e^{\lambda E_r}\mid\text{exterior of }B_{2r^2})
                   \le C_3\lambda A_r,\qquad 0\le\lambda\le c_3 b. \tag{23}
```

Indeed the upper comparison variable is $`C_2 A_r+(C_2/b)X`$ for an exponential of mean one. Its log moment beyond the first term is at most $2C_2\lambda/b$ when $C_2\lambda/b\le1/2$. In particular (23) has no fixed multiplicative loss per cube when $\lambda$ is small.

## 6. From cubes to tubes

Consider the four sides of a rectangle with $m\ge n$ and $1\le n\le b^{1/4}$ integer. Along each side take any subset of its edges. For each chosen edge $e$ allow a nonnegative $D_e^{\rm loc}$ consisting of the deficits on a planar transverse square of radius at most $n$ at its lower endpoint and on the crossing plaquettes of that slab within the square, as in $`F_k+G_k`$. For every fixed $`K_0>0`$, for sufficiently large $b$ depending just on $K_0$,

```math
 \log\mathbb E\exp\left(\frac{K_0 n^2}{b}\sum_e D_e^{\rm loc}\right)
                        \le C(K_0)P/b .                           \tag{24}
```

It is enough to have the box contain all sites at $\ell^\infty$ distance at most $8n^2+2$ from the loop.

To prove this, list the edges on each side in increasing coordinate order. Divide the **whole side** into consecutive groups of $n$ edges with a possibly shorter last group. Use the first lower endpoint of each group as center for a cube of radius $r=2n$. Within a group the plaquettes counted for different edges are disjoint because the lower levels are distinct and the crossing squares have a different orientation from planar squares. Thus the group's sum is bounded by $E_r$ at that center. There are at most $2P/n$ groups.

Color by side and group index modulo $L=16n+4$, for $M_c=4L$ colors including unused ones. For a single color the cubes of radius $2r^2=8n^2$ around the centers are disjoint with a gap exceeding one lattice step. Conditional on their common exterior, the interior laws factor, because no plaquette meets two sets of free edges. Hence (23) bounds the log moment of the color sum by the number of its groups times $`C_3\lambda A_r`$. Apply Hölder with exponent $M_c$ across colors, so $`\lambda=M_c K_0 n^2/b`$. This is at most $c_3 b$ for all sufficiently large $b$, since $M_c\le80 n$ and $n^3\le b^{3/4}$. Also $A_{2n}\le9/n$. Summing the log bounds with weight $1/M_c$ gives (24). No independence is asserted across the colors.

## 7. All four sides and the passage to limits

Set $n=\lfloor\min(m,b^{1/4})\rfloor$. For the $j$-th positive edge, indexed from $j=0$ to $D_s-1$ on a side of length $D_s$, put

```math
 d_j'=\min(n,j,D_s-1-j),\qquad k_j=\lfloor d_j'/8\rfloor .
```

Use (9) when $k_j\ge2$ and leave the other links fixed. In each used slab the unfixed set consists of all perpendicular-coordinate positions with $\ell^\infty$ norm strictly less than $k_j$. Keep the rim fixed. The square and the associated crossing bonds for (7) fit inside this rim and its adjacent links.

Here are the separation details. No two parallel links in different longitudinal steps of the same side belong to a common square. On opposite sides the gap between transverse sets is at least $m-2n/8$, greater than one when tests are used. For two perpendicular sides, denote by $d,e$ the nonnegative distances from their common corner to the nearer endpoints of the selected edges on those sides. Each is positive. The reaches in the two perpendicular coordinates are at most $d/8$ and $e/8$, respectively, even including rims. A common vertex would require both $d\le e/8$ and $e\le d/8$, which is impossible. A perpendicular pair in a common plaquette would have to share a vertex. In particular all lower and upper links for the varying plaquettes are conditioned. Each unfixed set contains exactly one loop link. The whole product estimate of section 2 applies.

The sum of log radii satisfies

```math
 \sum_{\rm used}\log k_j\ge P\log n-CP .                          \tag{25}
```

For $d_j'\ge16$ one has $`k_j\ge d_j'/16`$. For smaller values define the contribution to be zero, which is at least $\log\max(1,d_j')-\log16$. On each side the loss relative to $\log n$ from replacing $n$ by $\max(1,d_j')$ is at most $2\log n+2\sum_{i=1}^n\log(n/i)\le Cn$, by integral comparison. This is $O(D_s)$. Thus tapering the disks costs a bounded amount per edge even for squares.

Let $\mathcal F$ denote the links frozen in this simultaneous conditioning. From (9), (25), multiplicativity and the triangle inequality,

```math
 |\mathbb E W|\le
 \exp\left\{-\frac{3P}{4\pi b}\log n+\frac{CP}{b}\right\}
 \mathbb E\exp\left\{\frac{C n^2}{b}\,
         \mathbb E\left[\sum_{\rm used}(F_{k_j}+G_{k_j})\mid\mathcal F\right]\right\}.
```

Here $`F_{k_j}`$ is frozen and each $`G_{k_j}`$ is averaged under its own conditional law. Conditional Jensen places the last expectation below the **ordinary** exponential moment in (24). This step avoids assuming a uniform conditional small-field estimate for the one-step slab. Equations (24)–(25) and $\log n\ge\log\min(m,b^{1/4})-\log2$ give (1) for all sufficiently large $b$. Increase $C$ once to cover the remaining bounded interval of couplings by $|W|\le1$. A buffer of $8n^2+2$ suffices throughout.

For fixed $R,T,b$ the observable is bounded and continuous on a finite set of links. Every exhausting sequence eventually contains the required buffer. Taking a subsequential limit preserves the same bound without interchanging large-loop and thermodynamic limits. Equation (3) follows by letting $T$ grow after this passage. Thus neither a periodic-to-free identification nor a restriction on aspect ratios is needed.

### 7.1 What supplies the improvement

If one uses a single uncoupled link at a time, the coefficient per step in (2) stays of order $1/b$. In (9) the rotation of the observed link is of size $\log k$, whereas the scalar energy of the rotation grows as $2\pi\log k$. The quaternion calculation retains three independent components. The cost of the transverse gauge is bounded by weighted plaquette errors. In (24) the corresponding quantity per unit length, before dividing by $b$, scales as $n^2 A_{2n}/n=O(1+n^4/b)$. This explains the fourth-root cutoff. A fixed $b$ and arbitrarily large $m$ would require new control. The estimates give no positive coefficient of $RT$ as $R,T\to\infty$ at fixed $b$.

## 8. A bound for the full loop distribution

Let $U$ be the holonomy with any fixed starting vertex and orientation on the rectangle, and $\omega$ be probability Haar on $SU(2)$. Total variation here is $\sup_A|\nu(A)-\omega(A)|$ over Borel sets. With $L=\log\min(m,b^{1/4})$ and possibly a larger absolute constant $C$, we have

```math
 \|\mathcal L_\mu(U)-\omega\|_{\rm TV}
 \le 27\exp\left[-\frac P b\left(\frac{3}{4\pi}L-C\right)\right],
 \qquad b\ge1 .                                                   \tag{26}
```

The singleton estimate also gives a bound for every $`b>0`$.

```math
 \|\mathcal L_\mu(U)-\omega\|_{\rm TV}
 \le 27(1+3\min(1,1/(4b)))^{-\max(R,T)/2}.                       \tag{27}
```

In particular for $b\to\infty$, $m\ge b^{1/4}$ and $P\log b/b\to\infty$ the loop distribution approaches Haar uniformly. For instance the probability of a positive trace tends to $1/2$ in this regime. The same rate controls event probabilities even for Borel sets changing with the rectangle.

### 8.1 Conditional contraction on every harmonic degree

Use real spherical harmonics $\mathcal H_l$ of degree $l$ on the unit three-sphere, with the probability $L^2$ norm. Their dimension is $d_l=(l+1)^2$ and the negative spherical Laplacian eigenvalue is $c_l=l(l+2)$. For the classical harmonic polynomial decomposition, dimension and Laplacian facts see [Dai and Xu, sections 1–4](https://arxiv.org/pdf/1304.2585). Indeed the dimension is $\binom{l+3}{3}-\binom{l+1}{3}$, and applying the polar Laplacian to a homogeneous harmonic polynomial gives the eigenvalue. The harmonics span polynomial restrictions, dense in the continuous functions by Stone–Weierstrass.

Let $\rho_l(g)f(z)=f(g^{-1}z)$. Write $X_a$ for the infinitesimal action of $I_a$. For $v\in\mathcal H_l$,

```math
 \sum_a\|X_a v\|^2=c_l\|v\|^2 .
```

At each $z$ the three $-I_a z$ are an orthonormal tangent frame. Integrate the squared gradient and use the eigenvalue. No irreducibility of this real representation is needed.

In section 3 the bound (7) actually holds for **each unit axis**, including all their real unit linear combinations. The axial gauge is the same for all axes. Therefore the Gram matrix of the three real scores satisfies $`\mathbb E_* S S^{\mathsf T}\le bD_0\,\mathrm{Id}`$ by applying the second derivative identity in every direction. This stronger assertion holds for the singleton in section 2 as well. We do not need it for the 13-site stencil.

Take any unit vector $w\in\mathcal H_l$, put $`Y=\rho_l(V_0)w`$, $`v=\mathbb E_*Y`$, and use the same integration by parts. Then

```math
 h^2c_l\|v\|^2
 =\sum_a\|\mathbb E_*[(Y-v)S_a]\|^2
 \le bD_0\mathbb E_*\|Y-v\|^2=bD_0(1-\|v\|^2).
```

The inequality follows coordinate by coordinate since the map $`f\mapsto(\mathbb E_* f S_a)_a`$ has squared norm bounded by the largest score Gram eigenvalue. It follows that

```math
 \|\mathbb E_* \rho_l(V_0)\|_{\rm op}\le(1+c_l\lambda)^{-1/2},
 \qquad \lambda=\min(1,h^2/(bD_0)).                              \tag{28}
```

In the logarithmic case $h=H$ and $H^2/(bD_0)\le H/(2\pi b)\le1$ in the stated range. The cutoff at 1 is useful for singletons at small $b$. Reversed links give adjoints. Independence and the representation property bound the conditional operator for $U$ by

```math
 B_l=\prod_e(1+c_l\lambda_e)^{-1/2}
```

over all selected edges. Frozen factors are orthogonal. In particular $B_1$ is exactly the product of the right sides of (6) for the logarithmic test.

### 8.2 Summation without losing the leading coefficient

Fix the conditioning and set $`s_0=\sum_e\lambda_e`$. We claim the conditional total variation is at most $27 B_1 $. If$-s_0<2$ then $`B_1\ge e^{-3s_0/2}\ge e^{-3}>1/27`$ and the bound follows from total variation at most one. If $s_0\ge2$, for $0\le\lambda\le1$ and $l\ge1$,

```math
 \frac{1+c_l\lambda}{1+3\lambda}\ge
 1+\frac{(c_l-3)\lambda}{4}\ge(d_l/4)^\lambda .
```

The last step uses concavity of the logarithm and $`c_l+1=d_l`$. Hence

```math
 \sum_{l\ge1}d_l B_l^2
 \le B_1^2 \sum_{l\ge1} d_l(d_l/4)^{-2}
 \le16 B_1^2,
```

using $\sum_{l\ge1}1/(l+1)^2\le1$. Evaluation at the identity on $\mathcal H_l$ has norm $\sqrt{d_l}$, since the sum of squares of an orthonormal basis at a point is constant by rotational invariance and integrates to $d_l$. The conditional integral of a test $f\in\mathcal H_l$ is evaluation at 1 of $`\mathbb E[\rho_l(U)^*\mid\mathcal F] f`$. Its functional norm is therefore at most $`\sqrt{d_l}B_l`$. The displayed series proves that the conditional measure minus Haar has an $L^2$ density of norm at most $4B_1$, by summing its orthogonal components. Equality of measures follows first on polynomials and then by density on continuous tests. Total variation is at most half this norm.

Averaging over the frozen links bounds total variation by $27\mathbb E B_1$. The same estimates (9), (24) and (25) control this product just as in section 7, giving (26). The singleton choice gives (27). To pass to a weak subsequential limit use the equivalent supremum over continuous $[0,1]$-valued tests on the compact group, by regularity of finite Borel measures. This avoids assuming convergence of probabilities of arbitrary events under weak convergence.

This conclusion concerns the **marginal law of one loop**. Approach to Haar for that marginal does not distinguish perimeter decay from area decay.

## 9. Sources, attribution and verification limits

* [Physics Commons catalogue on Zenodo](https://doi.org/10.5281/zenodo.25305117), [PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [YM-C2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/) and the [19 December roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json) give the target. The requested result is a uniform area law in every free-box limit. This paper gives a weaker bound uniform in rectangle sizes.
* [Simon and Yaffe, Physics Letters B 115 (1982), 145–147](https://doi.org/10.1016/0370-2693(82)90815-2) give a general perimeter upper bound. [Durhuus and Fröhlich, Communications in Mathematical Physics 75 (1980), 103–151](https://doi.org/10.1007/BF01222514) develop the representation through lower-dimensional spin models in random gauge fields. [Cao, Nissim and Sheffield, arXiv:2509.04688](https://arxiv.org/pdf/2509.04688) use a conditional spin-system gap to obtain an area law in their coupling range. The slab decomposition here belongs to that line of work.
* [Chatterjee, Advanced Nonlinear Studies 26 (2026), 883–892](https://doi.org/10.1515/ans-2023-0231), also [arXiv:2602.00436](https://arxiv.org/pdf/2602.00436), is the motivation for the logarithmic test. Its central circle allows a logarithm growing without a cutoff. The center of $SU(2)$ is $`\{\pm1\}`$. In the present argument the rotations need only act infinitesimally. Their misalignment generates the two error terms in (7). [Chatterjee, Communications in Mathematical Physics 385 (2021)](https://doi.org/10.1007/s00220-021-04086-y), also [arXiv:2006.16229](https://arxiv.org/pdf/2006.16229), gives a different route via center symmetry and boundary-uniform correlation decay.
* The other public [PC-141 result #1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) treats a four-dimensional strong-coupling regime. [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) concerns a spectral criterion. For a separate periodic comparison see [Francescato, Hexagon 2612.03348v1](https://hexagonmath.org/pdf/2612.03348v1), an unreviewed posting. No input from a claimed nonperturbative gap, a periodic phase, or a continuum construction enters (1)–(2).

All estimates used in the proof are derived above. No priority claim is intended. The [standalone checks](verify_all.py) test finite algebraic identities, geometry and arithmetic, with [recorded output](verification_output.txt). They do not constitute a formal verification of the extension lemma, the probability estimates or the theorem. Independent expert review is needed.

