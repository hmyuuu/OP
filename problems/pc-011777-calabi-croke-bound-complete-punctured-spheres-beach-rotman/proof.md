# Short loops, crossing arcs and the area of punctured spheres

**PC-11777 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Let $M$ be a smooth complete Riemannian plane or open cylinder of finite area $A$. Write $\ell$ for the infimum of lengths of nonconstant closed geodesics. We produce actual geodesics, so attainment of this infimum is unnecessary.

**Theorem A.** There exists a nonconstant closed geodesic of length $l$ satisfying

$$
 \frac{l^2}{A} <
 \begin{cases}
 64/3 &\text{on the plane},\\[2mm]
 400/(8+33\sqrt2) &\text{on the cylinder}.
 \end{cases}
$$

**Theorem B.** For metrics of revolution on either surface there is such a geodesic with $l^2<\pi A$. On each topology the supremum of $\ell^2/A$ in this class is exactly $\pi$.

Theorem A reduces the squared constants $32,8$ in [1]. The proposed universal constant $2\sqrt3$ remains open for each topology. No optimality is claimed for Theorem A.

The main idea is that in the absence of a short closed geodesic, short loops carry labels that survive shortening. A pair of loops sharing a point gives a four-valent minimization problem. Its balance condition in dimension two forces a geodesic, giving an addition law on the plane and an intersection obstruction on the cylinder. On the plane we compare a distance circle to a minimizing loop one sector at a time. On the cylinder we use two simultaneous diagonal slices and charge their lengths against area. Section 7 gives a separate action argument for Theorem B.

## 2. Lines, circles and ends

All lengths are Riemannian. We use Jordan separation and winding with a fixed positive orientation. An essential loop on a cylinder means one of nonzero winding. An embedded essential circle separates the two ends.

A complete noncompact surface has a minimizing ray from any point. On a cylinder take a minimizing line $\tau$ by limiting minimizing segments between points escaping to opposite ends, with time zero on a fixed separating circle. Its two half-rays go to the respective ends, since after a bounded parameter interval the segments cannot revisit the circle. These compactness arguments use Hopf–Rinow. Rays and lines have unit speed throughout.

On the plane fix a point $y$ and a minimizing ray $\tau$ from $y$. For $t>0$ let $w(t)$ be the infimum of lengths of loops through $\tau(t)$ winding nontrivially about $y$ in $M\setminus\{y\}$. On the cylinder take $t\in\mathbb R$ and use essential loops in $M$. This function is positive by local contractibility and 2-Lipschitz by insertion of the path along $\tau$ and its reverse. We will use the estimates

$$
 \int w(t)\,dt\le A,\qquad w(t)\longrightarrow0
 \quad\text{at each infinite end of the parameter interval}.              \tag{1}
$$

**Level sets.** On the plane use distance from $y$, initially on a parameter interval $[a,b]\subset(0,\infty)$. On the cylinder to estimate the integral on $[-R,R]$, choose $S>R$ with $2(S-R)>\sup_{[-R,R]}w$ and $T>S+1$, and use distance from $\tau(-T)$ minus $T$. The distance is smooth in a neighborhood of the relevant segment of $\tau$ (take $[-S,S]$ on the cylinder) since minimizing segments continue minimizing beyond it.

On a compact region containing the relevant closed balls and a buffer, approximate the function within $\epsilon$ uniformly by a smooth function with gradient norm at most $1+\epsilon$, unchanged near the indicated segment and slightly beyond. For this elementary smoothing use small coordinate convolutions in finitely many charts with metric distortion as close to one as desired, then a smooth partition of unity. Derivatives of the partition multiply uniform errors and can be made harmless. Use the original smooth function near the protected segment. The buffer ensures no relevant level reaches the outer boundary. Take the uniform error smaller than the extra margin along the protected ray around the parameter interval, so no extra hits occur there. This construction also protects finitely many compact subsegments of minimizing rays from the distance origin, away from the origin.

For a regular value $t$ the component through $\tau(t)$ is a smooth circle. On the plane it meets the ray only once, so surrounds $y$. On the cylinder a component of length $<2(S-R)$ cannot meet the line outside $[-S,S]$ by line minimality, hence is essential by its single crossing. A longer component already has length at least $w(t)$. Thus on each interval $I$ under consideration the smooth approximation $g$ gives

$$
 \int_I w(t)\,dt \le \int_I \mathcal H^1(g^{-1}(t))\,dt
 = \int_{g^{-1}(I)}|\nabla g|\,dA \le (1+\epsilon)A .
$$

Smooth coarea and Sard's theorem give (1) on letting $\epsilon$ tend to zero and exhausting the parameter interval. The limits follow by Lipschitz continuity and integrability. On the plane the same construction on unit intervals tending to infinity gives surrounding circles escaping every compact set with lengths tending to zero, since the areas of the corresponding buffered shells tend to zero.

**Minimizers.** The infimum is achieved on the cylinder and, on the plane, whenever $w(t)<2t$. A minimizing sequence at constant speed stays in a compact ball and, in the plane case, a positive distance from $y$. Use uniform convergence of a subsequence and stability of winding. The minimizer is geodesic except possibly at $p=\tau(t)$. It meets $\tau$ only at $p$. Indeed if there is another hit, close each of the two pieces by the corresponding segment of $\tau$. At least one resulting loop has nonzero winding. The replacement strictly saves length, since an arc realizing equality would follow $\tau$ by uniqueness of a minimizing segment on a line or in the interior of a minimizing ray. It would then continue on that geodesic, impossible for this loop (on the plane it cannot pass through $y$). An interior return to $p$ is ruled out by simply deleting one of the two pieces. Tangency at the base is impossible by the same geodesic uniqueness.

Slit along $\tau$, deleting $y$ on the plane. The slit surface is a strip. Indeed a proper simple line joining the two ends of an open annulus compactifies to a simple arc between its added endpoints on a sphere. Cutting along that arc gives a disk with the two end vertices deleted. A loop missing the slit except at $p$ has winding zero if it returns on the same bank and absolute winding one if it returns on the other, by a small transverse perturbation at $p$. Our arc must therefore join distinct copies of $p$. A subloop in the strip could be deleted, so the minimizer is simple. Two distinct minimizers at $p$, oriented alike, are disjoint off $p$. At an interior meeting their initial lengths must agree by splicing in the strip, and the splice must be smooth there, forcing coincidence.

**Locally convex tails.** There are arbitrarily far out closed neighborhoods of each end bounded by an embedded geodesic loop with inward angle at most $\pi$ on the end side. Parameterize the ray or the corresponding half of the line towards that end. Start at positive time and take the first hit of a small value of $w$ below its starting value. As the value decreases to zero the hitting point escapes. The preceding minimizer applies. If the angle were strictly smaller than $\pi$ towards the starting side, a short chord cutting off the corner would yield a shorter winding loop meeting $\tau$ slightly earlier, contrary to the first hit. Indeed the two incident germs lie on opposite sides of the transverse line and its earlier direction lies inside that corner. A wedge bounded by geodesics at angle at most $\pi$ is locally convex by intersection of geodesic half-neighborhoods in a strongly convex ball. Thus short minimizing chords between nearby points of a closed tail stay there locally. Compactness of its boundary gives a uniform scale there. Choose disjoint tails, excluding $y$ on the plane, and write $K$ for the compact complement of their interiors.

## 3. Labels of short loops

For Sections 3–6 suppose there is **no nonconstant closed geodesic of length less than $B$**. Work with rectifiable loops of length $<B$, using only essential ones on the cylinder. On the plane loops may pass through $y$. Use equivalence by continuous free homotopies in the uniform topology with a common length bound $b<B$. Uniformly close loops in a fixed compact set with lengths $\le b<B$ are equivalent when sufficiently close. Join corresponding points by short geodesics. In orthonormal frames the endpoint derivatives of interpolation at fraction $s$ have norms bounded by $1-s+o(1)$ and $s+o(1)$ uniformly, by smoothness at the diagonal. The resulting length is bounded by the corresponding weighted sum. This applies to rectifiable paths by simultaneous parameterization by the sum of their arc lengths. Changes of speed and basepoint have no effect.

On the plane prescribe label zero to a constant loop and to a loop in the chosen closed tail prescribe its winding about $y$. On the cylinder prescribe to loops in the two closed tails their respective signs. We claim these prescriptions extend uniquely to labels $n$ constant on equivalence classes.

**Existence of representatives.** Minimize length in any class. An escaping minimizing sequence gives a representative in a tail. Otherwise along a subsequence meeting a fixed compact set, constant speed and compactness give a minimizing loop in the class by the close-loop comparison. Short replacements on any subarc, also across the parameter origin, show that it is constant or a closed geodesic. Replacing a short arc by its chord is a nonincreasing homotopy by sliding the endpoint of the replaced arc. The geodesic alternative is excluded, and constants are excluded on the cylinder.

**Consistency.** No uniform injectivity radius at infinity is needed. Suppose a homotopy as above connects two prescribed representatives. Its image is compact. Uniform continuity permits a common fine subdivision for which each sampled subarc sits in a small strongly convex ball. Join successive samples by short minimizing segments. The new polygons are homotopic to the old loops by short replacements, so in particular every cylinder polygon remains essential. This gives a continuous family of polygons of length $\le b$ preserving the endpoint prescriptions by local convexity. Reparameterize by constant speed and resample at $N$ equally spaced times for large even $N$, joining by minimizing segments again. These operations are continuous in the vertices, also when edges disappear or total length tends to zero. At the two endpoints short replacements preserve winding in the tail, or preserve constancy. The discrete energy

$$
 E=N\sum_{i\bmod N}d(v_i,v_{i+1})^2
$$

is at most $b^2$. In particular length is at most $b$, and every edge has length at most $b/\sqrt N$.

Use alternating updates, first the even vertices and then the odd. For a full update replace a vertex by the midpoint of its neighbors. To localize, take a continuous cutoff of distance to $K$ equal to one up to $2b+2$ and zero beyond $2b+3$. Move each vertex that fraction along the segment to its proposed midpoint, leaving zero-cutoff vertices unchanged. Choose $N$ sufficiently large that throughout the compact $(4b+7)$-neighborhood of $K$, every triple at successive distances $\le b/\sqrt N$ admits these operations in strongly convex small balls. There squared distances to nearby points are strictly convex along segments by the positive diagonal Hessian. Each half-step is continuous and nonincreasing in energy, strictly decreasing for each moved vertex. In fact the midpoint uniquely minimizes the sum of squared distances to the neighbors by the triangle inequality and the quadratic mean inequality, and strict convexity applies on the segment moving towards it. Nonadjacent vertices affect disjoint sets of edges in each half-step. Outside the cutoff, edges with unchanged endpoints retain their original minimizing geodesics, even if the local injectivity radius is small. All edges incident to a moved vertex are inside the enlarged set, with unique new joins. This also gives continuity where motion switches off. Polygons contained in a closed tail stay there with the same winding by the short chord property throughout the motion. Constants stay constant.

For any $\eta>0$ there is a uniform positive drop per sweep on polygons meeting $K$ with $\eta\le E\le b^2$, if this set is nonempty. All such polygons lie in a compact neighborhood, both half-steps are full there, and zero drop would mean each vertex is the midpoint of its neighbors. That gives a constant or a smoothly closed geodesic of length $\le b$. Compactness of the vertex tuples proves the assertion.

After uniformly finitely many sweeps each polygon is therefore contained in a closed tail or has $E\le\eta$ and meets $K$. Indeed once in a closed tail it stays there, and otherwise it must meet $K$ at every step. Choose $\eta$ so small that the latter polygons lie in contractible balls near $K$ and, if also in a plane tail, have winding zero about $y$ (the tail is separated from $y$). They cannot be essential on the cylinder. Assign these small polygons label zero on the plane. The conditions “in a given closed tail” and “meets $K$ with $E\le\eta$” are closed along this final path. Winding is continuous on each tail condition and the labels agree on overlaps. The path therefore has constant label, proving consistency. In particular $n$ is locally constant under the close-loop comparison. Reversal negates the plane label and preserves the cylinder sign by applying it to representatives.

**Sector and disk rule.** A short loop in a closed plane sector bounded by two minimizing rays from $y$ making angle $\le\pi$ on that side has label zero. Minimize over deformations in that sector. In the compact limit case short interpolations stay in the sector, and any nonconstant minimizer is an ambient geodesic by local convexity. An escaping loop there has winding zero since it misses a ray from $y$ outside the sector. The same argument gives label zero for loops in a compact disk with locally convex geodesic boundary and corners, even if the disk maps to the plane by identifying two vertices, provided each point has a neighborhood mapped isometrically onto a locally convex patch. Minimize in the intrinsic disk and project. Short interpolations there agree on overlapping patches by local uniqueness.

## 4. The common-point lemma

For two loops $\alpha,\beta$ sharing a point with $|\alpha|+|\beta|<B$ we have

$$
 \begin{array}{ll}
 n(\alpha\beta)=n(\alpha)+n(\beta) &\text{on the plane},\\
 n(\alpha)=n(\beta) &\text{on the cylinder if both are essential}.
 \end{array}                                                        \tag{2}
$$

Concatenate at the specified point. To prove (2), minimize total length among violating pairs if any exist. Their infimum is at most the cost of the initial violation, strictly below $B$. They cannot escape as a pair since the prescriptions in a tail satisfy (2). Their diameters are bounded, so compactness and constant-speed parameterization of each loop based at the joint give a limiting pair. It is still a violation by close-loop comparison applied also to the concatenation on the plane. Neither loop can be constant. Variations away from the joint show that each loop is geodesic on its open interval. Varying the joint with the four adjacent small segments replaced by chords shows by first variation that the four outgoing unit vectors sum to zero. These variations retain the violation because all the relevant labels are locally constant.

Four unit vectors in a Euclidean plane summing to zero pair into opposites. If the sum of the first two is nonzero, that sum determines the unordered pair by intersection of two unit circles, and the negated remaining pair has the same sum. The zero case is immediate. Following opposite continuations now produces a nonconstant smooth closed geodesic of length at most the total, a contradiction. This proves (2).

On the plane we will use (2) in a triangle of paths. For three paths between the same two points take the three loops given by their pairwise differences. If any two loop lengths sum to less than $B$, the label of the oriented sum is the sum of labels, since the common path cancels by retracting a backtrack. The third length is bounded by that sum. This also applies to boundary loops of adjacent cells with a common path, even if the diagram is mapped noninjectively. We always count lengths with multiplicity before cancellation.

## 5. The plane

Assume $A\le 3B^2/64$. We will derive a contradiction.

### 5.1. A center with two or three rays

There is a point $y$ admitting two or three minimizing rays whose cyclic angles are all at most $\pi$. For details, take a minimizing ray $\rho$ from an arbitrary origin and put

$$
 b(x)=\lim_{s\to\infty}(d(x,\rho(s))-s).
$$

The limit exists by monotonicity and is 1-Lipschitz. On the small escaping circles of Section 2 about the origin, $b$ tends uniformly to $-\infty$, since each meets $\rho$ and $b(\rho(t))=-t$. Choose one such circle $C$ meeting $\rho$ at time $t_C$, with $-t_C+|C|<0$. Choose $y$ maximizing $b$ on the compact disk of $C$. Since $b$ is zero at the origin and negative on $C$, this gives an interior local maximum.

For every unit $v$ at $y$, put $x_j=\exp_y(\epsilon_j v)$ with $\epsilon_j\downarrow0$. Take minimizing segments from $x_j$ to $\rho(s_j)$ for $s_j\to\infty$ so large that
$d(x_j,\rho(s_j))-s_j\le b(x_j)+\epsilon_j^2\le b(y)+\epsilon_j^2$.
A subsequence limits to a minimizing ray from $y$ with initial direction $u$. Cutting these segments at a fixed small distance from $x_j$ and using first variation of the short initial distance from $y$ gives

$$
 b(y)\le d(y,\rho(s_j))-s_j
 \le b(y)+\epsilon_j^2+\epsilon_j\langle u,v\rangle+o(\epsilon_j).
$$

Thus $\langle u,v\rangle\ge0$. The compact set of ray directions at $y$ has zero in its convex hull by separation. By planar Carathéodory choose two or three, taking a minimal subset. In the two-ray case the two directions must be opposite. Distinct rays are disjoint away from $y$ by minimality and the strict shortening of corners. They divide the plane into the closed locally convex sectors used in Section 3.

### 5.2. A short enclosing circle

We can choose a smooth embedded circle $H$ around $y$, of length $h$, meeting each chosen ray once at distance $r$ from $y$, with

$$
 h<2r,\qquad 4r+\tfrac23 h<B.                                          \tag{3}
$$

Indeed define $m(r)=\min(2r,\tfrac32(B-4r))$ on $[0,B/4]$. The two lines meet at $3B/16$ and

$$
 \int_0^{B/4}m(r)\,dr=3B^2/64 .
$$

The closed ball of radius $B/4+1$ has strictly smaller area than $A$. Use the plane smoothing construction of Section 2 for distance from $y$, preserving all the finitely many ray segments, on $[a,B/4]$ with $a>0$ small. Choose $a$ and the smoothing error small enough that the coarea upper bound on this interval is strictly below the integral of $m$ there. A regular level has total length less than $m(r)$. Its surrounding component meets every chosen ray once, since each has only one level hit and must cross that component. Orient $H$ positively. This gives (3).

### 5.3. Comparing with a minimizing loop

Choose one of the rays as the first ray, with the specific choice below. For $t\ge r$ we have $w(t)\le h+2(t-r)<2t$ by following this ray to $H$. Also $w(t)\le \sqrt{2A}$. In fact the tent $(w(t)-2|s-t|)_+$ is supported in the positive half-line, with integral $w(t)^2/2$, so use (1). In particular $2w(t)<B$ by the assumed bound on $A$.

Every positively oriented minimizer defining $w(t)$ has label one. To see this, first compare any two distinct minimizers at the same $t$. They are nested Jordan loops meeting only at the base, by Section 2. The region between them, split open at that point into two vertices, is a compact disk bounded by their two geodesic arcs. At each split vertex the intervening angle is less than $\pi$ since the two corresponding outgoing germs are in the same open half-plane cut out by the first ray. More explicitly, slit along the ray from $y$ to infinity. The two minimizing arcs join the same copies of the base in this strip, and at each end they enclose a wedge inside the strip half-plane. Their difference therefore has label zero by the disk assertion of Section 3. Equation (2) gives equal labels. As $t$ varies the common label is locally constant, since converging base parameters give subsequential uniform convergence of minimizers to minimizers by $w(t)<2t$ and continuity of $w$. For large $t$ the minimizer lies in the chosen tail, proving the assertion.

Let $G$ be such a minimizer at $r$, of length $w\le h$. It meets every other chosen ray exactly once. Indeed it must meet it, and two hits would bound a subarc avoiding the first ray. This subarc could be replaced by the segment of the other ray without changing winding, since both paths miss the slit. The shortening is strict by uniqueness unless the arc runs on that ray. In the outgoing direction it would then have to follow the ray all the way back to the basepoint on the first ray, which is impossible. This also excludes tangencies. Thus $G$ and $H$ each break up into one arc per sector.

### 5.4. Length bookkeeping

First take three rays. Number cyclically, with sectors $i$ between rays $i$ and $i+1$ (indices modulo three). Arrange the numbering **before** choosing $G$ so that the longest $H$ arc is in sector 3. Denote the arc lengths by $h_i,w_i$ respectively on $H,G$. On the rays join the corresponding vertices by radial paths of lengths $d_i$. We have

$$
 d_1=0,\qquad d_2\le w_1,\qquad d_3\le w_3,\qquad
 d_3\le w_1+w_2 .
$$

Indeed the change of distance from $y$ is bounded by the length along $G$ from its first vertex, in either direction.

Take $T_i$ to be the sector loop made of the $H$ arc and the two radii to $y$. Its label is zero. Joining $T_1,T_2$ costs $4r+h_1+h_2\le4r+2h/3<B$. Joining their union to $T_3$ can use the sum of $H$ and the shorter of the union boundary and $T_3$, costing at most $h+2r+h/2<B$ by (3). By the triangle rule this forces $n(H)=0$.

Next let $U_i$ be the loop of the $H$ arc, the reversed $G$ arc and the two radial joins in sector $i$. It has label zero. Each length is at most $h_i+w$, since

$$
 w_1+d_2\le w,\qquad w_2+d_2+d_3\le w,\qquad w_3+d_3\le w
$$

(the first also uses $d_2\le w_2+w_3$). Joining $U_1,U_2$ costs at most $2w+2h/3$. The combined boundary $U_{12}$ has length at most $h_1+h_2+w$ by $d_3\le w_3$.

Change arcs 1 and 2 of $G$ to those of $H$ using $U_{12}$. The cost $w+|U_{12}|$ is at most $8h/3$. The mixed loop $P$ follows $H$ in sectors 1 and 2, the radial join on ray 3, and $G$ in sector 3. It has length $h_1+h_2+d_3+w_3\le 2h/3+w$ and label one. In the last triangle $P,U_3,H$ use $P,H$, costing at most $8h/3$. The triangle rule now forces $n(H)=1$. Here the identities with orientation are

$$
 n(U_{12})=n(U_1)+n(U_2),\qquad
 n(P)=n(G)+n(U_{12}),\qquad n(U_3)=n(H)-n(P).
$$

The last equality uses $H$ and the reverse of $P$ as inputs. In particular we never need to bound $|P|+|U_3|$ by $B$. All these uses are legitimate since $8h/3<4r+2h/3<B$ by (3). This contradicts $n(H)=0$.

For two rays number so that $h_1\le h/2$. In the triangle $H,T_1,T_2$ use $H,T_1$ at cost $\le2r+3h/2$. Here $d_2\le\min(w_1,w_2)$. Change just arc 1 of $G$ to that of $H$ at cost $w+|U_1|\le2w+h_1$. The mixed loop has length at most $w+h_1$, so the final triangle with $H$ costs at most $h+w+h_1$. These are below $B$ for the same reasons. The identical contradiction proves the plane part after setting $B=\sqrt{64A/3}$.

## 6. The cylinder

Scale the metric so $B=4$. We prove that absence of a geodesic of length $<4$ implies

$$
 A>A_*=\frac{8+33\sqrt2}{25}.
$$

Assume to the contrary that $A\le A_*$. Use $w$ on the minimizing line of Section 2.

### 6.1. Balancing the two seam lengths

At a parameter with $w(t)<2$, give $t$ the sign of a minimizing essential loop. All essential loops of length $<2$ through that point have the same sign by (2). The sign is locally constant on this open set, since one can attach a short out-and-back segment along the line. It differs at the two extremes by (1) and the tail prescriptions. Thus some $w(t)\ge2$. Translate the parameter to make such a point zero. Then

$$
 w(t)\ge (2-2|t|)_+,\qquad
 0\le D=A-2\le A_*-2<19/100.                                         \tag{4}
$$

Every $t$ with $|t|\ge 1/10$ satisfies $w(t)<2$. Otherwise the maximum of the tents at $0,t$ has integral at least $2+2/10-(1/10)^2/2>2+19/100$. Indeed for separation $d\le2$ the overlap has area $(2-d)^2/2$ and for $d\ge2$ it vanishes. The two outer intervals therefore carry opposite signs.

Put

$$
 t_+(s)=(s+1)/2,\quad t_-(s)=(s-1)/2,\quad
 f(s)=w(t_+(s))-w(t_-(s)).
$$

This function is 2-Lipschitz. It has a zero $s_0$ in $[-1/5,1/5]$. For if $f(1/5)\ge0$, then $w(3/5)\ge w(-2/5)\ge6/5$. Consider just the additional tent of height $6/5$ there. Its excess over the old envelope rises linearly from zero to $2/5$ on $[1/2,3/5]$, stays at $2/5$ up to $1$ and falls to zero at $6/5$. Its integral is $1/50+4/25+1/25=11/50$. Reflection handles the other endpoint. For

$$
 I=[s_0-r,s_0+r],\qquad r=3/5,
$$

we have $|s|\le4/5$, the two parameters $t_\pm(s)$ carry opposite signs, and $|f(s)|\le 2|s-s_0|$.

### 6.2. A rectangle and two crossing slices

Truncate the cylinder far down each end along the small simple loops of Section 2 based on the line, at parameters of absolute value greater than 5 and lengths less than 1. Cut the compact annulus along the line segment between the bases to obtain a disk $Q$ with two copies of the line called left and right seams. Use the intrinsic length metric on this piecewise smooth disk. Define a function $T$ on both seams by the original parameter $t$, and a function $X$ by

$$
 X_L(t)=-(1-|t|)_+,\qquad X_R(t)=(1-|t|)_+ .
$$

Both are 1-Lipschitz for the intrinsic metric. For $T$ this is line minimality, and for $X$ on opposite seams with both parameters in $[-1,1]$ a path across, extended on the two seams to zero, would give an essential loop there. Thus its length is at least $2-|t|-|t'|$. If one parameter is outside, use $|t-t'|$. The assertion about an arbitrary path across follows also by lifting the cut disk to the universal cover of the cylinder, where its two seams lie on consecutive lifts of the line. Extend each function with Lipschitz constant one by the infimum of boundary values plus distance, and clip $X$ to $[-1,1]$. On the two end arcs $|T|>4$ and the sign is fixed.

Let $u=T+X$ and $v=T-X$. For $-1<s<1$, the $u=s$ boundary hits are left at $t_+(s)$ and right at $t_-(s)$, while $v=s$ has the reverse pattern. There are no others. For almost every such $s$ each level contains a rectifiable simple arc between its hits, internal except at its ends. Here are details to justify this claim for Lipschitz levels. Coarea gives finite one-dimensional Hausdorff measure for almost every level. For either function approximate uniformly by piecewise linear functions on increasingly fine triangulations of the disk. For a fixed $s$ keep the exact piecewise linear boundary trace on the seams in their parameter, including its breakpoints, and choose subdivisions and interior values avoiding $s$ at vertices. The end arcs have values strictly on one side each and can be interpolated. The piecewise linear level contains an arc between the two hits by the degree-two condition at interior crossings of edges. A Hausdorff limit along a subsequence is a compact connected subset of the exact level containing both hits.

For clarity, a compact connected set of finite $\mathcal H^1$ containing distinct points contains a rectifiable arc between them. Take finite open covers by sets of diameter at most $\delta$ with bounded total diameter using the Hausdorff measure definition, and a simple chain through the cover between the points, with overlaps on the set. Successive overlap points give a polygonal path in the ambient length disk with bounded length and distance $O(\delta)$ from the set. A uniform limit after constant-speed parameterization gives a rectifiable path in the set. Minimizing length there removes repeated points. The simple arc has length at most the level measure. As the only boundary hits are its endpoints it lies otherwise in the interior.

For almost every $s\in I$ choose these two arcs. They must intersect by alternation of endpoints. Split both at an intersection. Join the two upper arms and the two lower arms, respectively. After regluing the seams these are essential loops through $\tau(t_+(s))$ and $\tau(t_-(s))$ sharing the intersection. Denote their lengths by $a_+,a_-$ and the corresponding values of $w$ by $w_+,w_-$. Then

$$
 a_++a_-\ge 4-|w_+-w_-|.                                              \tag{5}
$$

Indeed if the sum is $<4$, the two loops have the same sign by (2). At least one has sign opposite to the minimizing loop at its seam point, say the upper one. Then $a_++w_+\ge4$ by (2) and $a_-\ge w_-$. The other case is symmetric. This proof does not require the arms to intersect just once.

By coarea, writing $p=|\nabla u|,\ q=|\nabla v|$ almost everywhere, we obtain

$$
 \int_Q ({\bf1}_{u\in I}p+{\bf1}_{v\in I}q)\,dA
 \ \ge\int_I(4-2|s-s_0|)\,ds=8r-2r^2.                                \tag{6}
$$

No measurable choice of arcs is needed, since the inequality concerns the full level measures.

### 6.3. Charging the two slices against area

Write $J=|\det d(X,T)|\le1$. The map $(X,T)$ covers the open diamond $|X|+|T|<1$ by boundary degree. Indeed the two end traces can be straightened where $|T|>4$, and the seams trace the two sides of the diamond with the remaining vertical segments canceling. In $(u,v)$ coordinates this diamond is the square $(-1,1)^2$, with area element $du\,dv/2$ in the target $(X,T)$ plane. By the Lipschitz area formula, the integrals of $J$ on the parts where **neither** and **exactly one** of $u,v$ belong to $I$ are at least

$$
 2(1-r)^2,\qquad 4r(1-r),                                             \tag{7}
$$

respectively. Extra preimages only increase these bounds.

Pointwise $p^2+q^2\le4$ by the parallelogram identity, and $2J\le pq$. Write $C=2\sqrt2$. Where both indicators in (6) are one, the integrand is at most $C$. Where neither is one it is zero, hence at most $C-CJ$. Where just $p$ is counted, use

$$
 2(p+\tfrac54 J)
 \le 2p(1+\tfrac58q)
 \le p^2+(1+\tfrac58q)^2
 \le 5+\tfrac54q-\tfrac{39}{64}q^2
 \le 5+\tfrac{25}{39}<2C .
$$

The same holds with $p,q$ exchanged. The single-indicator region has positive area by (7), so (6) and (7) give strictly

$$
 8r-2r^2 < CA-2C(1-r)^2-5r(1-r).
$$

For $r=3/5$ this gives

$$
 A>2(1-r)^2+\frac{8r-2r^2+5r(1-r)}{2\sqrt2}
   =\frac{8+33\sqrt2}{25},
$$

a contradiction. Scaling an arbitrary cylinder to area $A_*$ now gives Theorem A.

## 7. The sharp constant for metrics of revolution

Here the metric has the form

$$
 ds^2+F(s)^2d\theta^2,\quad \theta\in\mathbb R/(2\pi\mathbb Z),
 \qquad A=2\pi\int F(s)\,ds,
$$

with $s\in\mathbb R$ on the cylinder or $s\in[0,\infty)$ with a smooth pole at zero on the plane. The profile is smooth and positive away from the pole. These are the usual global coordinates for rotational invariance, obtained by following a unit meridian perpendicular to the orbits and translating by rotations. Equivalently, on the open orbit interval a shift of angle by a function of the interval coordinate removes the cross term, and one then uses arclength. We impose no monotonicity, curvature bound or embeddedness in Euclidean space.

Set $L=\sqrt{\pi A}$ and $b=L/(2\pi)$. If $F$ has a positive critical value below $b$ the corresponding parallel suffices. Suppose otherwise. For every $0<c<b$, the set $\{F>c\}$ is a single nonempty bounded interval with simple endpoints. Indeed $F$ has arbitrarily small values toward each infinite end by integrability and is zero at a pole. Taking a point of positive value between smaller values gives an interior maximum, hence some value at least $b$. Two separated components above $c$ would give a positive critical minimum at most $c$. Unbounded intervals above $c$ contradict finite area and endpoint criticality is excluded.

Define the radial action

$$
 R(c)=2\int_{F>c}\sqrt{1-c^2/F^2}\,ds,\qquad c>0 .
$$

For $c\in(0,b)$ it satisfies

$$
 -R'(c)=2\int_{F>c}\frac{c\,ds}{F^2\sqrt{1-c^2/F^2}}=\Theta(c).            \tag{8}
$$

To justify the derivative locally, use $z=F(s)$ near each simple endpoint. In these coordinates the integrand vanishes like $\sqrt{z-c}$ with smooth factors and its partial derivative has an integrable inverse square root. One can integrate the partial derivative first in $c$ for the positive-part integrand and interchange integrals, with continuity by translation $z-c$. For $c$ near a fixed $c_0\in(0,b)$ the varying supports are inside the bounded interval $\{F>c_0/2\}$. The rest of that compact closure stays away from the level $c_0$ after removing the endpoint neighborhoods. For all $c>0$ continuity of $R$ follows by dominated convergence using $\{F>c/2\}$ of finite measure locally in $c$.

A unit geodesic of positive angular momentum $F^2\dot\theta=c$ satisfies $\dot s^2=1-c^2/F^2$. For $0<c<b$ it oscillates between the simple endpoints. It reaches each in finite time and turns there since $\ddot s=c^2 F'/F^3$ is nonzero there. Its angle advance in one full oscillation is (8) and the elapsed length is

$$
 P(c)=2\int_{F>c}\frac{ds}{\sqrt{1-c^2/F^2}}
      =R(c)+c\Theta(c).
$$

In particular a critical point of $R(c)+2\pi c$ gives a closed geodesic of that length, with both position and velocity recurring.

Tonelli and the area of a quarter unit disk give

$$
 \int_0^\infty R(c)\,dc
 =2\int F(s)\,ds\int_0^1\sqrt{1-z^2}\,dz
 =A/4.
$$

As $c\downarrow0$, $R(c)\to\infty$ by monotone convergence on a meridian of infinite extent. If $R(c)+2\pi c\ge L$ for all $0<c<b$, the action integral would thus be strictly larger than

$$
 \int_0^b (L-2\pi c)\,dc=L^2/(4\pi)=A/4.
$$

So this sum falls below $L$ and attains a minimum there at an interior point of $(0,b)$, since the endpoint value at $b$ is at least $L$. This proves the upper bound. The infinite meridian supplies the strictness in this version of the action argument.

**Sharpness within the class.** Start with the round unit sphere, writing $z=F\in(0,1)$ on each hemisphere with $|ds/dz|=(1-z^2)^{-1/2}$. On one or both hemispheres replace this derivative in absolute value by

$$
 a_\epsilon(z)=(1-z^2)^{-1/2}+\epsilon\,\chi(z/\epsilon)/z ,
$$

where $0<\epsilon<1/2$ and $\chi$ is a smooth cutoff between zero and one, equal to one near zero and zero for argument at least one. Delete the modified poles. The metric is unchanged near the equator and at any retained pole, and is complete by logarithmic divergence. Each modified hemisphere adds area
$2\pi\epsilon\int_0^\epsilon\chi(z/\epsilon)\,dz\le 2\pi\epsilon^2$.
Thus $4\pi<A\le4\pi+2\pi k\epsilon^2$ when $k$ hemispheres are modified. Its only critical parallel is the equator of length $2\pi$. Zero angular momentum gives an escaping meridian, also if it first passes through a retained pole. For $0<|c|<1$ each full oscillation takes at least its round length, since the positive time integrand in $z$ only increases. The round length is

$$
 4\int_{|c|}^1\frac{z\,dz}{\sqrt{z^2-c^2}\sqrt{1-z^2}}
 =2\int_0^1\frac{dx}{\sqrt{x(1-x)}}=2\pi,
 \quad x=(z^2-c^2)/(1-c^2).
$$

A closed nonparallel must complete at least one oscillation to repeat its radial state. Thus $\ell=2\pi$ throughout this family, and $\ell^2/A\to\pi$ as claimed.

## 8. Dependencies and scope

The geometric arguments above use standard Hopf–Rinow compactness, normal and convex neighborhoods, first variation, Arzelà–Ascoli, Jordan separation and the planar arc form of the Schoenflies theorem, degree on a disk, Sard's theorem, Rademacher's theorem, the area and coarea formulas for Lipschitz maps in dimensions two and one, planar convex separation and Carathéodory's theorem, and elementary measure and integration results. Area and coarea are used in local Riemannian charts with the induced area and length measures. The piecewise smooth boundary of the slit disk contributes no area. No min–max theorem on a singular compactification or convergence theorem for curve shortening at infinity is assumed.

The minimizing line, coarea and geodesic loop strategy has a precedent in [1]. The contributions proposed here are the common-point label argument, the sector comparison with its length costs, and the paired diagonal estimate. Reference [2] concerns three and more punctures. Reference [3] proves a sharp $\pi$ bound for **closed** spheres of revolution and uses a generating function for a return map. Section 7 applies the related critical-action principle directly on infinite meridians and constructs examples for both noncompact topologies. These references provide context. None of their main estimates is an input to the proofs.

1. [The Length of the Shortest Closed Geodesic on a Surface of Finite Area](https://arxiv.org/abs/1912.07711), especially Sections 2.1–2.4.
2. [Sharp upper bounds on the length of the shortest closed geodesic on complete punctured spheres of finite area](https://doi.org/10.4171/RMI/1362), introduction and Theorem 1.1.
3. [Sharp systolic inequalities for Riemannian and Finsler spheres of revolution](https://arxiv.org/abs/1808.06995), especially Sections 2–4.

The accompanying exact checks address finite identities, word cancellations, length budgets and constants. The continuum arguments are mathematical proofs offered for expert scrutiny. The remaining gap to the conjecture is the general metric range between $2\sqrt3$ and the corresponding bound in Theorem A. No counterexample is asserted.
