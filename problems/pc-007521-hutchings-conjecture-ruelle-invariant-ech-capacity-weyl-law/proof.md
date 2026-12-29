# The subleading ECH Weyl law for toric boundaries with almost everywhere irrational tangent

**PC-7521 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Use moment coordinates $(x,y)=(\pi |z_1|^2,\pi |z_2|^2)$ and angles in turns. Write
$$
 v(s)=(1-s,s),\qquad \gamma(s)=r(s)v(s),\quad 0\le s\le1,
 \qquad \Omega=\{w v(s):0\le w\le r(s)\}.
$$
Here $r$ is smooth and positive. This parametrizes nice star-shaped toric domains $X=X_\Omega$ including ones with overhangs. Indeed, radial projection identifies their boundaries with the sphere, and a smooth torus-invariant function on the sphere is smooth in the squared modulus of the second coordinate. At either axis this follows by restricting to a real transverse radius and using smooth evenness. Conversely the equation $x+y=r(y/(x+y))$ is smooth near the boundary and radially transverse. Set
$$
 a=r(0),\qquad b=r(1),\qquad V=|\Omega|=\tfrac12\int_0^1r^2\,ds.
$$
For a nonzero vector $w$, put $F(w)=|\lambda|$ if $w=\lambda m$ for a primitive integer vector $m$, and zero for an irrational direction. Put $F(0)=0$ and define
$$
 M=\int_0^1 F(\gamma'(s))\,ds.
$$
Thus each rational tangent contributes its Euclidean arclength divided by the Euclidean norm of its primitive direction. This measurable quantity includes tangencies on sets of positive measure even when those sets contain no interval.

**Theorem.** For every such $X$, with $e_k=c_k(X)-2\sqrt{kV}$,
$$
 \operatorname{Ru}(X)=a+b,\qquad
 -\frac{a+b+M}{2}\ \le\ \liminf e_k
 \ \le\ \limsup e_k\ \le\ -\frac{a+b-M}{2}.                 \tag{1}
$$
In particular the conjectured limit holds whenever the tangent is irrational almost everywhere. Equivalently, periodic Reeb trajectories then occupy zero contact volume. No sign restriction is made on slope or curvature. Both endpoints in (1) are attained for a ball.

There is a quantitative version. Write $\theta(s)$ for the unoriented direction of $\gamma'(s)$ with angular distance modulo $\pi$. If for some $0<\eta\le1$ and all directions $\phi$ and $0<d<1$,
$$
 |\{s:\operatorname{dist}(\theta(s),\phi)<d\}|\le C d^\eta,               \tag{2}
$$
then
$$
 e_k=-\frac{a+b}{2}+O_X\big(k^{-\min(1,2\eta)/32}\big).                 \tag{3}
$$
Constants may depend on the data of (2). In particular the rate $O_X(k^{-1/32})$ holds on a $C^\infty$ open dense set of toric profiles, including profiles with changes of curvature. These estimates are not optimized.

**Scope.** This proves a generic result within the toric family. Genericity in the space of all nice star-shaped domains remains open. The latter space allows arbitrary smooth radial functions on the three-sphere. Torus-invariant functions form a closed subspace with empty interior there.

**Idea.** Pack both the moment region and its complement by triangles. For a triangle, a lattice polygon of small action fits inside a small translated dilate of the triangle. Count lattice points in that dilate by columns. To keep the errors from the internal edges small we use two different mesh sizes. Each narrow sector has one movable interior vertex. Its long connections need good rational approximations with large denominator. There are many more short connections, but they can tolerate smaller denominators. The only contributions left at constant order come from the actual boundary. A choice of the last index in a ball capacity plateau converts the complement estimate to the opposite inequality.

## 2. ECH input and the triangle estimate

We use the following external ECH results. The remainder of the capacity argument is planar geometry and arithmetic.

* Monotonicity for symplectic embeddings, conformality, and the disjoint union formula imply that for disjointly embedded pieces with indices $n_i\ge0$ and $\sum n_i\le k$, the target capacity $c_k$ is at least $\sum c_{n_i}$. Also $c_{d(d+3)/2}(B(B_0))=B_0d$ for a ball of capacity $B_0$. See [Quantitative embedded contact homology](https://arxiv.org/abs/1005.2260), Theorem 1.1, Proposition 1.2, Proposition 1.5 and §4.2.
* For a convex moment body $T$ wholly off the axes, use the closed lattice polygon formula [Curvy points, the perimeter, and the complexity of convex toric domains](https://arxiv.org/abs/2506.23498v2), §3.3, equation (3.3.6), with §2.3. We need only its lower-bound direction. For $c_n$ there is a convex lattice polygon $P$ with at least $n+1$ lattice points including boundary, of mixed length at most $c_n$. Here, up to a fixed quarter-turn of the lattice polygon, the length is
$$
 L_T(P)=\sum_{e\ \text{of }P}|e|\,h_T(\nu_e),
 \qquad h_T(u)=\max_{w\in T}w\cdot u,
$$
where $\nu_e$ is the outward unit normal. A segment has two opposite sides, and a point has length zero. This convention makes length positive on nonconstant polygons. In cotangent coordinates the action uses $h_T$ on the oriented integer edge itself, which gives this convention by rotating the polygon. Translation of $T$ leaves the sum unchanged.

For clarity about the second input, Theorem 1.11 of [Quantitative embedded contact homology](https://arxiv.org/abs/1005.2260) is phrased for norms. We use the off-axis formulation above, which allows asymmetric triangles. The lower bound also follows from the generator argument in §§6.1–6.2 of that reference. Translate the fiber body to have zero in its interior and first smooth it with positive curvature. At primitive outward normal $m$ the torus of orbits has simple action $h_T(m)$ by the Reeb calculation in §6.2. The normal angle parametrizes the circle once. The Morse–Bott polygon description and grading (6.8) use the cyclic order of these directions, with grading $2(\#(P\cap\mathbb Z^2)-1)-\#h$ where $\#h$ counts hyperbolic labels. A class taken by $U^n$ to the contact class needs a grading $2n$ term, hence at least $n+1$ lattice points. Passing to the limit in action uses only positive support values, with no symmetry needed. Bounded action bounds Euclidean perimeter since the body contains a disk about zero, so only finitely many polygons up to translation occur for fixed action bound. Inner smooth approximation gives the same lower bound for triangles. The stated off-axis formula is an external input, not a claim to reprove ECH theory here.

In planar formulas $T$ is a **closed** triangle. Write $c_n(T)$ for the capacity of the preimage of its **open** moment interior. Even when $T$ touches an axis this open piece is a free torus bundle. Compact homothetic shrinkings about an interior point are off the axes, and their interiors exhaust the open triangle. Moment translations on these free pieces are symplectic by action-angle coordinates. A fiber homothety by factor $\sigma$ multiplies the symplectic form by $\sigma$, so the corresponding polygon lengths and capacity values scale by $\sigma$. We can therefore take the shrinking factor to one in the packing inequalities. Only finite packings are used at each index.

### 2.1. Containment

Let $A=|T|>0$ for a triangle. For any $P$ the least $\lambda\ge0$ such that a translate of $\lambda T$ contains $P$ is
$$
 \lambda=\frac{L_T(P)}{2A}.                                            \tag{4}
$$
Indeed the coefficient of $u$ in $|P+uT|$ is $L_T(P)=L_P(T)$ by the planar mixed-area identity. To see the symmetry, merge the oriented edge lists in angular order for the Minkowski sum. The shoelace formula gives a homogeneous quadratic area polynomial in the two scale factors. The first variation at either polygon is the sum of edge lengths times outward support displacements, as moving vertices contributes only second-order corner areas. Degenerate cases follow by continuity. For the three outward normals $\nu_i$ of $T$ with side lengths $l_i$, containment requires
$z\cdot\nu_i+\lambda h_T(\nu_i)\ge h_P(\nu_i)$.
Summing with weights $l_i$ uses $\sum l_i\nu_i=0$ and $\sum l_i h_T(\nu_i)=2A$. At equality in the weighted sum the three equations for $z$ are consistent because this is their only linear relation. This proves (4).

### 2.2. A column count uniform in the shape

Use one of four unimodular charts
$$
 (X,Y)=(y-jx,x),\qquad j=0,1,2,3 .
$$
For each triangle one chart has all three absolute slopes at most $3$. Indeed for a vector with $x\ne0$ at most one $j$ has $|y/x-j|<1/3$, and vectors with $x=0$ cause no exclusion. In such a chart $|\Delta X|$ is comparable to edge length with absolute constants.

For each edge $e$, put $w_e=|\Delta X_e|$ and $\alpha_e=\Delta Y_e/\Delta X_e$. Choose reduced $p_e/q_e$, $q_e\ge1$, and $Q_e\ge q_e$ with
$$
 |\alpha_e-p_e/q_e|\le (q_e Q_e)^{-1}.
$$
One may always use Dirichlet approximation for integer $Q_e$, or an exact fraction. For any translate $K$ of $\lambda T$,
$$
 \#(K\cap\mathbb Z^2)\le
 \lambda^2 A+\sum_e\frac{\lambda w_e}{2q_e}
 +C\left(1+\sum_e(q_e+\lambda w_e/Q_e)\right).                     \tag{5}
$$
Here $K$ includes its boundary and $C$ is absolute.

For the proof, the vertical width, extended by zero, is continuous piecewise linear with bounded slopes and at most three breakpoints. Its sum at the integers differs from its integral by $O(1)$ by the unit trapezoid rule, exact off cells containing breakpoints. The count in a closed vertical interval $[l,u]$ minus its length equals
$\psi(u)+\psi(-l)$, where $\psi(x)=1/2-\{x\}$ including value $1/2$ at integers. Each upper or lower edge thus supplies a consecutive sum of $\psi$ with slope $\pm\alpha_e$ and at most $\lambda w_e+1$ terms, assigning any shared endpoint once per chain. On a block of $q$ terms with slope within $1/(qQ)$ of $p/q$, absorb the initial term into the intercept. Each argument differs from its rational progression by at most $1/Q$. Shift that whole rational progression forward by $1/Q$. Since $\psi(x)\le\psi(y)+y-x$ for $y\ge x$, the block sum is at most $1/2+2q/Q$ by the exact identity
$\sum_{i=0}^{q-1}\psi(c+ip/q)=\psi(qc)$.
The remaining incomplete block costs at most $q/2$. Summing proves (5), including the point case by increasing the constant.

**Triangle bound.** For $t\ge1$ set $n=\lfloor t^2 A\rfloor$. Then
$$
 c_n(T)\ \ge\ 2tA-\sum_e\frac{w_e}{2q_e}
 -C\left(\frac1t+\sum_e\left(\frac{q_e}{t}+\frac{w_e}{Q_e}\right)\right).       \tag{6}
$$
Use (4) on the polygon supplied by ECH. If $\lambda\ge t$ there is nothing to prove. Otherwise $t^2 A<n+1\le\#(K\cap\mathbb Z^2)$. Subtract $\lambda^2 A$ in (5) and multiply by $2/(t+\lambda)$. The factor $2\lambda/(t+\lambda)\le1$ preserves the coefficient $1/2$. This also covers $n=0$. No estimate here depends on the inradius of the triangle.

For an edge in a rational direction with exact slope $p/q$, $w_e/q=F(e)$ in any admissible chart by unimodularity. For exact slopes one can let $Q_e\to\infty$.

For reproducible finite calculations we record an explicit version. In (5) the error after the half-boundary term is bounded by
$$
 26+\tfrac12\sum_e q_e+2\lambda\sum_e w_e/Q_e.
$$
Indeed the width is 6-Lipschitz. Even charging 6 per nonexact trapezoid gives at most 18. For each edge the extra unit in the term count costs at most $1/(2q_e)+2/Q_e\le5/2$, besides the incomplete block. Thus in (6) it suffices to subtract, after the half-boundary term,
$$
 (52+\sum_e q_e)/t+2\sum_e w_e/Q_e.                                   \tag{6a}
$$

## 3. Packing a region on either side of the curve

Fix $B_0>\max r$. We work separately with $D=\Omega$ and with $D$ the closed outer region $r(s)\le w\le B_0$ inside the moment triangle of the ball. Write $U=|D|$ and $P_0$ for the sum of $F$ of the straight sides other than $\gamma$. Thus
$$
 P_0=a+b \quad\text{inside},\qquad P_0=3B_0-a-b\quad\text{outside}.
$$
The outer slant contributes $B_0$. We will construct triangle packings with indices summing to at most an integer $m\to\infty$, such that
$$
 \sum_T c_{n_T}(T)\ \ge\ 2\sqrt{mU}-\tfrac12(P_0+M)-o(1).              \tag{7}
$$
Under (2) the subtracted remainder can be taken to be $O(m^{-\min(1,2\eta)/32})$ with $M=0$. One can read (7) as a liminf statement. We never need a capacity formula for $D$.

### 3.1. A direction selection estimate

In the four charts above, call a direction excluded for $(D_*,Q)$ if **in at least one chart with absolute slope at most 3** its slope is within $1/(qQ)$ of a reduced fraction with $1\le q\le D_*$. For $1\le D_*\le Q$, in an angular arc $J$ the excluded length is at most
$$
 C\left(|J|D_*/Q+1/Q\right).                                           \tag{8}
$$
Indeed the bounded-slope parts of each chart distort angles by bounded factors and give a bounded number of intervals. In a denominator block $d\le q<2d$, the distinct fractions are spaced at least $1/(4d^2)$ apart. Those whose neighborhoods meet an interval of length $l$ number $O(1+d^2 l)$ since $d\le Q$. Their neighborhoods have total length $O(1/(dQ)+dl/Q)$. Sum the dyadic blocks and the four charts.

A vertex chosen uniformly from a disk of radius $c h$ has, as viewed from a fixed point at distances at most $L$ from that disk's points, directional density at most $C_c L/h$. Indeed integrate polar area on each ray for a radial interval of length at most $2ch$ and allow for opposite rays. For a point at distance comparable with one, the directions also lie in an arc of length $O(h)$. Consequently the probability of exclusion is
$$
 \begin{cases}
 O(D_*/Q+1/(hQ)), &\text{distance comparable with one},\\
 O(D_*/Q+1/Q), &\text{distance }O(h).
 \end{cases}                                                         \tag{9}
$$
This is only a measure estimate for existence.

### 3.2. Geometry of the sectors

Put
$$
 t=\sqrt{m/U},\qquad N=\lfloor t^{1/16}\rfloor,\qquad
 h=N^{-7},\qquad g=N^{-9}.
$$
In particular $t\asymp N^{16}$. Take $N^7$ sectors in the parameter $s$. The endpoints are $0,1$ and
$$
 s_i=(iN+1)/N^8,\qquad 1\le i<N^7.
$$
Each interval has length comparable with $h$. Subdivide it into $N^2$ equal intervals, each of size comparable with $g$. At all fine nodes use the points
$$
 \gamma_\pm(s)=(r(s)\pm K g^2)v(s),
$$
with minus on the inside, plus on the outside and $K$ a fixed sufficiently large constant. Join consecutive points by straight chords.

This polygonal arc lies on the required side of $\gamma$ and has radial error $O(g^2)$. Indeed linear interpolation of $\gamma_\pm$ has vector error $O(g^2)$ by a uniform second derivative bound. For fixed $K$ and large $N$ this bound can be taken independent of $K$ since the offset is affine in $s$. The function $x+y-r(y/(x+y))$ has bounded gradient near $\gamma$ and takes value $\pm K g^2$ on the shifted arc. Choose $K$ larger than the resulting interpolation error constant. Along each chord the parameter $y/(x+y)$ runs monotonically between the node parameters, by positivity of the radii. Hence the discarded area is $O(g^2)$.

Within each sector close the chain with the two radial sides and the origin on the inside, or with the two radial sides and the segment $x+y=B_0$ on the outside. Each resulting simple polygon can be triangulated by joining one point $z$ to its successive vertices, with $z$ free to range in an entire disk of radius $c h$ within distance $O(h)$ of all the chain vertices.

Here is a justification of the disk assertion. At sector midpoint $s_*$ take center
$\gamma(s_*)\pm h v(s_*)$ with the same sign convention. Its distances to the radial lines are bounded below by a positive multiple of $h$, since $r$ is bounded below and the sector spans comparable parameter width. In the outer case it stays a fixed distance below the slant. Each fine secant, oriented with increasing $s$, has divided difference $\gamma'(s_*)+O(h)$, and a point on it at its left parameter $s'$ is
$\gamma(s_*)+(s'-s_*)\gamma'(s_*)+O(h^2+g^2)$. The determinant of the divided difference with the vector from that point to the center is therefore
$\pm h\det(\gamma'(s_*),v(s_*))+O(h^2)=\mp h r(s_*)+O(h^2)$.
Thus the center is strictly on the correct interior side of each supporting line by distance at least a fixed multiple of $h$. A small disk has all these properties. The intersection of the interior edge half-planes of a simple polygon is its visibility kernel. Equivalently, around such a point each positively oriented edge subtends a positive angle less than $\pi$, and their total is $2\pi$ by the winding number of a simple polygon. The triangles have disjoint interiors and fill the polygon.

### 3.3. Internal edges contribute a vanishing error

Use (6) for all resulting triangles with $n_T=\lfloor t^2 |T|\rfloor$. Their total index is at most $m$. The use of floors is already included in (6). Since $2t\sum |T|=2tU-O(tg^2)=2\sqrt{mU}-O(N^{-2})$, it remains to account for edge terms. We count an internal edge twice and a boundary edge once. There are $O(N^9)$ triangles, so the $1/t$ errors sum to $O(N^{-7})$.

* **Radial cuts.** At each internal $s_i$ the ray has primitive vector $(N^8-iN-1,iN+1)$, because $\gcd(iN+1,N^8)=1$. Its norm is comparable with $N^8$. In every admissible chart the exact denominator is comparable with $N^8$ as well. Formula (6) costs $O(N^{-8})$ per edge of bounded length, hence $O(N^{-1})$ in total.
* **Long segments from $z$.** There are at most two per sector, to the origin or to the far endpoints on the slant. Their lengths are uniformly bounded above and below. Use $Q=N^8$, $D_*=\varepsilon N^8$ in (9) with $\varepsilon>0$ small and fixed. The probability that any is excluded is at most $C(\varepsilon+N^{-1})$, less than $1/3$ for suitable $\varepsilon$ and large $N$.
* **Short segments from $z$.** There are $N^2+1$ to the chain vertices in each sector, of length $O(h)$. Use $Q=N^6$, $D_*=N^3$. By (9) the probability that any is excluded is $O(N^{-1})$.

Thus in every sector some $z$ works simultaneously for all segments, before choosing the charts of the triangles. On each segment a Dirichlet approximant in the chosen chart has $D_*<q\le Q$. The long segments cost $O(N^{-8})$ apiece for $O(N^7)$ occurrences up to a constant factor. The short segments cost
$$
 O(h/N^3+N^6/t+h/N^6)=O(N^{-10})
$$
apiece for $O(N^9)$ occurrences. The combined internal cost is $O(N^{-1})$. In particular this construction does not assume that a fixed triangulation with irrational cuts continues to work for a growing number of pieces.

### 3.4. Actual boundary terms

The axes and the outer slant have fixed primitive directions. Using exact fractions, their total main term in (6) is $P_0/2+O(g^2)$, with additional cost $O(N^7/t)$. For every fine chord use $Q=N^6$. The errors $q/t$ and $w/Q$ summed over these edges are $O(N^{-1})$ because the total chord length is bounded. It remains to show
$$
 \limsup_{N\to\infty}\sum_{\text{chords }e} w_e/q_e\le M.                 \tag{10}
$$

On an interval $I$ defining a chord, set $f_N(s)=w_e/(q_e |I|)$, taking either value at shared endpoints. These functions are uniformly bounded. The chord vector divided by $|I|$ tends uniformly to $\gamma'(s)$ on its interval. At each $s$, along any subsequence giving a positive upper limit for $f_N(s)$, pass to a further subsequence on which the chart and the fraction are fixed. This is possible since the denominators then stay bounded and the slopes are bounded. The limiting slope must equal that fraction as $Q\to\infty$. Unimodularity gives the limit $F(\gamma'(s))$. Thus $\limsup f_N\le F(\gamma')$ and the bounded reverse Fatou inequality proves (10). This proof works for arbitrary choices of the allowed vertices, charts and approximants at each index.

Under (2), $M=0$. Where $q_e\le D=N^{2\eta}$, the tangent lies within $C(g+N^{-6})$ of one of $O(D^2)$ directions from the four charts, by the secant estimate and rational approximation. The parameter measure of these intervals is $O(D^2 N^{-6\eta})$. Elsewhere $f_N=O(1/D)$. Their combined integral is $O(N^{-2\eta})$. This proves the asserted quantitative version of (10). Combining §§3.2–3.4 proves (7) and its rate, since $N\asymp m^{1/32}$.

## 4. From packing to both sides of the Weyl law

Applying (7) inside with $m=k$ gives the lower bound in (1). For the opposite direction set
$$
 H=B_0^2/2,\qquad W=H-V>0,\qquad
 d=\lfloor B_0\sqrt{k/V}\rfloor,\qquad \ell=d(d+3)/2-k .
$$
Then $\ell=(W/V)k+O(\sqrt k)$ is eventually positive. Pack the outer region at $m=\ell$. The union of $X$ and the compactly shrunken outer pieces embeds disjointly in the ball. Taking shrinking factors to one, monotonicity and the disjoint union formula give
$$
 c_k(X)+2\sqrt{\ell W}-(3B_0-a-b+M)/2-o(1)
 \le c_{k+\ell}(B(B_0))= B_0d.
$$
The choice of index matters. At this last index of the plateau,
$$
 B_0d=2\sqrt{H(k+\ell)}-3B_0/2+O(k^{-1/2}).
$$
Moreover
$$
 \sqrt{H(k+\ell)}-\sqrt{kV}-\sqrt{\ell W}
 =\frac{(\sqrt{kW}-\sqrt{\ell V})^2}
 {\sqrt{H(k+\ell)}+\sqrt{kV}+\sqrt{\ell W}}
 =O(k^{-1/2}).
$$
Substitution cancels the entire ball contribution and yields the upper bound in (1). With (2) the same argument retains the error in (3) because $\ell\asymp k$.

For a ball of capacity $a$, $b=a$ and $M=a$. The first and last indices of the $d$th plateau are $d(d+1)/2$ and $d(d+3)/2$. Their errors tend to $-a/2$ and $-3a/2$, respectively, verifying sharpness of the two bounds.

## 5. Rotation and genericity

To check the dynamical normalization without requiring the curve to be decreasing, write $(x,y)=\gamma(s)$ and $\Delta=xy'-yx'=r^2$. With angles $\theta_i$ in turns, the contact form is $x\,d\theta_1+y\,d\theta_2$. Off the axes the Reeb frequencies are
$$
 (\dot\theta_1,\dot\theta_2)=(y',-x')/\Delta.
$$
The positive contact volume measure is $\Delta\,ds\,d\theta_1\,d\theta_2$. In particular periodicity is precisely rationality of the tangent direction, and the axes have zero measure. Since $\gamma'$ never vanishes, $M=0$ is equivalent to the periodic set having zero contact volume.

The vector $Y=y\,\partial_{\theta_1}-x\,\partial_{\theta_2}$ lies in the contact plane and is carried to itself at the flowing point. Radial projection to the unit sphere pulls the sphere contact form back to a positive multiple of the given form. Its differential on contact planes, after positive rescaling, gives a symplectic identification. In the global complex frame $(-\overline{u_2},\overline{u_1})$ at $u$ on the unit sphere, the projected $Y$ has phase $2\pi(\theta_1+\theta_2)-\pi/2$, as follows by inserting $x:y=|u_1|^2:|u_2|^2$. Normalizing the frame by a positive factor does not affect winding. Thus the asymptotic rotation is $(y'-x')/\Delta$ in turns per unit time. Tracking one vector suffices since the angular lifts of the images of any two initial directions under a path of oriented linear isomorphisms differ by a bounded amount. This is the trivialization argument of [ECH capacities and the Ruelle invariant](https://arxiv.org/abs/1910.08260), §2, expressed without tangent intercepts. Integrating gives
$$
 \operatorname{Ru}(X)=\int_0^1(y'-x')\,ds=a+b .
$$
This completes (1).

For genericity let $u=1/r$. The angular derivative of a lifted tangent angle is
$$
 \frac{\det(\gamma',\gamma'')}{|\gamma'|^2}
 =\frac{2(r')^2-rr''}{|\gamma'|^2}
 =\frac{r^3 u''}{|\gamma'|^2}.
$$
Having only simple zeros of $u''$ and none at the endpoints is open by compactness and simple-root stability. It is dense since adding $\epsilon s^2$ to $u$ shifts $u''$ by $2\epsilon$, and regular values avoiding the two endpoint values can be chosen arbitrarily close to zero by Sard's theorem. Positivity persists. There are finitely many such zeros. On intervals away from them the angle has derivative bounded away from zero. On either side of each zero the absolute derivative is bounded below by a constant times distance to the zero, so an interval of angle length $2d$ has preimage length $O(\sqrt d)$ there by integration. The bounded lifted range requires only finitely many translates modulo $\pi$. Hence (2) holds with $\eta=1/2$ and (3) applies.

## 6. An explicit mixed-curvature example and the open boundary

Take the region under
$$
 y=f(x)=1-\tfrac32 x+\tfrac32 x^2-x^3,\qquad 0\le x\le1.
$$
Here $f'=-3(x-1/2)^2-3/4<0$ and $f''=3-6x$ changes sign once, simply. The graph is transverse since $f-xf'>0$, including at the endpoints. Thus the moment region is neither convex nor concave in the ordinary toric senses. Curvature has a simple zero, which is unchanged by regular reparametrization and orientation reversal, so (2) holds with $\eta=1/2$. Its area is $1/2$ and both intercepts are one. We obtain
$$
 c_k(X)=\sqrt{2k}-1+O(k^{-1/32}).
$$
A ball with these same intercepts and area oscillates. The curvature hypothesis is sufficient for the rate, while the qualitative statement in (1) only requires $M=0$ for convergence.

The convex-body perimeter theorem in [Curvy points, the perimeter, and the complexity of convex toric domains](https://arxiv.org/abs/2506.23498v2), Theorem 1.2.5, concerns convex moment bodies. The toric limit in [ECH capacities and the Ruelle invariant](https://arxiv.org/abs/1910.08260), Theorem 1.10 and footnote 2, treats convex and concave cases. The proposed advance here is a two-sided estimate for radial moment regions with unrestricted curvature, via a finite mesh depending on the capacity index. It applies even to smooth profiles with infinitely many inflections if the rational tangencies have measure zero. It does not give convergence when $M>0$ in general, or a means to replace the toric foliation in the non-toric case. The generic conjecture in PC-7521 therefore remains unresolved.

## Appendix. One finite certificate independent of the limiting argument

The arithmetic verifier uses a second profile $r(s)=1+s-3s^2+2s^3$ with $V=211/420$, $B_0=2$, $N=2$, $t=N^{16}$, $K=16$. The two endpoint curvature numerators have opposite signs. This small mesh uses the center of each disk in §3.2 directly. It checks visibility and edge costs explicitly, without assuming the large-$N$ existence estimates already hold. For a chord $[p,q]$ on node interval $I$ it certifies the strict sign of $\det(q-p,\gamma(s)-p)$ throughout $I$ by expanding in the nonnegative Bernstein basis on $I$. Both chord endpoints lie on the chosen shifted curve. With increasing $s$, a positive determinant places the true curve radially inside the chord, since $\det(q-p,v(s))<0$ throughout $I$. The opposite sign gives the inward approximation.

The verifier sums (6) with (6a), or zero if larger, rounded down in units of $10^{-8}$. In each chart it tries reduced fractions with $q\le128$ and $|q\alpha-p|\le 1/q$, using $1/Q=|q\alpha-p|$. The two index sums are checked directly against $k=\lceil t^2 V\rceil$ and $\ell=d(d+3)/2-k$ with $d=B_0t$. The two sides may use the same $t$ here since (6) only needs the index budgets. Subtracting the outer lower bound from $B_0d$ gives an upper bound for $c_k(X)$. Integer square root encloses the Weyl term. The result is
$$
 -22.856\le e_{2157709761}\le31.633 .
$$
This loose enclosure tests the entire finite chain of inequalities conditional on the ECH inputs. Neither the enclosure nor the negative controls establish the limiting estimates.
