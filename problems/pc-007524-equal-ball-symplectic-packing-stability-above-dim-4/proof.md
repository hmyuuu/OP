# Strong symplectic packing stability from convexity of the moment image

**Partial Result for [PC-7524](https://openrsi.foundation/openrsi-physics/commons/p/PC-007524/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Use $\omega_0=\sum dx_j\wedge dy_j$, actions $p_j=\pi|z_j|^2$ and angles $\theta_j=\arg(z_j)/(2\pi)$ of period one. Thus $\omega_0=\sum dp_j\wedge d\theta_j$ off the axes. A closed ball $B^{2n}(c)$ has $\sum p_j\le c$ and volume $c^n/n!$. All packings below extend to neighborhoods of the closed balls. A moment region has the same Lebesgue volume as its toric preimage since the angles have total measure one.

**Theorem A.** Let $n\ge2$ and let $K$ be a bounded nonempty open convex subset of $(0,\infty)^n$. Put $V=|K|$. Suppose $K$ contains a closed axis-parallel cube of side $L>0$. In the action-angle domain $K\times\mathbb T^n$ with the above form, every finite list of balls of capacities $c_i$ packs provided

$$
0<c_i<L/4,\qquad \sum_i c_i^n<n!V. \tag{1}
$$

In particular any bounded toric domain with convex moment image, with or without axes, has

$$
p_k=1\qquad\text{if}\qquad k\ge \left\lceil n!V(4/L)^n\right\rceil . \tag{2}
$$

Use the ordinary interior of its moment image for $K$. Discarding the axes and boundary costs zero volume. The volume bound is necessary with strict inequality since finitely many compact images in an open target leave a nonempty open complement. For (2), let the common capacity tend to $(n!V/k)^{1/n}$ from below.

**Theorem B.** Let $K\subset(0,\infty)^n$ be a bounded connected open polyhedral region admitting a finite conforming triangulation of its closure with the simplex interiors in $K$ and with the interior of the triangulated region equal to $K$. The conclusion of (1) holds for $K\times\mathbb T^n$ with $L/4$ replaced by some $\delta(K)>0$. This includes nonconvex regions. Neither theorem needs a rationality assumption.

Both conclusions transfer to a target of the same volume admitting symplectic embeddings of neighborhoods of every compact subset of the model. In particular the results apply on a full-volume open action-angle chart. No extension of a chart across a singular orbit is needed.

The new construction below uses a three-sheeted cover of a twice-punctured disk. The different sheets use different angular sectors of a fiber disk. The change in the symplectic form from rotating the sectors is compensated by a flow in the base. The area needed by that flow comes from a lower bound on the slope of the height function. A movable cut supplies the slope, including when the original region has flat faces.

## 2. Inputs and reduction to a downward region

We use three results from [*Symplectic Ball Packings in Higher Dimensions*, §§2–3, September 2026](https://github.com/openai/math/tree/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/build). We specify the inputs to separate them from the construction here.

* [Lemmas 2.2 and 2.3](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/build/sections/comparison.tex#L74-L123) give the convex rearrangement and Hamiltonian lift used below.
* [Equation (3.17) in the last step of Lemma 3.3](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/build/sections/surface.tex#L463-L487) gives a planar area-preserving embedding of a neighborhood of any fixed closed disk into strip coordinates $(s,t)$ with $ds\wedge dt$ and
  $0<s<\pi|z|^2+\epsilon$, $0<t<1$, for arbitrary $\epsilon>0$. One can obtain it by sending a finite mesh of concentric disks to nested rounded rectangles of the same areas with heights close to one.
* [Lemma 3.3](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/build/sections/surface.tex#L126-L166) is the surface packing theorem stated in §3 below.

A subset of the closed positive orthant is *downward* if reducing coordinates while keeping them nonnegative stays in the set. Choose $M$ so that $\overline K\subset [0,M)^n$ and take the box $D=[0,M]^n$. For $a\in K$, the gauge of $K-a$ evaluated at $p-a$, minus one, is a continuous convex function $F$ on $D$ with $\{F<0\}=K$. This follows from convexity and the inclusion of a neighborhood of zero in $K-a$.

For a coordinate $j$, writing $y$ for the other actions, replace a convex function $f$ by

$$
R_j f(h,y)=\min_{0\le s\le M-h}\max\{f(s,y),f(s+h,y)\}.
$$

This is continuous and convex, is nondecreasing in $h$, and preserves monotonicity in the other variables. Indeed, interpolating minimizing intervals proves convexity. Each strict sublevel on a slice becomes an initial interval of the same length, up to endpoints, since a convex sublevel is an interval. In particular a closed cube of side $L$ in a strict sublevel becomes a cube of the same side starting at zero in the rearranged coordinate. Here the endpoints are included by the minimum formula.

Put $F_0=F$, $F_j=R_jF_{j-1}$. The set $D_*=\{F_n<0\}$ is convex, downward and relatively open in the orthant. It has volume $V$ and contains $[0,L]^n$. It misses the upper faces of $D$ since strict sublevels originally lie in $[0,M']^n$ for some $M'<M$, and each compression preserves this containment.

For every $\epsilon>0$, the lifted rearrangement lemma on the box gives a Hamiltonian map $q_j$ of the toric box with $F_{j-1}\circ q_j\le F_j+\epsilon/n$, viewing functions of actions as toric functions. Hence $F\circ q_1\circ\cdots\circ q_n\le F_n+\epsilon$. Taking $\epsilon$ smaller than the strict margin of any compact packing in the preimage of $D_*$ sends it with a neighborhood into the preimage of $K$. This also explains why one may start with a region separated from all coordinate axes.

## 3. The surface input

Write $m=n-1$. Let $\Delta\subset\mathbb R_{\ge0}^{m}$ be a compact full-dimensional downward polytope cut out, in addition to the coordinate constraints, by $b_\nu\cdot p\le c_\nu$, $b_\nu\ge0$, $c_\nu>0$. Call their equality sets the outer faces and put $V_\Delta=p^{-1}(\Delta)$ with fiber form $\omega_f$. Let $C$ be a closed connected oriented surface of positive genus minus a nonempty finite set, exhausted by nested compact connected smoothly bordered surfaces $\Sigma_\ell\subset\operatorname{int}\Sigma_{\ell+1}$. Assume forms near $\Sigma_\ell\times V_\Delta$ have the shape

$$
\Omega_\ell=\omega_f+d\Gamma_\ell,\qquad
d_C\Gamma_\ell>0,\qquad
\int_{\Sigma_\ell}d_C\Gamma_\ell\longrightarrow H(p)
\quad\text{uniformly on }\Delta .
$$

Here $\Gamma_\ell$ has only base differentials and coefficients smooth in the base and the actions. The derivative $d_C$ holds the actions fixed. The limit $H$ is continuous and positive.

For auxiliary capacities $r_i>c_i^{\rm ball}>0$, suppose the simplices $\{\sum p_j\le r_i\}$ in the orthant lie in $\Delta$ and miss all outer faces. If

$$
P(p)=H(p)-\sum_i(r_i-\textstyle\sum_jp_j)_+
$$

is concave, has positive integral, and is uniformly positive on $\Delta\setminus\tau\Delta$ for some $0<\tau<1$, the cited Lemma 3.3 gives a packing of the closed balls of capacities $c_i^{\rm ball}$ in the interior of some such model, with neighborhood embeddings. The forms may depend on $\ell$. The lemma also applies to a tail of an exhaustion. We use only this sufficient direction.

## 4. Building the surface inside a sloping subgraph

Let $E\subset\mathbb R_{\ge0}^m$ be bounded, relatively open, convex and downward. Write its coordinates as $(q,b)$, allowing $b$ to be empty. Suppose $h$ on $E$ is bounded, continuous, positive, concave and coordinatewise nonincreasing, and that

$$
h(q,b)-h(A,b)\ \ge\ \tfrac34(A-q)\qquad(0\le q\le A,\ (A,b)\in E). \tag{3}
$$

Let $Y$ have base action $s=\pi|z|^2<h(q,b)$ over $(q,b)\in E$, with all axes allowed. Define

$$
E'=\{(u,b):(3u,b)\in E\},\qquad H(u,b)=3h(3u,b).
$$

**Lemma 1.** Suppose $\Delta\subset E'$ is as in §3. There exists a sequence of surface models satisfying §3 with limit $H|_\Delta$, each admitting a symplectic embedding into $Y$ on a neighborhood of its compact region.

### 4.1. Cover and a controlled flow

Set $p=(u,b)$. For $\ell$ large take $\eta_\ell>0$ tending to zero and $A=3u+\eta_\ell$. The points $(A,b)$ stay in a compact part of $E$. Choose smooth functions $h_\ell(p)$ on neighborhoods of $\Delta$ with

$$
0<h_\ell(p)<h(A,b),\qquad h_\ell(p)\longrightarrow h(3u,b)
$$

uniformly. Uniform polynomial approximation on the compact set followed by subtraction of twice the error tolerance suffices. Fix $h_0>0$ below all these heights on $\Delta$ after deleting finitely many indices.

On the complex plane with area form $\sigma=dx\wedge dy$ take punctures $a,-a$, $a>0$ real, with $\pi(10a)^2<h_0$. Above the complement take the three-fold cover given by

$$
3\phi_0=\arg((z-a)(z+a))/(2\pi)\pmod{1},\qquad
\phi_0\in\mathbb R/\mathbb Z .
$$

The one-form $\alpha_0=d\phi_0$ is the lift of one third of the sum of the two normalized angular differentials. We use the same notation downstairs. On a disk containing the punctures the cover is connected. A loop about either point cycles the three sheets and the outer boundary has monodromy two modulo three. A disk with two small holes has Euler characteristic $-1$. Its preimage has Euler characteristic $-3$ and three boundary circles, hence genus one. Over the open twice-punctured disk the surface is a torus with three points removed.

We make the phase independent of radius on the exterior. On $|z|\ge9a$ put $g=\arg(1-a^2/z^2)/(6\pi)$, using the branch in the right half-plane. There $\alpha_0=\tfrac23d\vartheta+dg$ for the normalized angle $\vartheta$ about zero. Take a smooth radial cutoff $\zeta$ in $[0,1]$, zero through $9a$ and one from $10a$ onward. Set $\phi=\phi_0-\zeta g$ and $\alpha=d\phi$, extending the correction by zero inside. The three phase values still have spacing $1/3$. On $|z|\ge10a$ one has $\alpha=\tfrac23d\vartheta$.

Let $\iota_X\sigma=\alpha$ and $\iota_{X_0}\sigma=\alpha_0$. Write $\Phi_t$ for the flow of $X$ upstairs or downstairs. With $s=\pi|z|^2$ the unmodified downstairs field is

$$
X_0(z)=\frac{1}{6\pi}\left(\frac{z-a}{|z-a|^2}+\frac{z+a}{|z+a|^2}\right).
$$

Near either puncture, for distance $0<r\le a/2$, $X=X_0$ and its radial component away from that puncture is at least $(1/r-1/(2a-r))/(6\pi)>0$. At $|z|\ge9a$,

$$
X_0s\le \frac{2|z|}{3(|z|-a)}\le\frac34.
$$

Since $Xs=\alpha(\partial_\vartheta)$, the radial cutoff gives $Xs=(1-\zeta)X_0s+\zeta(2/3)$ on this exterior. In particular the same upper bound $3/4$ holds, regardless of the cutoff derivative. Thus forward flow exists for all finite positive times and

$$
s(\Phi_t z)\le \max\{s(z),\pi(9a)^2\}+\tfrac34t . \tag{4}
$$

For (4), an endpoint inside the circle already satisfies the bound. For an endpoint outside, apply the derivative estimate after the last crossing of the circle, or on the entire interval if the trajectory stays outside. Together with puncture repulsion this prevents escape from compact subsets of the punctured plane in finite forward time for each initial point. The field preserves area by closedness of $\alpha$, and $\phi$ is constant along the lifted flow since $\alpha(X)=0$.

### 4.2. The sector map and the exact pullback

In the first fiber plane use the planar strip input of §2, with tolerance $\eta_\ell/3$, on a disk slightly larger than needed. Follow it by $(s',t')\mapsto(Q,\theta)=(3s',t'/3)$ in polar action-angle coordinates. This gives an area-preserving embedding $w=w(v_1)$ smooth across $v_1=0$, with

$$
0<Q=\pi|w|^2<A,\qquad 0<\arg w/(2\pi)<1/3.
$$

Write $v=(v_1,v_{\rm rest})$ for the fiber before this map, with $u=\pi|v_1|^2$ and $b$ the other fiber actions. Use the modified phase $\phi$ to label the sheets. On the cover with $s(z)<h_\ell(p)$ define

$$
(z,\phi,v)\ \longmapsto\quad
\big(\operatorname{pr}\Phi_{A-Q}(z,\phi),\,
e^{2\pi i\phi}w(v_1),\ v_{\rm rest}\big), \tag{5}
$$

where $\operatorname{pr}$ forgets the sheet. By (4) the new base action is strictly below $h(A,b)+\tfrac34(A-Q)\le h(Q,b)$. Downward closure gives $(Q,b)\in E$.

To invert on the image, first lift the output base point. Of its three phases spaced by $1/3$, exactly one rotates the output first fiber coordinate back into the specified open sector. This recovers $w$ and $v$, hence the time $A-Q$. Reverse the lifted flow for that time. This is legitimate on the image and locally on a neighborhood of each of its points. In particular the map is injective.

For a time $T$ depending on the fiber, the pullback of the base area by $(z,v)\mapsto\Phi_T z$ is $\sigma+dT\wedge\alpha$. Indeed the time derivative is $X$ and the flow preserves both $\sigma$ and $\alpha$. The rotated sector contributes $dQ\wedge d\phi$ in addition to the original first-plane form. Thus the pullback by (5) is exactly

$$
\omega_f+\sigma+d(A-Q)\wedge\alpha+dQ\wedge\alpha
=\omega_f+\sigma+dA\wedge\alpha. \tag{6}
$$

The two occurrences of $dQ$ cancel even though $Q$ need not be a function of the actions. The right side is nondegenerate, as can also be seen from its top power. This proves the embedding assertion on this variable-height region with the indicated form.

### 4.3. Identifying the bases for different actions

Use the fixed disk $s<h_0$ with the same two punctures and its cover $C$. Choose a smooth nondecreasing $\chi$ on $[0,h_0]$ equal to zero through $\pi(10a)^2$ and one near $h_0$. At each $p$ send the base point radially, keeping the angle $\vartheta$ fixed, by

$$
s\longmapsto R_\ell(s,p)=s+(h_\ell(p)-h_0)\chi(s).
$$

This diffeomorphism is the identity near the punctures and the origin and has $\partial_sR_\ell\ge1$. It lifts via the isotopy obtained by multiplying the added term by a parameter from zero to one. Throughout the region where the radius changes, the modified phase is constant along radial rays. Consequently the pullback of $\alpha$ is precisely $\alpha$, also on vectors varying $p$. By (6) the pulled-back form on the product is $\omega_f+d\Gamma_\ell$ with

$$
\Gamma_\ell=R_\ell\,d\vartheta + A\alpha,\qquad
d_C\Gamma_\ell=(\partial_sR_\ell)\sigma>0 .
$$

Here $s\,d\vartheta$ extends smoothly across zero. This primitive is toric horizontal. The cutoff on the phase is important for this conclusion.

Exhaust the fixed disk by deleting small disjoint disks about the punctures and thinning the outer collar to zero. Lift these compact surfaces to $\Sigma_\ell$ in the cover. They are connected by the same monodromy calculation. The integral of $d_C\Gamma_\ell$ over the whole cover is $3h_\ell(p)$. The omitted integral tends to zero uniformly since $\partial_sR_\ell$ is uniformly bounded and the omitted area tends to zero. All maps are defined near each compact product by the strict margins and smooth dependence of finite-time flows. This proves Lemma 1.

**Lemma 2.** For $Y$ as in Lemma 1, let the closed action simplices $\{\sum p_j\le c_i\}$ lie in $E'$ and $\sum c_i^n/n!<\operatorname{vol}Y$. Then these balls pack into $Y$.

Indeed $\int_{E'}H=\int_E h=\operatorname{vol}Y$ by $q=3u$. Increase the $c_i$ slightly to $r_i$, retaining both strict volume slack and simplex containment by compactness and relative openness. Take a compact downward polytope $\Delta\subset E'$ containing the enlarged simplices away from the outer faces and with $\int_\Delta H>\sum r_i^n/n!$. To see existence, include a slightly larger simplex and take convex hulls with finitely many boxes $[0,p]$ for a dense sequence of $p$ in $E'$. These exhaust $E'$ since every point can be increased strictly in all coordinates within $E'$. A noncoordinate facet of a full-dimensional downward polytope has a point with positive coordinates in its relative interior. Lowering each coordinate there shows that its outward normal has nonnegative entries. The larger simplex ensures positive outer constants.

The integral of $(r-\sum p_j)_+$ over $\Delta$ equals $r^n/n!$ for each such $r$, by slicing the $n$-simplex. Thus $P$ in §3 has positive integral, is concave by concavity of $H$ and convexity of each positive part, and equals $H$ outside $\tau\Delta$ for $\tau<1$ sufficiently close to one. There it is bounded below by $\min_\Delta H>0$. Apply §3 to the models of Lemma 1 and compose the resulting packing with their embeddings. This proves Lemma 2.

## 5. A cut that supplies both the slope and the correct volumes

Work in $D_*$ of §2. Write the first two actions as $x,y$ and the others as $b$. For $3/4\le\lambda\le4/3$ divide the region by $x=\lambda y$. We first show that on either strict side, *every* finite list with capacities $<L/4$ and total ball volume less than that side's volume packs.

For $x>\lambda y$ put $f(y,b)=\sup\{x:(x,y,b)\in D_*\}$ on the projection. This is positive, concave and nonincreasing in each coordinate. It is continuous also at included coordinate faces. For example, reflect $D_*$ in all axes by allowing signed actions whose absolute values belong to $D_*$. Downward closure and the triangle inequality make this an open convex set. The upper endpoint is finite and concave on its open projected domain, hence continuous. Now set

$$
E=\{(y,b): (y,b)\text{ in the projection},\ f(y,b)>\lambda y\},
\qquad h(y,b)=f(y,b)-\lambda y .
$$

The hypotheses of §4 hold with $q=y$ since $\lambda\ge3/4$. The volume of $Y$ equals the volume of this side. For $u+\sum b_j\le c<L/4$ one has $3u<L$, $b_j<L$ and $\lambda\,3u<L$. The cube therefore gives $f(3u,b)\ge L>\lambda\,3u$, as required for Lemma 2.

To send its compact packing into the actual side, first use the planar strip map on the base disk to obtain $(s',t)$ with $0<s'<s+\epsilon$ and $0<t<1$. Choose $\epsilon$ below the minimum slack in $s<h$ on that packing. Then set

$$
x=s'+\lambda y,\quad \theta_x=t,\quad
y_{\rm out}=y,\quad \theta_{y,\rm out}=\theta_y-\lambda t .
$$

All other coordinates are unchanged. This is smooth also at $y=0$ by complex rotation. The two terms involving $\lambda\,dy\wedge dt$ cancel, and $t$ can be recovered uniquely in $(0,1)$. Thus there is no integrality condition on $\lambda$. The images satisfy $\lambda y<x<f(y,b)$. On the other side interchange $x,y$ and replace $\lambda$ by $1/\lambda$, which lies in the same interval.

Write $W=\sum c_i^n/n!<V$ and $A(\lambda)=|D_*\cap\{x>\lambda y\}|$. This is continuous by dominated convergence and monotone. Put $a_-=A(4/3)$ and $a_+=A(3/4)$. Integrating just over the cube gives

$$
a_+-a_-\ \ge (5/8-3/8)L^n=L^n/4
>\max_i c_i^n/n! . \tag{7}
$$

For an empty list the result is immediate. If $W<a_+$ use only the first side at $\lambda=3/4$. Otherwise take the first partial sum $S$ of ball volumes strictly exceeding $a_-$. By (7), $a_-<S<a_+$. Choose

$$
S<A(\lambda)<\min(a_+,S+V-W).
$$

Then $S<A(\lambda)$ and $W-S<V-A(\lambda)$. The two separate packings are disjoint. Section 2 transfers their union to the original target. This proves Theorem A.

## 6. Nonconvex polyhedral regions

Here is the additional argument for Theorem B. In each top simplex $T$ take an interior point $z_T$, initially its Euclidean incenter. Cone to every facet $F$ to partition $T$ up to walls. For an interior facet, join the two cones having that base into a single cell. Keep a boundary cone as a cell on its own.

The two apices of a joined cell have a connecting segment that crosses the relative interior of the common facet. Indeed their orthogonal projections are the incircle or insphere contact points, both interior to $F$, and the crossing is a strict convex combination. This persists under all sufficiently small independent variations of the apices. The joined cell is convex. In any convex combination using both apices, cancel the largest possible common multiple of their crossing combination, replacing it by a point of $F$ and leaving at most one apex. Thus the union of the two cones contains its convex hull. Open cell interiors stay in $K$ and are disjoint. Each has a fixed closed cube of positive side for all small variations, by choosing it strictly inside a single cone and using continuity of barycentric coordinates.

Index cells by the distinct facets and denote their initial volumes by $v_F$. **Every nearby positive volume vector of the same sum is attained.** Indeed, the cone volumes in $T$ are $|T|$ times the barycentric coordinates of $z_T$ opposite the respective facets, by the base-height formula. They can vary arbitrarily near their initial values subject to their sum. On the graph with vertices the facets, join any two incident to the same top simplex. This graph is connected. The top simplices are connected across facets, as follows by perturbing interior polygonal paths in the open connected region to miss the finite codimension-two skeleton and cross faces transversely. Each graph edge therefore permits a small signed transfer between its endpoints by moving one apex. For any small zero-sum request, route the changes on a fixed spanning tree, using subtree sums for edge transfers. Add these changes within each simplex before taking the new barycentric coordinates. The changes tend to zero with the request, so the convexity and cube conditions persist.

For precision in allocating unequal balls, let $N$ be the cell count, $V=\sum v_F$ and fix a neighborhood of realizable volume vectors containing every vector of sum $V$ within sup distance $\eta$ of $(v_F)$, with $0<\eta<\min v_F/2$. Take $\delta$ below one quarter of every fixed cube side and with $\delta^n/n!<\eta/4$. One may add finitely many dummy balls of capacities below $\delta$ so that $V/2<W<V$ for the augmented total. This is done by dividing any desired additional volume into sufficiently many equal parts.

Set $m_0=W/V$. Order the cells and the balls. For each internal cumulative target $m_0\sum_{i\le j}v_i$ take the longest prefix not exceeding it, with endpoints empty and full for $j=0,N$. Each cumulative shortfall is less than $\eta/4$. The volume $w_j$ assigned between successive prefixes thus satisfies $|w_j-m_0v_j|<\eta/4$. The vector $w_j/m_0$ has sum $V$ and lies within $\eta$ of the initial vector. Realize it by the apex changes. Since each $w_j>0$ and $m_0<1$, Theorem A packs that group strictly inside its cell. Discard the dummy balls. This proves Theorem B.

## 7. A sharp restricted asymptotic on the suggested products

The next application is to targets outside Theorems A and B. It uses the fact that only **two** action widths incur the factor four in §5.

**Box consequence.** If an open action box has side lengths $a_1,\ldots,a_n$, any finite ball list of strictly smaller total volume fits if its largest capacity is less than
$\min(a_1/4,a_2/4,a_3,\ldots,a_n)$.
Translate the actions to start at zero. To work with axes included during the construction and still end in the free locus, use the rearrangement of §2 on the original box. Its strict sublevel after compression is exactly $\prod_j[0,a_j)$ by the interval formula. In §5 use $L_*=\min(a_1,a_2)$ for the first two coordinates. Then $3u,\lambda\,3u<L_*$ on each test simplex, and $b_j<a_{j+2}$ individually. The cut interval has length at least $L_*^2\prod_{j\ge3}a_j/4$, larger than any individual ball volume. All other steps are unchanged.

Let $n\ge3$, $p>1$, $f(x)=(1+x)^{-p}$, $x=\pi|z_1|^2$ and $y=\pi|z_2|^2$. Consider the open domain

$$
U_p=\{z\in\mathbb C^n\mid y<f(x),\quad
\pi|z_j|^2<1\ (3\le j\le n)\},
\qquad V=1/(p-1).
$$

Its four-dimensional factor is the interior of $X_p$ of [arXiv:2307.01140, Theorem 1.1 and Proposition 6.1](https://arxiv.org/pdf/2307.01140). The latter proposition gives a symplectic embedding of the factor into a bounded set. Taking its open image and the same extra disks therefore gives a bounded connected target. Transport $x$ by the inverse of this identification when working on that image.

For each packing define the span of an individual closed image $I$ as $\max_I x-\min_I x$. Denote by $p_k^{(D)}$ the packing supremum subject to all these spans being at most $D$. The span restriction depends on the chosen coordinate. Write

$$
t=t_k=(n!V/k)^{1/n},\qquad \beta=(p-1)/p .
$$

**Theorem C.** If $5t\le D_k=o(t^{-1/p})$, then

$$
1-p_k^{(D_k)}(U_p)\sim t^\beta . \tag{8}
$$

In particular the unrestricted deficit is at most $(1+o(1))t^\beta$. Further, in **any unrestricted packing** of fraction $\rho>0$ and common capacity $c=t\rho^{1/n}$, let $N_D$ count images of span greater than $D\ge0$. Then

$$
1-\rho+\rho N_D/k\ \ge\ (c^{-1/p}+D)^{1-p}. \tag{9}
$$

Consequently a sequence achieving $1-\rho=o(t^\beta)$ must have at least
$( (1+A)^{1-p}-o(1))\,k t^\beta$ images of span greater than $A t^{-1/p}$ for each fixed $A>0$.

**Proof.** By [symplectic nonsqueezing for a ball and a cylinder](https://doi.org/10.1007/BF01388806), each image has $\max_I y\ge c$. Otherwise an open ball of capacity arbitrarily close to $c$ would fit in a cylinder of strictly smaller capacity. Since $y<f(x)$, each image meets $x<c^{-1/p}-1$. Thus only images counted by $N_D$ can reach $x\ge c^{-1/p}-1+D$. The relative volume of that tail is $(c^{-1/p}+D)^{1-p}$ by integration. The uncovered fraction plus the entire fraction of the counted balls bounds it from above. This proves (9), including the asserted count after substitution.

For the matching construction take $t$ small enough that $5t<1$. Put $d=5t$, $X=t^{-1/p}-1$, $J=\lfloor X/d\rfloor$. For $1\le j\le J$ use a free action box with $x$ between $(j-1)d$ and $jd$, $0<y<f(jd)$, and the other actions in $(0,1)$. Its volume is $B_j=d f(jd)$. Using $x$ and the third action as the first two axes of the box consequence allows every capacity $c<t$, since $f(jd)\ge t$ and $d/4>t$. Monotonicity bounds the difference between the integral on $[0,Jd]$ and the right sum by $d(f(0)-f(Jd))\le d$. The remaining interval to $X$ costs at most $d$. Hence

$$
\sum_j B_j\ \ge\ V(1-t^\beta)-2d .
$$

Set $W=V(1-t^\beta)-2d-JV/k$. This is positive for large $k$. With individual ball volume $v=W/k$ the capacity is below $t$. Each box permits $\lceil B_j/v\rceil-1$ balls, with strict volume slack even for an integral ratio. Their total available count is at least

$$
\sum_j B_j/v-J\ \ge\ k+J(V/W-1)\ \ge\ k .
$$

Select $k$ of these places. All spans are at most $d$. The loss relative to the full volume is at most $t^\beta+2d/V+J/k$. Here $d=O(t)=o(t^\beta)$ and $J/k=O(t^{n-1-1/p})=o(t^\beta)$ because $n\ge3$.

This proves convergence to one under the stated restriction. For each $k$ choose a packing within $o(t^\beta)$ of its restricted supremum, so $\rho\to1$. In (9) take $D=D_k$ and $N_D=0$. The right side becomes
$t^\beta(\rho^{-1/(np)}+D_k t^{1/p})^{1-p}\sim t^\beta$.
This gives the other inequality in (8). $\square$

For any *fixed* finite $k$, (9) also forces the maximum span to diverge in every sequence with $\rho\to1$. The hypotheses of PC-7524 allow such divergence, even on the bounded image. Thus the sharp estimate (8) cannot be read as an unrestricted obstruction.

## 8. Consequences and limits

For example, every domain $\{\sum_j(\pi|z_j|^2)^s<1\}$ for real $s\ge1$ satisfies Theorem A. Taking cubes approaching side $n^{-1/s}$ and using the strict inequality for the packed capacities gives (2) with that limiting side. This includes complex $\ell^4$ balls up to an overall dilation ($s=2$) in all complex dimensions $n\ge2$. Products of convex moment regions with disks or balls remain in Theorem A. Finite polyhedral products and finite piecewise-linear truncations with positive widths fall under Theorem B when they meet its connectivity and triangulation hypotheses.

The four-dimensional examples in [arXiv:2307.01140](https://arxiv.org/abs/2307.01140) motivate a different test. The moment region under $(1+x)^{-p}$ for $p>1$ has a strictly convex decreasing roof and is unbounded. Its product with an interval still lacks convexity and a finite triangulation by bounded simplices. No chart of either type on the bounded image has been established here. Approximating by finite polyhedral pieces gives no uniform positive capacity threshold in §6. This is precisely the quantifier needed to conclude stability from an exhaustion.

The four-dimensional smooth-boundary and rough-boundary results and the higher-dimensional question are discussed in [arXiv:2509.15390, §1.6](https://arxiv.org/pdf/2509.15390#page=10). The ball-target result in the source of §2 does not itself address general moment regions. A [December 2026 preprint, Theorem 2A](https://hexagonmath.org/2612.02285v1) reports a single-ellipsoid result for $L^4$ balls through real dimension fourteen. The argument here gives small unequal-ball packings without an upper dimension bound. It does not claim a single-ellipsoid filling.

A counterexample to PC-7524 must avoid the two full-volume models proved stable here. Whether any bounded connected open set of the requested kind has infinitely many strict deficits remains unresolved by these results.
