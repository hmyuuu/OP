# Point-source circles on translation surfaces under linear deformations

**PC-008861 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and quantifiers

Let $X$ be a compact connected translation surface without boundary, $X^*$ its regular locus, $m_X$ its normalized area and $\lambda=d\theta/(2\pi)$. Normalize the flat area to one by scaling. Write $F^s_\theta p$ for unit-speed straight motion, used only when the whole closed segment avoids the zeros. The excluded directions for a fixed $p\in X^*$ are null. Indeed, the possible first-hit vectors belong to a countable set of relative periods after marking $p$. Write

$$
 \nu_{X,p,t}=(\theta\mapsto(\theta,F^t_\theta p))_*\lambda,\qquad
 E(X)=\{p\in X^*: \nu_{X,p,t}\not\to\lambda\otimes m_X
                     \text{ weakly as }t\to\infty\}.
$$

All time limits below are through real times. We identify points topologically under linear deformations. A determinant-one matrix $A$ postcomposes all flat charts. Up to a left rotation its parameter is $Q=A^{\mathsf T}A$ in the two-dimensional manifold $\mathcal D$ of positive definite real symmetric matrices of determinant one. Use $A=Q^{1/2}$ when a representative is needed. Null sets here refer to smooth area on $\mathcal D$, equivalently to Haar measure after restoring rotations. Dimension means Hausdorff dimension.

**Theorem 1 (all radii).** For every $X$,

1. for each prescribed $p\in X^*$, the set $\{Q:p\in E(AX)\}$ has dimension at most one,
2. for almost every $Q$, $\dim E(AX)\le 1$,
3. more generally, if $P\subset X^*$ has upper box dimension $d<1$, then the set of $Q$ for which $P\cap E(AX)\ne\varnothing$ has dimension at most $1+d$.

The bounds also apply to countable unions of such source sets with a common dimension bound in part 3. In particular $\dim E(Y)\le 1$ for almost every $Y$ in each unit-area stratum for Masur–Veech measure, and likewise for any invariant probability under $\mathrm{SL}_2(\mathbb R)$.

For $p\notin E(Y)$ the averaged displacement converges to
$\int_Y d_Y(p,x)\,dm_Y(x)>0$. For *every* sequence $t_j\to\infty$ the set of directions in which $F^{t_j}_\theta p\to p$ has measure zero. Indeed the measure of this set is at most the liminf of the masses of a closed $r$-ball under the endpoint marginals, hence at most its area by weak convergence. Let $r\downarrow0$. The same reasoning works for any fixed target.

For an estimate simultaneous in the source define
$$
 B_Y(t,r)=\lambda\{\theta:\ \exists p\in Y^*,\
      F^t_\theta p\text{ defined},\quad d_Y(p,F^t_\theta p)<r\}.
$$
The witnessing point may vary with both variables. Strict inequalities make these events open in direction and time by persistence of a regular compact segment.

**Theorem 2 (shrinking balls).** On every deformation family above, outside a set of $Q$ of dimension at most one, $Y=AX$ satisfies
$$
 \lim_{c\downarrow0}\limsup_{t\to\infty} B_Y(t,c\,t^{-1/3})=0. \tag{1}
$$
This holds for almost every $Y$ under the same invariant measures. Thus for *every* regular source and *every* sequence the directions returning with $t_j^{1/3}d_Y(p,F^{t_j}_\theta p)\to0$ form a null set. This follows by the liminf argument at each fixed $c$. In addition, for *every* $X$, without deforming it,
$$
 \lim_{c\downarrow0}\limsup_{T\to\infty}
 \sup_{\substack{I\subset[T,2T]\ \mathrm{interval}\\ |I|\ge T^{1/3}}}
 \frac1{|I|}\int_I B_X(s,c\,T^{-1/3})\,ds=0. \tag{2}
$$

The question in [the original paper, Appendix B, Question 4](https://arxiv.org/pdf/1510.05955#page=13) has an existential reading even on a typical surface. Theorem 1 settles the almost-everywhere **marked** version negatively, and gives joint equidistribution, including ordinary circle averages, at the good points. Its exceptional set may be nonempty. Theorem 2 restricts how fast common recurrence could occur even there. Neither proves or disproves existence of a single example, or existence of some exceptional source on almost every surface in a stratum. Theorems 1 and 2 use no conjectural circle limit in moduli space. A separate implication at a different scale is recorded in Section 8.

## 2. An estimate on a three-dimensional parameter space

The main analytic observation is that inverse squared flight time is linear in the three coefficients of a quadratic form. Its angular dependence parametrizes the cone.

Put $w_\theta=(\cos 2\theta,\sin 2\theta,1)$. For a bounded Borel measurable $f(\theta,u)$, $|f|\le 1$, supported in a fixed compact interval of the real $u$-axis, put
$$
 \mathcal A f(z)=\int f(\theta,z\cdot w_\theta)\,d\lambda(\theta).
$$
Use specified representatives for evaluations on graphs. Let $P_N$ be the Fourier multiplier in $u$ with symbol $\psi(\xi/N)$ for a fixed smooth compactly supported function away from zero. Use the Fourier convention with $2\pi$ in the exponent. For a fixed compact box $D\subset\mathbb R^3$, $N\ge2$, and every $\epsilon>0$, we claim
$$
 \int_D|\mathcal A P_N f|^6\,dz\ \lesssim_\epsilon N^{-2+\epsilon},
 \qquad \|\nabla\mathcal A P_N f\|_\infty\lesssim N. \tag{3}
$$
The second estimate follows by scaling the convolution kernel. Constants may depend on the fixed supports, cutoffs and box. No angular smoothness is required.

**Proof of (3).** Split the multiplier into finitely many smooth pieces of a single sign in frequency, each supported in the interior of a band $bN<|\xi|<2bN$ for a fixed $b>0$. Reflection treats negative frequencies. For a positive piece,
$$
 G(z)=\int\!\!\int a(\theta,\xi)e^{2\pi i\xi z\cdot w_\theta}\,d\xi\,d\lambda(\theta),
 \qquad a=\psi(\xi/N)\widehat f(\theta,\xi).
$$
For almost every $\theta$, $\int |a(\theta,\xi)|^2\,d\xi\lesssim1$ by Plancherel, and the inverse transform is uniformly bounded by the kernel $L^1$ bound. For the integral $G_J$ restricted to directions in $J$, each fixed $z_3$ satisfies
$$
 \|G_J(\cdot,\cdot,z_3)\|_2^2
 \lesssim N^{-1}\lambda(J). \tag{4}
$$
Indeed $(\xi,\theta)\mapsto(\xi\cos2\theta,\xi\sin2\theta)$ has absolute Jacobian $2\xi$ and multiplicity at most two.

Multiply $G$ by a Schwartz function $\rho(z)$ of modulus at least one on $D$, with Fourier support in a fixed small ball about zero. Such a function follows by dilating a band-limited Schwartz function nonzero at zero. The result $H$ is Schwartz and has Fourier support in a fixed-width neighborhood of the cone truncated at radii $bN,2bN$. We use [the cone decoupling theorem, Theorem 1.2](https://arxiv.org/pdf/1403.5335#page=3), in dimension three at $p=6$. After dilation by the frequency scale, with thickness comparable to $N^{-1}$, it gives
$$
 \|H\|_6\lesssim_\eta N^\eta
     \left(\sum_\kappa\|H_\kappa\|_6^2\right)^{1/2}. \tag{5}
$$
Here $\kappa$ partitions the azimuth of the first two frequency coordinates into $O(N^{1/2})$ sectors of width comparable to $N^{-1/2}$, and $H_\kappa$ denotes Fourier restriction to a sector. The exponent before the arbitrary loss is $-1/4+3/12=0$ in the thickness variable. The fixed radial margins absorb the Fourier support of $\rho$ for large $N$. Bounded scales can be included by increasing constants.

For clarity about sharp sector cuts, only angles with $2\theta$ in the $O(N^{-1})$ enlargement of the sector can contribute, since the convolution in frequency shifts a vector of length $\asymp N$ by a bounded amount. Thus by $L^2$ contraction of the cut and (4), integrating in $z_3$ using the rapid decay of $\sup_{z_1,z_2}|\rho(z)|$,
$$
 \|H_\kappa\|_2^2\lesssim N^{-3/2}.
$$
Angles inside and farther than $C/N$ from either boundary contribute the uncut integral times $\rho$, bounded by $O(N^{-1/2})$ by the inverse transform bound. For the remaining boundary strips, of total angular measure $O(N^{-1})$, even the Fourier $L^1$ bound costs only
$$
 \|\widehat\rho\|_1\,O(N^{-1})\operatorname*{ess\,sup}_{\theta}\int |a(\theta,\xi)|\,d\xi
 \lesssim N^{-1/2}.
$$
Consequently $\|H_\kappa\|_6^6\le\|H_\kappa\|_\infty^4\|H_\kappa\|_2^2\lesssim N^{-7/2}$. Raising (5) to the sixth power costs the cube of the sector count, so the exponent is $3/2-7/2=-2$ plus $6\eta$. This proves (3).

### A covering consequence

Choose a smooth compactly supported symbol $\phi$ equal to one near zero and let $L_N$ be the multiplier $\phi(\xi/N)$. Its Schwartz kernel is $N\ell(Nu)$, $\int\ell=1$. Then $P_N=L_{2N}-L_N$ has the required annular support.

For a dyadic $T\to\infty$, let $f_T$ have the uniform bounds used above. At a dyadic cutoff $M\asymp T^a$, $0<a\le1$, consider
$$
 \mathcal H_T(z)=\sum_{N\ge M,\ N\ {\rm dyadic}}|\mathcal A P_N f_T(z)|.
$$
On each fixed compact parameter box the set where $\mathcal H_T>\delta$, for fixed $\delta>0$ and all large $T$, is covered at each $N\ge M$ and then unioned over $N$, using at most
$$
 C_\epsilon N^{1+\epsilon}\quad\text{balls of radius }1/N\text{ at level }N. \tag{6}
$$
Indeed take thresholds $\tau_N=(1+\log_2 N)^{-2}$, whose tail tends to zero. At points exceeding the threshold for one term, the derivative bound retains half its size in a ball of radius $c\tau_N/N$. A maximal $1/N$-separated set has disjoint such small balls for sufficiently small fixed $c$. Apply (3) on a slightly larger box. The number is $O_\epsilon(N^{1+\epsilon/2}\tau_N^{-9})$, giving (6). The estimates are uniform in $f_T$.

Under any fixed Lipschitz projection into a two-dimensional parameter patch, the resulting area is $O_\epsilon(M^{-1+\epsilon})$ for $0<\epsilon<1$. The limsup over dyadic $T$ of those projected sets has dimension at most one. For $s>1+\epsilon$, sum $C N^{1+\epsilon-s}$ over dyadic $N\ge M$ and then over dyadic $T$. Let $\epsilon\downarrow0$.

For uniformly bounded profiles of common compact support, continuous in $u$ for almost every angle, pointwise convergence of $L_N$ followed by dominated convergence gives
$$
 |\mathcal A f_T(z)-\mathcal A L_M f_T(z)|\le\mathcal H_T(z). \tag{7}
$$

## 3. From ellipses to the cone

Set
$$
 Z(z)=\begin{pmatrix}z_3+z_1&z_2\\z_2&z_3-z_1\end{pmatrix},
 \qquad v_\theta=(\cos\theta,\sin\theta).
$$
Then $v_\theta^{\mathsf T}Z(z)v_\theta=z\cdot w_\theta$. Work on a compact patch of $\mathcal D$ and $T\le t\le2T$. Define $z$ by
$$
 Z(z)=(T/t)^2Q,\quad
 \pi(z)=Z(z)/\sqrt{\det Z(z)}=Q,\quad
 s=\frac{t}{|Av_\theta|}=\frac{T}{\sqrt{z\cdot w_\theta}}. \tag{8}
$$
These $z$'s lie in a fixed compact part of the positive definite cone, with Lipschitz projection $\pi$. Cover by finitely many fixed boxes there. Choose $0<u_-<u_+$ bracketing all the dot products strictly and fix a smooth cutoff $0\le\chi\le1$ supported in $(u_-,u_+)$ and equal to one on their range. Thus $s\asymp T$ throughout the cutoff. The new angle $\alpha=\arg Av_\theta$ has derivative $1/|Av_\theta|^2$ by the determinant rule. Both the density and the Lipschitz constants of the changes of flat metric are bounded on the patch. The trajectory in $AX$ at $(\alpha,t)$ is exactly the old trajectory at $(\theta,s)$ under the point identification.

We may use countably many patches. For joint equidistribution it suffices to test unweighted old-angle integrals of $b(\theta)h(F^s_\theta p)$, with $b,h$ continuous, $h$ centered on $X$. Indeed at each fixed $Q$ the angle change and its density can be absorbed into $b$, and the area measure is preserved. A countable dense family of product tests suffices by uniform approximation, taking $h$ Lipschitz. We may bound both factors by one after scaling.

### Uniform long-segment averages

For almost every $\theta$ the directional flow is uniquely ergodic by [the directional unique ergodicity theorem](https://arxiv.org/abs/math/0611827), and there are no saddle connections in that direction since their directions are countable. For such $\theta$ and centered $h$,
$$
 D_\theta(L)=\sup_\gamma\left|L^{-1}\int_0^L h(\gamma(r))\,dr\right|\longrightarrow0, \tag{9}
$$
over all regular segments of that length in that direction.

To see the uniformity, suppose a sequence of segments of diverging lengths violates it. Extend each constantly beyond its ends and translate the time origin to a uniform point of the segment. These path laws have a weak limit along a subsequence by compactness of the space of 1-Lipschitz paths into $X$ with local uniform convergence. The limit is stationary, since a fixed time translation costs only the two end intervals divided by the length. On each fixed compact time interval the extensions are absent with probability tending to one. Limit paths are locally straight with velocity $v_\theta$ in translation charts and in the local branched Euclidean coordinate at a zero. In detail, on an interval lying inside such a chart, uniform convergence puts the approximating paths in the chart and the coordinate increments pass to the limit. One may first take the closed sets of limits of genuine segments on $[-n,n]$, each of full limiting probability, and then intersect over $n$. Visits to zeros are isolated by the coordinate law, and two consecutive visits would give a saddle connection. A stationary path law with at most one visit per path gives probability zero to any visit, by summing over disjoint unit time intervals. Its time-zero marginal is therefore invariant on the full regular flow locus and equals $m_X$ by unique ergodicity. This contradicts the chosen averages after fixing their sign or a convergent subsequence of their complex values.

## 4. Proof of Theorem 1

Use
$$
 f_{T,p}(\theta,u)=\chi(u)b(\theta)h(F^{T/\sqrt u}_\theta p),
 \tag{10}
$$
extended by zero off the support. For each $p$ set the profile to zero in directions hitting a zero at any positive time. This changes no angular integral and supplies continuity in $u$. Let $M$ be a dyadic number comparable to $T^a$, $0<a<1$. Then
$$
 \sup_{p,z}|\mathcal A L_M f_{T,p}(z)|\longrightarrow0. \tag{11}
$$
In fact, for each good direction in (9), a kernel centered at $u_0=z\cdot w_\theta$ gives the time weight
$$
 W(s)=M\ell(M(u_0-T^2/s^2))\chi(T^2/s^2)\,2T^2/s^3 .
$$
It has $L^1$ norm $O(1)$ and $\|W'\|_1=O(M/T)$, uniformly, by change of variables and differentiation on $s\asymp T$. Put $L=(T/M)^{1/2}$. Replacing $h(F^s_\theta p)$ by its forward average over length $L$ costs $O(LM/T)$ by translating $W$ in $L^1$. The replacement is bounded by $D_\theta(L)$. These bounds are uniform in $p,u_0$, including the zeroed directions. The supremum in (9) is measurable since one can take a countable dense set of starts on the open set of regular segments, using continuity there. Dominated convergence in angle proves (11).

For prescribed $p$, (7), (11), (6) and projection by (8) yield part 1 by taking a countable set of positive thresholds tending to zero and the countable test family. This uses the entire interval $[T,2T]$ before projection. No discretization of possible recurrence times is needed.

### Dependence on the starting point

For a fixed regular $p$ let $\mathcal V_p$ consist of directed segments from $p$ to a zero without an interior zero. Their number of length at most $R$ is $O_p(R^2)$ for $R\ge1$. We use the classical quadratic saddle connection upper bound, for example [Theorem 1.4 here](https://arxiv.org/pdf/1705.10847#page=5) with the full angular range. To avoid a convention about order-zero marks, in positive genus with zeros take a double cover by cross-gluing two copies along a simple slit from $p$ to a zero, branched at the two ends. The pulled-back translation structure has a genuine zero over $p$. A segment in question cannot pass through $p$ again, since the same direction would then be periodic. It lifts to a saddle connection. Rescaling the cover only changes constants. Without zeros the list is empty. Dyadic summation, using the positive distance to the zeros, gives
$$
 \sum_{\gamma\in\mathcal V_p,\ |\gamma|\le R}|\gamma|^{-1}\le C_p(1+R). \tag{12}
$$

For $q=p+w$ in a sufficiently small embedded regular disk about $p$, $r=|w|$, compare rays of the same direction through time $L_0\ge1$. Outside an angular set of measure at most $C'_p r(1+L_0)$, the rays stay at distance at most $r$ up to that time. Here is the geometric justification. Launch rays from the whole segment $p+bw,\ 0\le b\le1$. Exclude the null directions hitting a zero from $p$ and the two parallel directions to the segment. If some launch hits a zero by $L_0$, there is a first bad parameter $b_0>0$, by openness of regularity. Let its first hit be at time $l$. The strip for $b<b_0$ develops by $bw+sv_\theta$, since transition maps are translations. Its diagonal to $(b_0,l)$ gives a straight segment in $\mathcal V_p$ of vector $b_0w+lv_\theta$. The endpoint is the specified zero by continuity up to any time below $l$ and the unit-speed bound for the remainder. Thus the length is at most $L_0+r$, and the angle differs from the segment direction by $O(r/|\gamma|)$, taking $r$ less than a quarter of the distance to the zeros. Sum (12). With no bad launch the transverse segment at every time has length $r$, proving the comparison.

Denote the integral of (10) on the graph by $J_{T,p}(z)$. The comparison implies
$$
 |J_{T,p}(z)-J_{T,q}(z)|\le C''_p(1+T)d_X(p,q) \tag{13}
$$
for sufficiently near $q$, uniformly on the patch. The zeroed directions for the two endpoints have measure zero. Exhaust the regular points by countably many classes on which (13) holds with constant at most $j$ and neighborhood radius at least $1/j$, for integers $j$. Only the first point in (13) needs these bounds.

For a fixed class, test and error threshold $\delta>0$, take a net of mesh $\delta/(8jT)$ on $X$. It has $O_{j,\delta}(T^2)$ regular centers by finite flat cone charts, with centers moved slightly if necessary. A point in the class having $|J_{T,p}|>\delta$ at some $t\in[T,2T]$ forces its nearby net center to exceed $\delta/2$ at that very parameter. For each center, the area of metrics where this happens is $O_\epsilon(T^{-a(1-\epsilon)})$ by (6) and (11), with constants independent of the center. The event is measurable by continuity of the integral in $z$ and compactness of the time range. Thus the integral over metrics of the sum of the $s$-powers of diameters of the selected net balls over all sufficiently large dyadic $T$ is bounded by a constant times
$$
 \sum_{T\ {\rm dyadic}} T^{2-s-a(1-\epsilon)}. \tag{14}
$$
For any $s>1$ choose $a<1$ near one and $\epsilon>0$ small to make the exponent negative. For almost every metric the sum is finite, so the limsup has zero $s$-dimensional Hausdorff measure by using the tails as covers. Intersect the full-measure conclusions over the countable data and $s\downarrow1$. This proves part 2.

For part 3 use instead $O(T^{d'})$ centers for $P$, $d'>d$. Cover exceptional **metrics** by (6) for each center. The dyadic sum is now bounded by a constant times $\sum_T T^{d'+a(1+\epsilon-s)}$ for $s>1+\epsilon$. Given $s>1+d$, choose $d',a,\epsilon$ making this summable. The same countable exhaustion suffices.

For explicit margins in these two sums let $0<g\le1$, $a=1-g/4$ and $\epsilon=g/4$. In (14) use $s=1+g$ to obtain $-g/2-g^2/16$. For part 3 take $s=1+d+g$, $d'=d+g/4$ to obtain $-g/2+dg/4+3g^2/16\le-g/16$.

## 5. Counting possible return periods for all sources

A different geometric input is needed for (1). On a surface $Y$ a *period* here is the vector integral of the translation form around a closed rectifiable curve. Its value depends only on absolute homology. A short closing path can pass through a zero because the form extends across zeros. No discreteness of the full period group is assumed.

**Lemma.** Fix a compact subset $K$ of a unit-area stratum and $B<\infty$. On each $Y\in K$, consider all loops made of a regular upward vertical segment of length in $[L,L+1]$ and a closing path of length at most $B$, from arbitrary starting points. The number of distinct period vectors of these loops is at most $C(K,B)(1+L)$ for $L\ge0$.

**Uniform local geometry.** Use finitely many triangulation neighborhoods on $K$. A saddle connection triangulation exists in genus at least two, see [Lemma 1.11](https://arxiv.org/pdf/1411.1827#page=7). In a sufficiently small period coordinate neighborhood its nondegenerate Euclidean triangles persist by varying the edge vectors subject to the triangle relations and gluing the same pairs. The affine maps on triangles are uniformly bi-Lipschitz. For tori use a parallelogram split into triangles with a regular vertex. Thus numbers of edges and triangle diameters are uniformly bounded, say diameters by $D\ge1$. We also have the following two uniform facts.

* Curves of bounded length which are closed represent only boundedly many homology classes on each $Y$. Pull them back to one of the finitely many reference surfaces. Subdivide into boundedly many arcs shorter than a small Lebesgue number for a cover by simply connected disks, and move subdivision points to a sufficiently fine finite net. Connecting consecutive net points by fixed short paths gives a homotopic loop because each original arc, its short end connectors and the replacement path together have diameter below the Lebesgue number. This proves the assertion, including for cone disks.
* Short path pieces of uniformly small length meeting each other lie together in a disk on which there is a single primitive of the translation form, possibly branched at a vertex. This follows from the same disk cover and the uniform bi-Lipschitz maps. In that coordinate two transverse straight pieces have at most one crossing. Subdividing a bounded edge and a vertical ray of length $n$ this way bounds their number of transverse crossings by $O_K(1+n)$.

**Proof of the lemma.** Bounded $L$ follows from the first fact. Otherwise, within the first $D$ units the segment reaches the interior of an edge transverse to the vertical. Indeed one exits a triangle by then, and following a vertical edge to a singular vertex would violate regularity. For precision, one can perturb the initial point of any given regular segment slightly so that it starts in a triangle interior and misses the vertices, including any regular vertices. Join the old and new endpoints by the short connecting paths of this homotopy at both ends, adding at most one to the closing length and preserving the period. This also handles tori. Start the retained piece at this edge crossing and retain the integer part $n$ of the remaining length. There are $O_K(1)$ possibilities for $n$ and the discarded ends increase the closing allowance by at most $D+1$.

On a fixed transverse edge, cut at the starting points that hit a singularity by time $n$. These arise from the finitely many incoming vertical separatrices followed backwards for length at most $n$, stopping at any earlier singularity. The second fact gives $O_K(1+n)$ cuts. In each remaining open interval all time-$n$ paths are homotopic with moving endpoints. The tracks at the initial and final ends have lengths at most the edge length, since the time-$n$ map is locally a translation there. Fix one representative path in the interval. Any loop under consideration can be represented in its homology class by this path and a closing path of bounded length, using the two endpoint tracks. Differences between such loops are represented in homology by loops of bounded length obtained from pairs of closing paths. The first fact bounds the number of periods per interval independently of $n$. Summing over edges, intervals and integers proves the lemma. $\square$

### A radial estimate on a fixed surface

Let $0<r\le1$. Rotate direction $\theta$ to the upward vertical by $R_\theta$ and use the auxiliary surface
$$
 Y_{\theta,r}=\operatorname{diag}(r^{-1},r) R_\theta X .
$$
For each $\eta>0$ there is a compact $K=K(X,\eta)$ such that for every such $r$ all but at most $\eta$ of the angles give $Y_{\theta,r}\in K$. Here and below angular sizes are normalized. Indeed a saddle connection shorter than $\sigma$ there comes from one of length $l\le\sigma/r$ on $X$ with horizontal component after rotation at most $\sigma r$. For each vector the fraction of angles is $O(\sigma r/l)$, including both possible orientations. The fixed-surface quadratic bound and dyadic summation give $\sum_{l\le H}1/l\lesssim_X H$ for all $H>0$, using the positive shortest length. The union has measure $O_X(\sigma^2)$. Apply [the compactness criterion, Theorem 9.7](https://arxiv.org/pdf/math/0611827#page=25). On a torus the same proof uses nonzero lattice vectors, the elementary disk count, and compactness of unimodular lattices with shortest vector bounded below (choose a shortest primitive vector, complete it to a basis and reduce the parallel component of the second vector).

For $s>0$ write $e_r(\theta,s)$ for the indicator of the existence of **some** regular source returning within $r$ in that direction at time $s$ on $X$. Suppose $Y_{\theta,r}\in K$. For $s$ in any interval $I$ of length $H$ inside a fixed range $[a_0T,b_0T]$, $0<a_0<b_0$, we have
$$
 \int_I e_{2r}(\theta,s)\,ds
 \ \le C_{K,a_0,b_0}\,(1+Tr)(1+Hr)r. \tag{15}
$$
Indeed a witnessing segment becomes a vertical segment of length $sr$ on $Y_{\theta,r}$. A closing path of old length $<2r$ now has length $<2$ and vertical component of magnitude at most $2r^2$. The interval of possible vertical lengths is covered by $O(1+Hr)$ unit intervals. By the lemma the periods possible in each are $O_K(1+Tr)$. For each such period $v$, $|sr-v_2|\le2r^2$ restricts the old time to an interval of length $4r$. This proves (15). All estimates count possible periods, irrespective of the number of starting points realizing one period.

For (2) take $r=cT^{-1/3}$, $0<c\le1$, divide (15) by $H$ and integrate in angle, bounding the discarded angles by $\eta$. The four terms before the constant are
$$
 r/H+r^2+Tr^2/H+Tr^3 .
$$
When $H\ge T^{1/3}$ their limsup is at most $c^2+c^3$. First send $c\downarrow0$ at fixed $\eta$, then $\eta\downarrow0$. This proves (2).

## 6. From radial windows to all times in Theorem 2

Fix $c\in(0,1]$, $T$ dyadic, $r=cT^{-1/3}$. Use the same $z,\chi$ as in Section 3. To handle existence of a source without any continuity assumption on a maximizing choice, form the profile
$$
 g_T(\theta,u)=\chi(u)\frac1r\int_0^r e_{2r}(\theta,T/\sqrt u-v)\,dv .
$$
Use zero off the cutoff, and take $T$ large enough that all times in this definition are positive on the support. The profile is measurable, bounded by one and continuous in $u$ by interval integration. At the graph values in (8) it majorizes $e_r(\theta,s)$. A witness at time $s$ still works with tolerance $2r$ throughout $[s-r,s]$, since its trajectory is regular up to time $s$ and has speed one.

Take $M\asymp T^{1/2}$ dyadic. Discard the at most $\eta$ of directions from Section 5, whose contribution to $\mathcal A L_M g_T$ is bounded by $\eta\|\ell\|_1$. On each good direction divide the $u$-axis into bins of length $1/M$ indexed by integer offsets $k$ from $u_0=z\cdot w_\theta$. On bin $k$ the absolute kernel is $\lesssim M(1+|k|)^{-2}$. Intersecting with the cutoff gives old times in an interval of length $O(T/M)$, with $|du/ds|\lesssim1/T$. For each $0\le v\le r$ the shifted interval stays inside a fixed range comparable to $T$. Apply (15), average in $v$ and sum the bin weights to get, uniformly in $z$,
$$
 |\mathcal A L_M g_T(z)|
 \le \eta\|\ell\|_1+C_{K}\,\frac MT(1+Tr)(1+Tr/M)r . \tag{16}
$$
Patch constants are implicit. The four terms here are $Mr/T,r^2,Mr^2,Tr^3$. For fixed $c$ only $c^3$ survives the limit. By (6) and (7), outside a projected set of dimension at most one, the high frequency contribution tends uniformly to zero over the whole dyadic time block. Use countably many $c=2^{-j}$ and thresholds. The exceptional set can be taken common to these choices.

By (8), a return with tolerance $c' t^{-1/3}$ on $AX$ becomes one of tolerance at most $\|A^{-1}\|c'T^{-1/3}$ on $X$. The angular density factor is uniformly bounded on a patch. Choose $c'$ to make this tolerance at most $cT^{-1/3}$. For each fixed $\eta$ the limsup is bounded by a patch constant times $\eta\|\ell\|_1+C_Kc^3$. Take first $c\downarrow0$ along the countable sequence, using monotonicity, then $\eta\downarrow0$. This proves (1).

## 7. Transfer to invariant measures

For clarity, all statements here are local on ordinary stratum charts, with finite orbifold quotients harmless. The failure set for joint convergence in the bundle of regular marked points is Borel. In local triangulation trivializations, tests from a countable dense family on the common compact model suffice. For fixed finite time the integral depends continuously on time, surface and regular source by persistence for almost every direction and dominated convergence. The target area also varies continuously. Hence one can test failure by rational times and thresholds.

The condition $\dim E(Y)>1$ is universally measurable. For example, in a countable collection of regular coordinate disks it can be expressed as existence of a probability carried by the Borel failure section with a ball bound $C r^s$ for some rational $s>1$ and integer $C$, by Frostman's lemma for Borel sets (see also the discussion following [Corollary 1.3 here](https://arxiv.org/pdf/2408.04885#page=2)). One disk suffices if the dimension exceeds one. Integration of a Borel indicator against a variable probability is Borel, and ball bounds can be tested on rational balls, extending by enlargement. Projection gives an analytic set. For (1) openness of the strict witness condition gives lower semicontinuity of the angular mass by Fatou, so rational times suffice for the suprema over open tails, and countably many $c$'s suffice. These arguments allow completed-measure Fubini.

Both conclusions are invariant under left rotations. Polar decomposition lifts the full smooth-area assertions to Haar-almost every $A$. If $m$ is any invariant probability, integrate the failure indicator at $AX$ against $m(dX)$ and a compactly supported probability density in Haar measure $dA$. Integrating first in $A$ gives zero for every $X$, and first in $X$ gives the $m$-mass of failure by invariance. This proves the stratum assertions, using normalized Masur–Veech volume on each component.

## 8. A uniform obstruction on every surface and a separate conditional refinement

**Theorem 3.** For every $X$,
$$
 \lim_{c\downarrow0}\limsup_{T\to\infty}
 \lambda\{\theta:\exists s\in[T,2T],\ \exists p\in X^*,\
       F^s_\theta p\text{ defined},\ d_X(p,F^s_\theta p)<c/T\}=0. \tag{17}
$$
Here even the time in the block may depend on the direction.

Use $Y_{\theta,1/T}$ as in Section 5, excluding at most $\eta$ of the directions to stay in a compact set $K$. On $Y_{\theta,1/T}$ the witness gives a vertical segment of length in $[1,2]$ with endpoint distance $<c$.

We claim that for each $\varepsilon>0$, if $c$ is sufficiently small depending on $K,\varepsilon$, this forces a saddle connection of length at most 3 with horizontal component of absolute value $<\varepsilon$, or a nonzero lattice vector with those bounds for tori. Otherwise take a convergent sequence in $K$ violating the claim with $c\to0$. Use the triangulation identifications of Section 5 and pass to a limit of the lengths and the paths parametrized on $[0,1]$, using uniform Lipschitz bounds. The result is a closed path, locally developing with constant vertical velocity of magnitude in $[1,2]$. Indeed on small simply connected disks the local primitives of the forms converge uniformly up to additive constants, from the converging edge vectors and affine triangle identifications, including at vertices. Coordinate increments along subintervals therefore pass to the limit.

If the closed path meets zeros, the visits are isolated and cutting cyclically at them gives a vertical saddle connection of length at most 2. Otherwise the path is a periodic trajectory. On a torus it gives a lattice vector. In higher genus its cylinder has a boundary containing a vertical saddle connection of length at most the period. To recall the argument, use the least period and extend the embedded band of parallel closed trajectories transversely. Its width is finite by area. At a limiting boundary the transverse parametrization extends continuously by the length bound on transverse segments. If the whole boundary were regular, flow boxes would extend the band, or the transverse ends would identify to give a whole flat torus component. Indeed a regular meeting of two parallel leaves identifies a whole leaf by flow uniqueness, with collars on the two sides. A limiting leaf cannot have a smaller period, since that return persists on a regular neighborhood by translation holonomy. Thus a boundary meets a zero and cutting that boundary as above gives the required segment. A saddle connection persists with nearby vector under small changes in the stratum. This follows by developing a narrow neighborhood of its compact regular middle and its two end sectors, then joining the nearby endpoint images by a straight segment in the same chain of charts. For a loop one uses separate copies of the end sectors. Lattice vectors persist as well. This contradicts the supposed violations and proves the claim.

Pull the short vector back to $X$. Its length is at most $3T$ and its component perpendicular to $v_\theta$ is $<\varepsilon/T$. As in Section 5 the angular union has measure
$$
 O_X\!\left(\frac{\varepsilon}{T}\sum_{l\le3T}\frac1l\right)
 =O_X(\varepsilon).
$$
The limsup in (17) is bounded by $\eta+O_X(\varepsilon)$ once $c$ is sufficiently small. This proves (17).

### Conditional refinement for a fixed time

Suppose the distributions of $Y_{\theta,1/T}$ converge as $T\to\infty$ to a rotation-invariant probability on the unmarked stratum. Then for every fixed $C<\infty$,
$$
 B_X(T,C/T)\longrightarrow0. \tag{18}
$$
For genus at least two this hypothesis is the conclusion of the individual circle limit in [*Expanding circles and periodic families in rational billiards*, Theorem 1.1, preprint v1](https://hexagonmath.org/pdf/2612.04666v1#page=3). We isolate (18) as conditional on that input and have not verified the preprint's proof. It is unnecessary for (1), (2), (17) and Theorem 1.

Indeed the rescaled loop now has length at most $1+C$ and vertical period within $C/T^2$ of 1. On any compact $K$ as above the event is contained in a finite union over compact chart pieces of closed conditions $|v_2-1|\le b$, for any fixed $b>0$ and all large $T$. Here the finite lists of homology classes on each piece are given by the short closed curve argument in Section 5, their periods vary continuously, and charts may be taken with compact lifts under the finite local quotients. These closed unions decrease as $b\downarrow0$ to a subset of the surfaces having an absolute period with second coordinate 1. That set has measure zero for any rotation-invariant probability, since on each surface there are countably many periods and each has at most two such rotations. Use the closed-set bound under weak convergence, then $b\downarrow0$, and finally let the angle loss outside $K$ tend to zero. Notice that (18) fixes the time and allows a fixed constant $C$, whereas (17) permits the full dyadic time range.

## 9. Scope and verification

The all-radii assertion uses a parameter average over metrics to control the exceptional set. It gives no way to discard a specified exceptional metric. The mesh argument (14) costs two powers of $T$ for a two-dimensional source space and recovers only about one from metric projection. It does not remove the last dimension of possible exceptional sources. In (16) the term $Tr^3$ is the obstruction to taking a general tolerance tending to zero by this argument.

The original [density-one theorem](https://arxiv.org/pdf/1510.05955#page=2) allows a sparse sequence of bad radii. The [cylinder approximation in Proposition 1.3 and Theorem 1.4](https://arxiv.org/abs/1912.10250) uses direction-dependent scales. The [affine circle factor construction in Section 3.3](https://arxiv.org/abs/2410.11117) supplies an obstruction on surfaces with that factor. Our estimates impose no such factor condition. In particular, on almost every genus-two surface the averaged displacement test works outside a set of sources of dimension at most one.

For completeness, if $Y$ has a nonconstant circle-valued affine function with linear part $l$, the first character of the increment along a regular ray is $\exp(2\pi i t\,l(v_\theta))$. Its angular average vanishes in the limit by the Riemann–Lebesgue lemma, since the distribution of $l(v_\theta)$ has the integrable arcsine density on $[-\|l\|,\|l\|]$. Common recurrence would force the average along the sequence to tend to one by dominated convergence. This known obstruction includes every flat torus by taking a nonzero dual lattice vector.

### An example without any affine circle factor

Let $w=1+\sqrt2$. Take the polygon with cyclically ordered vertices
$$
 A=(0,0),\ B=(1,0),\ C=(w,0),\ D=(w,1),\ E=(1,1),\ F=(1,w),\ G=(0,w),\ H=(0,1).
$$
Pair by translations $AB\sim GF$, $BC\sim ED$, $CD\sim AH$, $EF\sim HG$, with letters in corresponding order. There is one vertex class, four edges and one face, so the genus is two. The single cone angle is $6\pi$. All polygon edges give closed curves in the quotient. In each coordinate direction there are absolute periods of lengths $1$ and $\sqrt2$. A circle-valued affine function would have a linear part integral on all these periods. Both coefficients must vanish by irrationality. The obstruction to such a factor persists under scaling to area one and every invertible linear change of charts, by pullback. Theorem 1 thus gives a family with no such factor on which, for almost every metric, even a prescribed regular point such as the image of $(1/2,1/2)$ has positive limiting mean displacement. There is no claim about that point at the undeformed metric.

### Finite checks

The companion script checks finite algebraic identities and the exponent arithmetic behind (3)–(8), (11)–(17), including the strict choices needed for the Hausdorff sums. It exercises the geometric counts on finite exact examples. The proofs of the analytic and geometric estimates and the cited external theorems require mathematical review. The script is not a formal proof of them.
