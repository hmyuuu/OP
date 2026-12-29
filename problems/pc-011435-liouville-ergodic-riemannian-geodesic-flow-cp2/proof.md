# Uniform angular estimates for smooth geodesic flows on the complex projective plane

**PC-11435 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

How well can membership in a measurable invariant set be predicted from the initial position of a geodesic? On the standard smooth $M=\mathbb{CP}^2$ we construct smooth metrics for which the maximal correlation in this question tends to zero. The supremum includes arbitrarily small invariant sets and arbitrarily fine spatial tests. We obtain the same result allowing any fixed number of spherical harmonic degrees in the velocity and allowing approximate eigenfunctions at *any* temporal frequency. The main difficulty is controlling the angular averages of functions whose $L^2$ mass may concentrate near a branch surface.

Write $S_gM$ for the unit tangent bundle, $\mu_g$ for probability Liouville measure, and $U_g(t)u=u\circ\phi_g^t$ for the unitary geodesic group. Thus $U_g(t)=e^{itA_g}$ with $A_g=-iX_g$ self-adjoint, where $X_g$ is the flow derivative. Use complex $L^2$, with norm $\|\cdot\|_g$ and mean denoted by $\mu_g(u)$. On each unit three-sphere use uniform probability and let $P_{g,m}$ project orthogonally onto spherical harmonics of degrees $0,\ldots,m$. There is **no restriction in the position variable**. In particular $P_{g,0}$ is conditional expectation given position. Put

$$
 D_m(g,d)=\sup_{\lambda\in\mathbb R}\ \sup_{\substack{
 u\in\operatorname{Dom} A_g,\ \mu_g(u)=0,\ \|u\|_g=1\\
 \|(A_g-\lambda)u\|_g\le d}}\|P_{g,m}u\|_g ,
 \qquad d\ge0,
$$

with empty supremum zero. The inner tests are called quasimodes.

**Theorem 1.** There are $C^\infty$ metrics $g_\epsilon$ on $M$, $0<\epsilon<\epsilon_0$, such that, for every fixed $m\ge0$,

$$
 \boxed{\displaystyle\lim_{(\epsilon,d)\to(0,0)} D_m(g_\epsilon,d)=0.} \tag{1}
$$

The metrics are uniformly equivalent to a fixed smooth metric and have a common sectional curvature lower bound. They agree outside a shrinking tube about a smooth conic with one fixed metric $g_0$ of cone angle $\pi$. Its geodesic flow, defined for all times on a conull set, is mixing. For $1\le p\le\infty$,

$$
 \|\mathrm{Rm}(g_\epsilon)\|_{L^p(g_\epsilon)}
 \asymp_p \epsilon^{2/p-2}. \tag{2}
$$

The lower estimate applies even to other uniformly equivalent smooth fillings agreeing with $g_0$ for $r\ge\epsilon$ in our coordinates.

One can also realize (1) with **real analytic** metrics, and each finite tolerance in (1) holds on a nonempty open set of smooth metrics (Section 6). A variant with a positive-measure trapped set for every $\epsilon$ satisfies (1) and (2) as well (Section 7).

**Consequence for the card.** For any invariant set $B$ of measure $b\in(0,1)$ write $b(x)$ for the fraction of unit directions at $x$ in $B$, and let $\nu_g$ denote normalized Riemannian volume. Then

$$
 \int |b(x)-b|^2\,d\nu_{g_\epsilon}(x)
 \le D_0(g_\epsilon,0)^2\,b(1-b). \tag{3}
$$

This is (1) applied to $(1_B-b)/\sqrt{b(1-b)}$ at frequency zero. More generally the norm of the mean-zero invariant projection restricted to $\operatorname{ran} P_{g,m}$ is at most $D_m(g,0)$, by taking adjoints. Thus the asymptotic time-average variance tends uniformly to zero on the unit ball of this space, by the mean ergodic theorem. In particular no nonconstant invariant in this space can exist for sufficiently small $\epsilon$ at fixed $m$.

For a single metric, vanishing of the invariant projection on every one of these spaces is equivalent to ergodicity by density. Our estimates let the metric depend on the tolerance and angular resolution. The example in Section 7 demonstrates the quantifier gap.

**Corollary 2 (long-time correlations).** Fix $m$. For $g=g_\epsilon$ let $F$ range over all mean-zero unit vectors of $\operatorname{ran} P_{g,m}$ and $H$ over the entire unit ball of $L^2(\mu_g)$. Then

$$
 \lim_{\epsilon\downarrow0,\ T\to\infty}
 \sup_{F,H} \frac1T\int_0^T|\langle U_g(t)F,H\rangle_g|^2\,dt=0 .
$$

The two limits are joint, with no upper bound on the observation time as a function of the smoothing scale. In particular one can fix any positive tolerance, choose a smooth metric, and meet that tolerance for all sufficiently long times and all these tests at once. See Section 6 for the estimate.

## 2. A mixing metric with a swap symmetry

We use [1, Definitions 4.8 and 4.10, Theorem 5.16(2)] in a specific form. The symmetry is important here. Existence of some Bernoulli metric on a product alone would not give it. Appendix A details the rank argument needed for this use, including how to handle visits to a tube with just one finite endpoint.

Take four circles of period $2\pi$, with coordinates $x_1,\ldots,x_4$. For $i=1,2,3$ let $\gamma_i$ act on its indicated pair by

$$
 (x_i,x_{i+1})\longmapsto(\pi-x_i,-x_{i+1})
$$

and fix the other coordinates. In [1] take $A=\{1,2,3,4\}$, $E=\{2\}$, $\Gamma=\langle\gamma_1,\gamma_3\rangle$. The quotient $Y$ is a product of two identical two-spheres. Each factor is a torus modulo a translated central inversion with four fixed points, using the smooth coordinate $z^2$ in centered flat complex coordinates at each such point. For instance the quotient is an oriented surface of Euler characteristic $(0+4)/2=2$.

Recall the tube prescription on the covering torus. In each consecutive coordinate pair take the four open disks of radius $\pi/10$ about

$$
 x_i\equiv\pi/2,\qquad x_{i+1}\equiv0\pmod\pi .
$$

Take their products with the remaining circles. Adjacent types have separated closures because the common coordinate centers differ by $\pi/2$ modulo $\pi$. Disjoint coordinate pairs allow simultaneous product replacements. Replace the flat pair on these tubes by special caps of respective orders $(2,1,2)$ with identical choices for equal orders. These are the pullbacks of rotational extended caps by $z\mapsto h(|z|)(z/|z|)^k$, with $h(r)=r^k$ near zero, glued to the flat exterior to all orders [1, Proposition B.1]. Use their diagonal polar form, invariant under all orthogonal maps of the centered disk. The resulting tensor descends to a smooth Riemannian metric $G$ on $Y$. Its flow is Bernoulli by the cited result. Only mixing will be needed.

On the four-torus set

$$
 J(x)_j=x_{5-j}+(-1)^{j+1}\pi/2 .
$$

Then $J^2=1$, $J\gamma_iJ^{-1}=\gamma_{4-i}$, and $J$ maps the disks and their orders to the indicated reversed types. On centered disks it exchanges the two coordinates. This is smooth downstairs even in the squared charts since $z\mapsto i\bar z$ induces $w\mapsto-\bar w$. Consequently $J$ induces an isometric involution $\tau$ of $(Y,G)$. It has the form $(a,b)\mapsto(Fb,F^{-1}a)$, for the diffeomorphism $F$ induced by the reversed shifted pair. Identifying the second sphere by $F$ and both spheres with $\mathbb{CP}^1$ makes this exactly the swap. Its fixed set $D$ is the diagonal. It is totally geodesic by uniqueness of geodesics, with differential of the swap equal to $-1$ on the real normal two-plane.

On the complement of $D$ take the isometric quotient by $\tau$. The set of unit vectors whose geodesics ever hit $D$ is null. Indeed it is the countable union of images of $(S_GY)|_D\times[-j,j]$ by the flow map, of dimension at most $2+3+1<7$. On the complementary invariant set the descended flow is mixing for normalized Liouville measure, since lifting observables to $Y$ preserves their integrals and correlations. This proves the dynamical assertion about $g_0$ once its underlying space is identified.

### An explicit choice of the two caps

For completeness the special caps can be supplied as follows. In geodesic polar radius $t$ take the profile $w$ with $w(0)=0$, $w'(0)=1$. On $[0,1]$ prescribe

$$
 w''(t)=-c\sin(2t)\zeta(t),\qquad
 c=\left(\int_0^1\sin(2t)\zeta(t)\,dt\right)^{-1},
$$

where $\zeta$ is smooth, one through $\pi/4$, nonincreasing, positive until $1$ and flat at zero value there. Such a cutoff is obtained by integrating a positive smooth bump on $(\pi/4,1)$ backwards and normalizing. On $(1,2)$ take $w''$ to be a positive smooth bump flat at the endpoints of integral $1/k$ for order $k$. Beyond $2$ put $w''=0$.

Then $0<c<2$ since the part of the integral up to $\pi/4$ is $1/2$. The derivative drops to zero at $1$, then rises to $1/k$. Near the pole and through $\pi/4$ the profile is $(1-c/2)t+(c/4)\sin(2t)$, odd with unit derivative at zero. The metric $dt^2+w(t)^2d\theta^2$ is smooth there. Its curvature $-w''/w$ decreases up to $\pi/4$ since $t/\sin(2t)$ increases (differentiate the numerator $\sin(2t)-2t\cos(2t)$ of that derivative). From $\pi/4$ to $1$ the positive numerator decreases and the denominator increases. The boundary circle at $1$ is geodesic with zero curvature and the open annulus out to $2$ has strictly negative curvature. This is a monotone cap with a negative extension as required in [1, Definition 3.1].

For covering-disk radius $R=\pi/10$ scale to $w_C(t)=Cw(t/C)$ with $C=R/(k w(2))$. Thus $kw_C(2C)=R$. In the pullback prescription choose $h$ increasing with positive derivative away from zero, equal to $r^k$ near zero and $2C+r-R$ near $R$. The endpoint pieces can be made arbitrarily short and joined by integrating a smooth positive derivative of the required total integral. At the outer boundary $kw_C(h(r))$ agrees with $r$ to all orders and $h'=1$ there. This gives exactly the required Euclidean matching and the prescribed squared chart when $k=2$.

## 3. Putting the quotient on the standard smooth plane

There is a radial-coordinate issue. In the usual symmetric product, squaring a complex normal parameter squares the radius as well. We want the **unsquared** radius in the smooth disk bundle used for estimates.

Use normal exponential coordinates of $G$ at $D$. Give the oriented normal bundle $N$ its metric complex line structure. In the quotient take as disk coordinate in $N^{\otimes 2}$

$$
 [\exp_p^G(r u)]\longleftrightarrow (p,r u^{\otimes 2}),\qquad |u|=1.
$$

Gluing this open disk bundle to the regular quotient at $r>0$ defines a smooth manifold $X$. The same construction for any smooth path of invariant metrics gives diffeomorphic pairs $(X,D)$. In detail, interpolate linearly to the product of round metrics. The anti-diagonal normal subspace is fixed, its varying inner products can be identified by smooth positive square roots, and by compactness there is a common smaller tubular radius. The indicated gluings, smooth in the parameter on their overlaps, give a compact smooth family over the interval. Compactness also follows from the underlying topological quotient times the interval. Lift the unit parameter field, using the product lift near the zero section in the identified bundles and a partition of unity away from it. Its flow identifies the pairs.

For the round product send an unordered pair of projective lines to the binary quadratic given by multiplying their linear forms, up to scale. This identifies the symmetric square with $\mathbb{CP}^2$ by factorization. Off the diagonal it is a diffeomorphism by simple roots. On the diagonal the image is the smooth conic of squares. In a smoothly varying round projective chart centered at $p$, opposite round exponential endpoints have coordinates $\pm\tan(c r)e^{i\theta}$ for a constant $c>0$, with $u=e^{i\theta}$. Thus the two root coefficients in this moving chart are $0$ and $-\tan^2(c r)e^{2i\theta}$. Reparameterize the radius on the punctured tube by a strictly increasing smooth diffeomorphism $\rho$ equal to $r$ near the outer edge and satisfying $\tan^2(c\rho(r))=k r$ near zero for some $k>0$. Such an interpolation follows by choosing a small inner interval and integrating a positive smooth derivative with the prescribed integral between endpoints. The resulting map extends smoothly with invertible differential at the zero section. The last coefficient gives an invertible normal derivative and the conic parameter gives the independent tangential derivative (at a double root at zero the linear coefficient varies by twice the root displacement up to sign). This proves $(X,D)\cong(\mathbb{CP}^2,\text{conic})$. We use $D$ also for its image.

### The polar expansion

Let $h$ be the metric induced on $D$, $\eta$ the connection form on the unit circle bundle of $N^{\otimes 2}$ from the normal connection, normalized to be $d\varphi$ on a fiber. In particular $\varphi=2\theta$ and $\eta$ pulls back to twice the upstairs connection form. In our tube

$$
 g_0=dr^2+h+\tfrac14 r^2\eta^2+E. \tag{4}
$$

There is no $dr$ part in $E$. In local coframes $dx^1,dx^2,r\eta$ the coefficients of $E$ are $r^2$ times smooth functions of $(x,r,\varphi)$ up to $r=0$ in polar variables. Indeed a horizontal variation upstairs gives a normal-geodesic Jacobi field with initial data $(w,0)$ by total geodesicity and normal parallel transport. A unit angular variation gives data $(0,iu)$. In a parallel frame they equal $w+O(r^2)$ and $r iu+O(r^3)$ respectively. Gauss' lemma gives radial orthogonality. Smooth Taylor division and invariance under $u\mapsto-u$ give the stated bounds with derivatives. In particular the error in the radial derivative of the slice metric, evaluated on vectors bounded in the scaled frame, is $O(r)$, including differentiation of the frame factors.

## 4. Smoothing and the cost in curvature

Choose a smooth nondecreasing $\chi$ equal to zero on $[0,1/3]$ and one on $[2/3,\infty)$. For example integrate the positive bump $\exp(-1/((t-1/3)(2/3-t)))$ between its endpoints, extended by zero, and normalize. Put

$$
 a(r)=\tfrac12(1+\chi(r/\epsilon)),\qquad
 g_\epsilon=a^2 dr^2+h+\tfrac14 r^2\eta^2+\chi(r/\epsilon)E. \tag{5}
$$

Use $g_0$ elsewhere. Near the zero section the fiber part is the Euclidean connection metric scaled by $1/4$. Indeed $dr^2+r^2(d\varphi+\alpha)^2=|dz+iz\alpha|^2$ for $z=r e^{i\varphi}$. This proves smoothness. Equation (4) gives uniform two-sided comparison with a fixed smooth background for all small $\epsilon$, as well as tube volume $O(\epsilon^2)$.

For clarity we also allow replacing $h$ in (5) by

$$
 b^2 h,\qquad b=1+\epsilon^2\psi(r/\epsilon), \tag{6}
$$

where $\psi$ is fixed, smooth, constant near zero and zero for $r/\epsilon\ge1/4$. The main choice is $\psi=0$. In the tube let $s=\int_0^r a(t)\,dt$, $f(s)=r/2$. Then

$$
 r/2\le s\le r,\quad f'=\frac1{2a}\in[1/2,1],\quad
 -\frac{f''}f=\frac{a_r}{r a^3}\ge0 . \tag{7}
$$

Here are details of the curvature bound. First omit the $E$ and $b$ corrections. In the coframe $ds,e^1,e^2,e^3=f\eta$ for an orthonormal base coframe, write $d\eta=F e^1\wedge e^2$, $q=f'/f$, $l=fF/2$. With index $0$ for $ds$ and convention $de^i=-\omega_{ij}\wedge e^j$, the following entries and skew symmetry determine the connection.

$$
 \omega_{30}=q e^3,\quad \omega_{10}=\omega_{20}=0,\quad
 \omega_{31}=l e^2,\quad\omega_{32}=-l e^1,\quad
 \omega_{12}=\bar\omega_{12}-l e^3.
$$

Here $\bar\omega$ is the base connection. In $d\omega+\omega\wedge\omega$ the only potentially unbounded coefficient is $(q'+q^2)e^0\wedge e^3$ in entry $30$, giving sectional curvature $-f''/f$ in the radial fiber plane. All other terms are bounded since $ql$, $dl$, $l$, and base data are bounded. Thus the curvature operator is a nonnegative multiple of a rank-one projection plus a bounded operator.

To restore the corrections on $\epsilon/3\le r\le 2\epsilon/3$, rescale the base coordinates about the point by $x=x_*+\epsilon y$, set $r=\epsilon t$, and divide the metric by $\epsilon^2$. In fixed-size charts there the model is uniformly elliptic with bounded derivatives through order two and the correction is $O(\epsilon^2)$ in $C^2$ by (4). The curvature operators in corresponding orthonormal frames therefore differ by $O(\epsilon^2)$ at this scale, hence $O(1)$ originally. The same argument works for (6) throughout the inner disk using scaled Cartesian fiber coordinates instead, since $a=1/2$ there and $\psi$ is constant near zero. Outside these regions use the bounded curvature upstairs or the smooth connection model. This proves a common sectional curvature lower bound, and the upper bound in (2) follows from $|\mathrm{Rm}|\le C(1+\epsilon^{-2}1_{\{r<\epsilon\}})$.

**Why this order cannot be improved for these boundary data.** The holonomy of $g_0$ around the fiber circle at $r=\epsilon$ tends, in orthonormal frames, to $\mathrm{diag}(1,1,-1,-1)$ up to conjugacy, uniformly in $p\in D$. Its lift upstairs is a half circle of length $O(\epsilon)$ with endpoints identified by $d\tau$. Smooth local frames give the limit. In a smooth filling equal to $g_0$ outside, the boundary connection has the same holonomy. The norm of its difference from identity is bounded by the integral of $|\mathrm{Rm}|$ on the filling fiber disk with induced area. To see this, extend an orthonormal frame by radial parallel transport from its center. In this gauge the radial connection vanishes, the angular connection starts at zero, and its radial derivative is the curvature on the two coordinate vectors. Integrate first in radius and then along the boundary, using orthogonality of parallel transport. The bound uses the area element since curvature is alternating in those vectors. Each disk therefore costs at least a fixed positive integral. Integrating over $D$ and using uniform metric comparison in bundle charts gives a common positive $L^1$ lower bound in the tube. Hölder's inequality and tube volume prove (2), including $p=\infty$.

There is also a topological reason the original tube prescription alone cannot be maintained. A four-metric locally a product of surfaces and flat factors on a dense open set has $\operatorname{tr}(\Omega\wedge\Omega)=0$ there, since each nonzero curvature block comes from a two-dimensional factor. Smoothness gives zero everywhere. The signature formula [3] rules this out on $\mathbb{CP}^2$, whose signature is one. This observation concerns only that local product class.

## 5. Proof of the uniform estimate

### 5.1. A bound that prevents angular averages from concentrating

Write $g=g_\epsilon$ and assume $\|u\|_g=1$, $\|(A_g-\lambda)u\|_g\le d\le1$. No condition on the mean is needed here. We prove for a small fixed upper radius and $0<\delta$ below it

$$
 \|1_{\{r<\delta\}}P_{g,m}u\|_g^2
 \le C (m+1)^3 \delta\log(1+1/\delta). \tag{8}
$$

Constants are independent of $\epsilon,d,\lambda$. Small volume alone would not suffice for this assertion.

Take a smooth multiplier $V=B_\delta(s)\partial_s$ supported in the tube. Make $B_\delta=s$ for $s\le\delta$, nondecreasing until constant at $s=2\delta$, of size at most $2\delta$, then cut it off on a fixed interval inside the tube with derivative bounded below by $-C\delta$. One can integrate a smooth cutoff of $s/\delta$ and then multiply by a fixed cutoff. The vector field is smooth at zero since $s\partial_s=r\partial_r$ there. For $H(x,v)=g(V,v)$,

$$
 X_g H=\tfrac12(\mathcal L_V g)(v,v)
 =B'_\delta\,ds(v)^2+\tfrac12 B_\delta\,(\partial_s g_s)(v_{\rm sl},v_{\rm sl})
$$

where $g_s$ is the slice metric and $v_{\rm sl}$ the slice component. In the main angular term the coefficient of $|f\eta(v)|^2$ is $B_\delta f'/f$, nonnegative everywhere and at least $1/2$ for $r<\delta$, by (7). All errors in $\partial_s g_s$ are bounded by $C r$ on unit vectors by (4), the cutoff bounds and (6). Thus

$$
 X_g H\ge c\,1_{\{r<\delta\}} |v_\perp|^2-C\delta,\qquad
 \|H\|_\infty\le2\delta, \tag{9}
$$

where $v_\perp$ is orthogonal projection onto the tangent plane of the disk fiber. Indeed $ds(v)^2+|f\eta(v)|^2$ is the model normal squared length. The slice perturbation in (4) changes the normal projection by $O(r^2)$ in the scaled frame, absorbed in the error on $r<\delta$.

By invariance and the product rule,

$$
 \left|\int X_g H\,|u|^2\,d\mu_g\right|
 =\left|2\operatorname{Re}\int H\bar u (X_g-i\lambda)u\,d\mu_g\right|
 \le 4\delta d .
$$

This holds on the generator domain by differentiating the unitary group in $L^2$ and the squared modulus in $L^1$. Consequently the integral of $(|v_\perp|^2+\delta)|u|^2$ over the tube $r<\delta$ is at most $C\delta$.

On a uniform $S^3$, the squared projection onto any two-plane is uniform on $[0,1]$ (use the ratio of one of two independent equal-rate exponentials to their sum). In an orthonormal angular basis of degrees through $m$ the sum of squared absolute values is constant by rotation invariance, equal to $N_m=\sum_{j=0}^m(j+1)^2\le(m+1)^3$. Weighted Cauchy–Schwarz on each coefficient therefore costs in total

$$
 N_m\int_0^1\frac{dt}{t+\delta}=N_m\log(1+1/\delta).
$$

Integrating over position gives (8).

### 5.2. A local compactness lemma, uniform at high temporal frequency

We give the proof to avoid any regularity assumptions on the quasimodes. On a fixed smooth region take a compactly supported smooth position cutoff $\zeta$ and allow smooth metrics converging in $C^\infty$ there to a smooth metric. Work on a slightly larger relatively compact region. For some $a_*>0$, all geodesic pieces of length at most $2a_*$ from the support stay inside, in normal neighborhoods where short exponential coordinates are one-to-one and nonsingular. This holds uniformly by the inverse function theorem near the zero section, compactness and smooth dependence of geodesics. Only the short exponential charts matter, irrespective of distances through the rest of the manifold.

Take real $\rho\in C_c^\infty((-a_*,a_*))$ of integral one, nonnegative. For each metric and real $\lambda$ put

$$
 L_{\lambda}=\zeta P_{g,m}\int\rho(t)e^{-i\lambda t}U_g(t)\,dt .
$$

Its input can be restricted to the larger region. We use two properties.

1. For a fixed metric and fixed $\lambda$, $L_{\lambda}$ is compact. As the local metric and a bounded frequency converge, these operators converge in norm in local unitary identifications.
2. If $|\lambda|\to\infty$ along such a convergent family, $\|L_\lambda\|\to0$.

To prove the first, use local orthonormal frames and smooth spherical harmonics in them, splitting patches by smooth cutoffs as necessary. For output at $x$, an angular coefficient integrates input at $\phi_g^t(x,v)$ against a smooth angular weight and the displayed time weight. For the product $L_\lambda L_\lambda^*$ the unitary group law reduces the kernel to that of

$$
 \zeta P_{g,m}\int (\rho*\check\rho)(t)e^{-i\lambda t}U_g(t)\,dt\ P_{g,m}\bar\zeta ,
 \qquad \check\rho(t)=\rho(-t).
$$

It acts between finite vectors of angular coefficients over the base. Changing $(t,v)$ to $y=\exp_x(tv)$ separately for each sign gives a sum of kernels

$$
 e^{\pm i\lambda R(x,y)}R(x,y)^{-3} C_\pm(x,y), \tag{10}
$$

where $R$ is the short geodesic length. The matrices are uniformly bounded, smooth off the diagonal, and converge smoothly there with the metrics. Indeed the Jacobian in polar coordinates is $|t|^3$ times a smooth positive factor and the final direction is parallel transport of the initial direction. The time cutoff vanishes before the edge of the chart. Normalizing the common volume by a constant does not affect the operator norms. The same description holds for $L_\lambda L_\lambda^*$ upon identifying the angular coefficient spaces by smooth local frames and square roots of density ratios.

Discarding $R<2\kappa$ with a smooth cutoff costs $O(\kappa)$ in operator norm by integration in either variable and the Schur bound. After truncation the kernel is Hilbert–Schmidt. This proves compactness of $L_\lambda L_\lambda^*$, hence of $L_\lambda$. For norm convergence of $L_\lambda$ itself we give the additional argument. The products $L_j L_j^*$ converge in norm by (10) for convergent frequencies and local metrics. Also $L_j^*$ converge strongly, first on smooth compactly supported tests by short flow convergence and then by density. Here the identifications of the full phase spaces can be taken by positive isometries of the fibers and volume density factors, and the adjoint uses the reverse flow. With a finite-rank projection $F$ capturing the compact limit product to any desired accuracy,

$$
 \|(1-F)L_j\|^2=\|(1-F)L_j L_j^*(1-F)\|
$$

is uniformly small for large $j$, while $F L_j$ converge in norm by strong convergence of the adjoints. This proves the first property.

For the second property, take one smoothly truncated term $K_j$ of (10) with $\kappa$ fixed. In $K_j K_j^*$ the phase up to sign is
$R_j(x,y)-R_j(z,y)$. For fixed distinct $x,z$, its limiting $y$ gradient can vanish on the joint support only if the two incoming unit directions at $y$ coincide, by first variation. Then the points lie on one short geodesic. Choose $a_*$ small enough that the joining segment of $x,z$ in this case is unique among segments of length $\le4a_*$. The critical set is thus contained in a curve, of volume zero. Remove a neighborhood of arbitrarily small volume of that curve on the compact joint support. A smooth cutoff on the remainder allows integration by parts with the phase gradient, uniformly for large $j$ since phase and amplitude converge smoothly there. The removed integral is bounded by a constant depending on $\kappa$ times its volume. Thus the product kernel tends to zero off the diagonal. Uniform boundedness for fixed $\kappa$ gives convergence to zero in Hilbert–Schmidt norm by dominated convergence. Hence $\|K_j\|\to0$. Sum the finitely many terms, then let $\kappa\downarrow0$. This proves the second property.

Finally for a unit quasimode the spectral theorem gives

$$
 \|U_g(t)u-e^{i\lambda t}u\|_g\le |t|d,\qquad
 \|\zeta P_{g,m}u-L_\lambda u\|_g\le a_*\|\zeta\|_\infty d. \tag{11}
$$

### 5.3. Passing to the limit

Suppose (1) fails for some $m$. Take $\epsilon_j\to0$, $d_j\to0$ with normalized mean-zero quasimodes $u_j$ at frequencies $\lambda_j$ and projected norms bounded away from zero. Use the common Hilbert space of the regular quotient with $g_0$. For each $j$ identify velocities by the positive linear isometry between the two inner products at a point and multiply functions by the square root of the normalized volume density ratio, so the identification is unitary. The zero section of the tube has measure zero. The identified constants converge to $1$ in $L^2$ by uniform comparison and agreement off the shrinking tubes.

For each fixed $t$, the identified $U_{g_{\epsilon_j}}(t)$ converge strongly to $U_{g_0}(t)$. In fact almost every limiting orbit segment avoids $D$ and has positive minimum distance from it. For sufficiently large $j$ the entire segment then agrees, and the density factors at the endpoints cancel. Apply dominated convergence on bounded tests and then density. The same holds at $-t$.

If the frequencies are bounded, pass to $\lambda_j\to\lambda$ and $u_j\rightharpoonup u$. By (11) and strong convergence at $-t$, $U_{g_0}(t)u=e^{i\lambda t}u$ for every $t$. The limit has mean zero. Mixing forces $u=0$ by its autocorrelation. On every compact region away from $D$, use the first property in Section 5.2, weak convergence to zero and (11) to obtain $\|\zeta P_{g_{\epsilon_j},m}u_j\|\to0$. Here the local metric is eventually fixed and the constant normalization factors tend to one. If instead $|\lambda_j|\to\infty$, the second property and (11) give the same conclusion without using a weak limit. These two subsequence alternatives suffice.

Taking a cutoff equal to one outside $r<\delta$, we conclude by (8), first sending $j\to\infty$ then $\delta\to0$. This contradicts the projected lower bound. The proof works unchanged for (6).

## 6. Smooth perturbations, analytic metrics and spectral interpretation

For any fixed smooth metric $g$ on a closed four-manifold,

$$
 g_j\longrightarrow g\text{ in } C^\infty,\quad d_j\to0
 \quad\Longrightarrow\quad
 \limsup_j D_m(g_j,d_j)\le D_m(g,0). \tag{12}
$$

Use the preceding argument with a finite cover of the **whole** manifold. Strong group convergence follows from smooth flow dependence. For bounded convergent frequencies the weak limit is a mean-zero eigenfunction of norm at most one, possibly zero. By Section 5.2 and (11) the local projected functions converge strongly to the corresponding projections of that limit. Indeed the limiting time average acts as identity on the eigenfunction. For unbounded frequencies along a subsequence the local projections tend to zero. Choosing near maximizers proves (12).

Given $m$ and $\alpha>0$, (1) and (12) give a nonempty $C^\infty$-open set of metrics and $d_*>0$ with $D_m(g,d_*)<\alpha$ throughout. Otherwise a sequence converging to a metric with $D_m(g,0)<\alpha$ and $d_j\downarrow0$ would contradict (12). Such an open set contains analytic metrics. To see density, embed the complex projective plane by the real analytic map $[z]\mapsto zz^*/|z|^2$ into the real space of Hermitian matrices. Extend the metric as a smooth ambient tensor by a tubular projection and cutoff, then convolve its compactly supported coefficients with Euclidean Gaussians of shrinking variance. Restriction gives real analytic tensors converging smoothly and eventually positive definite. In particular, for each small $\epsilon$ choose an analytic approximation to $g_\epsilon$ close enough for the common comparison, curvature lower bound (relaxed by one), and for all $m\le\lfloor1/\epsilon\rfloor$ to have

$$
 D_m(\widehat g_\epsilon,0)\le D_m(g_\epsilon,0)+\epsilon.
$$

For the **joint** limit with $d>0$, also require the approximations to approach $g_0$ smoothly on every compact subset of the regular region and preserve (9) up to changing constants. This is possible by taking the $C^k$ errors against $g_\epsilon$ smaller than $\epsilon$ for $k\le\lfloor1/\epsilon\rfloor$ and as much smaller in $C^1$ as needed for the following argument.

For precision, one only needs (9) at radii $\delta=2^{-n}$ with $\epsilon\le\delta$ below the fixed upper radius. This is a finite list for each $\epsilon$. For each such $\delta$, the multiplier $V$ is fixed and smooth. The quantities $g(V,v)$, $(\mathcal L_Vg)(v,v)$ and the squared norm of the disk-plane projection on the unit bundle vary uniformly continuously under small $C^1$ metric changes on this compact region, using the fiber isometries above. Require errors below $\delta$ for that finite list. Estimate (8) follows at those radii with uniform constants. Strong convergence at fixed times on the regular region now uses ordinary smooth flow dependence along each compact segment avoiding $D$, followed by dominated convergence on bounded continuous tests. Volume ratios converge there and stay uniformly bounded. Section 5.2 allows the varying local metrics. Each fixed dyadic radius is available eventually, proving the same joint limit. These analytic approximants need not agree exactly with $g_0$ outside any tube.

A useful spectral reading of (1) follows by taking adjoints. Let $E_g^0(I)$ be the spectral projection of $A_g$ onto $I$ on the mean-zero space, extended by zero on constants. Then

$$
 \sup_{\lambda\in\mathbb R}\| E_g^0([\lambda-d,\lambda+d])P_{g,m}\|
 \le D_m(g,d). \tag{13}
$$

Indeed every unit vector in the range of the spectral projection is an allowed test. Thus one controls entire shrinking intervals uniformly in their centers, including any atoms therein. One can replace $P_{g,m}$ in the limit on the left by $(1+\Delta_{\rm vert})^{-s/2}$ for every $s>0$, with $\Delta_{\rm vert}$ the nonnegative fiber Laplacian, since the angular tail has norm at most $(1+(m+1)(m+3))^{-s/2}$. Without any angular restriction the supremum on the left is one for every $d>0$ by the spectral theorem.

**Proof of Corollary 2.** Write $\sigma(I)=\langle E_g^0(I)F,H\rangle$ with the inner product linear in the first slot. Orthogonality and Cauchy–Schwarz on finite partitions give

$$
 |\sigma|(I)\le\|E_g^0(I)F\|\,\|E_g^0(I)H\|.
$$

In particular $|\sigma|(\mathbb R)\le1$, and (13) bounds the variation on any interval of radius $d$ by $D_m(g,d)$. The correlation is the Fourier transform of this measure up to the sign convention. Expanding the squared modulus as a double integral in frequencies $\xi,\xi'$, the time-averaged exponential has modulus at most one and at most $2/(Td)$ when $|\xi-\xi'|>d$. Integrating the near-diagonal strip first in $\xi'$ and then bounding the remainder gives

$$
 \frac1T\int_0^T |\langle U_g(t)F,H\rangle|^2\,dt
 \le D_m(g,d)+\frac{2}{Td}.
$$

Take $d=T^{-1/2}$ and apply (1). This derives a statement about arbitrarily long observations even though comparison of the smoothed and singular orbits in Section 5.3 was only at fixed times.

## 7. A smooth nonergodic variant

In (6) take $\psi\ge0$ equal to one on $[0,1/8]$ and zero on $[1/4,\infty)$. Inside $0<r<\epsilon/3$ write $\eta=d\varphi+\alpha$ and use canonical momenta $(p_s,p_x,J)$ with $J=p_\varphi$. Twice the geodesic Hamiltonian is

$$
 2\mathcal H=p_s^2+J^2/f^2+L/b^2,\qquad
 L=|p_x-J\alpha|_{h^{-1}}^2. \tag{14}
$$

The expression for $L$ is intrinsic since it is the squared horizontal cometric norm with respect to $h$. Both $J$ and $L$ Poisson commute with $\mathcal H$ in this region. In fact $L$ is independent of $s,p_s,\varphi$ and commutes with $J$.

On the unit shell the open set $0<r<\epsilon/3,\ J\ne0,\ L>1$ is nonempty. Take $r<\epsilon/8$, $p_s=0$ and $0<|J|/f<\sqrt{1-b^{-2}}$, and set the horizontal norm to meet (14). A trajectory there cannot reach the axis since $f\ge|J|$, nor the region $b=1$ since $L>1$. Hence this set is invariant in both time directions and has strictly intermediate measure. In fact its fiber fraction at radius $r$ in the inner region is exactly $1-b^{-2}$, by the uniform law in Section 5.1 applied to $p_s^2+J^2/f^2$ and ignoring the null slice $J=0$. Thus its total probability is comparable to $\epsilon^4$, since the base tube has volume comparable to $\epsilon^2$ and the fraction is comparable to $\epsilon^2$ on $0<r<\epsilon/8$ and at most $O(\epsilon^2)$ throughout. This proves nonergodicity for the variant, even though all the angular estimates hold. For the main choice $b=1$ this particular trapping mechanism is absent.

## Appendix A. Checking the dynamical input for the four-coordinate chain

This appendix supplies a version of the argument of [1, Section 5] for the chains needed here. It uses the cap construction of [1] and the rank criterion of [2]. There is a reason to give the details. In the remark after [1, Definition 3.1] and in Lemma 5.5(2), confinement for an infinite time interval requires care if the interval is a half-line. In a cap $dt^2+w(t)^2d\theta^2$ of [1, Appendix B], $w$ increases with derivative zero at the geodesic circle $t_0$ and positive elsewhere. A unit geodesic in the outer skirt with angular momentum $w(t_0)$ and negative radial speed satisfies

$$
 \dot t=-\sqrt{1-w(t_0)^2/w(t)^2}.
$$

It can approach $t_0$ asymptotically, since $w(t)-w(t_0)=O((t-t_0)^2)$. Hence a one-sided visit need not be a two-sided trapped orbit. Our proof uses only **one** finite endpoint of a visit.

### A.1. Inputs and local structure

Use the chain of Section 2 or any consecutive subchain, retaining exactly the generators whose order-two edges remain. An edge is a consecutive coordinate pair and its open tube is the union over the four disk centers. Order-two edges form a matching. Singly covered caps are ordinary extended caps, and doubly covered ones descend in the squared coordinates. The following facts also follow directly by inspecting the coordinates.

* Around a tube, enlarged slightly (say to radius $\pi/9$), adjacent tubes are absent. Locally the metric splits off the pair as a surface with the cap and a flat outer collar. Other simultaneously active pairs are disjoint and give separate factors. The local branch charts are products on these disjoint pairs. Deck changes are coordinate reflections in flat charts and isometries of the corresponding cap factors. In a neighborhood where an edge is active, reflections from adjacent generators move its disk to a different disk. One can take a chart with the whole cap factor there, by using the slightly larger disk and small neighborhoods on the remaining coordinates, including whole other cap factors when needed. This is the nearly nonpositive curvature hypothesis of [2], as in [1, Lemma 4.11].
* Deleting an edge $e$ means dropping its tube replacement and its generator, if present. One obtains the metric product of the two shorter chains. Off the open tube the natural projection to the original quotient is a covering there, with the two metrics agreeing to all orders after pullback, including on the tube boundary. Indeed the only additional generator acts freely there and the deleted correction is flat to all orders at its support boundary. Thus complete geodesics avoiding the open tube lift to the product and conversely project from avoiding geodesics, by the geodesic equation. The tube in the product is the full inverse image of the tube downstairs. The same coordinates show that both the tube and its complement are saturated under all deck identifications.

We recall precisely the rank tools from [2, Section 5, in particular Fundamental Lemma 5.12, Definition 5.15, Theorem 5.17 and Lemma 5.19], also summarized in [1, Section 3]. Rank counts Jacobi fields for which the modified quadratic function along the field is constant. This function is nondecreasing and local in the regular product neighborhoods, additive over the factors with nondecreasing summands. On nonpositively curved factors the summand is $\langle Y,Y'\rangle$. Its derivative there is $|Y'|^2-\langle R(Y,\dot c)\dot c,Y\rangle$. Thus constancy gives parallelism on a flat factor, and on a negative surface segment with nonzero speed it gives a constant multiple of velocity. Rank one is open and invariant. For closed nearly nonpositively curved manifolds of dimension at least two a connected full-measure rank-one set gives Bernoulli flow and the strong ball avoidance property on that set. We use the original constancy criterion throughout.

### A.2. Rank from visits

Suppose a complete unit geodesic of a chain of length at least three meets every open tube type. Each component of a visit to an edge has at least one finite endpoint, since a visit occupying the whole line precludes the adjacent edge. At a finite endpoint the pair has nonzero speed and crosses a region of strictly negative curvature in the outer skirt on the inside. A rank field (a Jacobi field counted in the preceding definition) therefore equals a constant times velocity **in this pair** in the skirt. By uniqueness of the surface Jacobi equation and local product continuation this holds throughout the visit, including through a cap center in its smooth chart and up to any finite endpoint. Denote the scalar for that visit by $c_I$. On an interval with a free coordinate, namely no active incident edge, both its field component and velocity component are constant in a flat lift. Changes of sign act simultaneously on the two. These statements apply on open free intervals and extend to their endpoints. At an isolated tangency to a tube boundary use continuity. More explicitly, tangencies are locally isolated for a nonzero pair speed by strict convexity of the outer circle in the flat boundary jet. With zero pair speed a pair on that boundary is locally constant by the product equation. In that case the same flat-factor calculation applies along the boundary, where the curvature in the pair vanishes.

Visits using any fixed coordinate are locally finite in time. A change across distinct incident edges costs a positive amount of free-coordinate travel, since the center sets in that coordinate are separated even modulo the reflections. For repetitions of one edge, in the enlarged tube the pair after exit moves along a straight line in the flat collar and cannot reenter the same disk before leaving the enlargement. The annular width is positive and pair speed at most one. This also precludes accumulation at finite endpoints.

For two consecutive visits using a coordinate, their constants agree if the velocity in that free coordinate between them is nonzero. If the two edges differ, this is automatic by separation. For repetitions of the same edge with zero intervening speed in that coordinate, consider the other coordinate of the pair. If it has no intervening visit, its speed must be nonzero at exit and stays so across the gap. Otherwise chain through all intervening visits using this other coordinate. Each successive gap is strictly shorter in the sense that it contains fewer **complete intervening visits of any type** (the intermediate visits using the other coordinate lie entirely inside the original gap). Induction proves equality in this case too. Equivalently one may induct on the number of visit endpoints strictly in the gap, finite by local finiteness.

As the chain is connected and every edge is visited, there is one scalar for all visits. Each coordinate occurs in some visit and parallelism on free intervals propagates the same relation everywhere else, including on unbounded free intervals. The entire field is that scalar times velocity, so the rank is one. For a chain of length two, hitting a tube likewise gives rank one unless the geodesic stays in it for all real time. In the two-sided case the only possibility is the geodesic circle of the cap. Indeed the conserved angular momentum gives the radial speed squared $1-J^2/w(t)^2$ at unit speed. Strict increase allows only a single turning radius, with escape to the outer boundary in at least one direction unless the solution is the stationary-radius circle. For zero momentum continue the meridian through the center. The exceptional circle directions are closed smooth sets of codimension two in the unit bundle.

### A.3. Full measure and connectedness

We include the avoidance argument because full measure alone would not justify the rank criterion. A relatively closed set is called nonseparating in an open region if it has empty interior there and its removal leaves every connected open subset connected. We use [2, Section 3] in the form of [1, Definitions 3.7–3.9 and Fact 3.10]. Nonseparation is local, is preserved by finite unions, and holds for a relatively closed set if it holds in each fiber of a product chart over the parameter space. The ball avoidance property on an open region means that for every nonempty open target in the ambient flow manifold, the set of orbits avoiding it for all real times is nonseparating in that region. The strong property gives the same conclusion for products with flows having the ball avoidance property on their respective regions, provided the partner region is not contained in a single nonperiodic orbit. It implies ordinary ball avoidance by using a periodic circle as partner (or a single fixed point). It extends from an invariant open region to a larger open region if the added set is relatively closed and nonseparating there. For the latter observation, in the product first remove the added set, then the avoiding set, and use density when restoring points outside the avoiding set.

Here is an auxiliary open set $W$ on each chain, specified on the torus before quotienting. Work away from *all* tube center loci, and use the covering coordinates for velocities. Call a vertex active when an incident open tube contains the base point. Impose the following three requirements.

1. Every inactive vertex has nonzero coordinate velocity.
2. Every pair belonging to an edge has nonzero pair velocity.
3. For an edge with both vertices inactive, the pair velocity has a slope for which every straight line of that slope on the flat pair torus enters its disk union.

These conditions descend since all the disk sets are invariant under the coordinate reflections. The excluded slopes in item 3 are finite. Irrational slopes give dense lines, while for a primitive integer direction $(p,q)$ parallel translates of a lifted closed line are spaced $2\pi/\sqrt{p^2+q^2}$, so for sufficiently large length every such line hits even one fixed disk modulo periods. The conditions give an open conic set of full measure on nonzero vectors and on any positive speed shell. For a singleton chain take all nonzero vectors.

For length at least two $W$ is connected on each speed shell. To see this, use unnormalized vectors first. Generic coordinate lists with all entries nonzero and no exceptional slopes on any pair work over every point away from the centers. That base is path connected since only finitely many codimension-two subtori were removed. Two such lists can be connected by changing one coordinate at a time through intermediate generic lists. Choose a bridging list so that every intermediate list obtained in changing the first list successively into the bridge and the bridge into the second is generic. Only finitely many proper linear exclusions on the bridge are needed. For each change, move the base into a tube on an incident edge and vary the chosen coordinate there. Its partner remains nonzero and all slope tests involving the changed coordinate are waived. Move between successive tubes with generic lists. The resulting connected subset is dense in $W$ since generic lists are dense. Now project to the quotient and normalize radially.

We induct on length at least two, proving Bernoulli flow and strong ball avoidance on $W$ for each speed. At length two, avoidance of the sole type is impossible in $W$ by the flat-line condition. The only additional exception in A.2 is nonseparating and null. In general let $Z_e$ denote the closed set of vectors avoiding type $e$ for all times. We show $Z_e$ null and nonseparating **in $W$** for length at least three.

At an avoiding vector of $W$, delete $e$ and lift as in A.1. Membership in the shorter auxiliary sets holds because the removed edge was inactive as a tube, so the active vertices are unchanged and all retained tests still hold. Both speeds are positive by items 1 and 2. These open conditions persist in a neighborhood upstairs. On each fixed pair of positive speed shells the lifted avoidance concerns exactly the product flow with target the inverse image tube over all directions. If one factor is a circle, work separately on each velocity sign, a periodic flow with ordinary ball avoidance. There is at least one nonsingleton factor. On each such product the flow is ergodic by mixing of the nonsingleton factor and ergodicity of its partner. The target is open and nonempty in each component. Hence its avoiding set is null. By induction the product has ordinary ball avoidance on the product of the auxiliary regions, by strong avoidance of the nonsingleton factor. This proves nonseparation there as well.

Vary both speeds in the full nonzero tangent space, using radial identifications on the product factors. Fubini in smooth coordinates gives nullity, and the fiber property for nonseparation gives the topological conclusion. This is local at each avoiding vector, so it descends by the local covering charts. The full-speed-space conclusion restricts to a fixed total speed since both $W$ and avoidance are conic, by taking products with a radial interval (a disconnection on the shell would persist on this product).

Removing these finitely many exceptional sets from $W$ gives a connected full-measure set of rank-one vectors by A.2. The full rank-one set $R$ is then connected since it contains this dense connected set. Apply [2, Theorem 5.17]. To pass strong ball avoidance from $R$ to $W$, observe that $W\setminus R$ is relatively closed in $W$ and contained in the nonseparating exceptions, hence itself nonseparating by density. It is nonseparating in $R\cup W$ by locality. Extend to that union and restrict to $W$. Constant time rescaling gives the same conclusion at each positive speed (rescale the partner flow inversely in the product test). This completes the induction. In particular the mixing input in Section 2 does not require a two-sided conclusion from a one-sided cap visit.

## References

1. [A smooth Riemannian metric on an arbitrary product of spheres with Bernoulli geodesic flow](https://arxiv.org/abs/2610.30464v1), 2026 preprint. See especially Sections 2–5 and Appendix B.
2. [Ergodic geodesic flows on product manifolds with low dimensional factors](https://doi.org/10.1515/crll.1994.450.1), *Journal für die reine und angewandte Mathematik* **450** (1994), Sections 3 and 5.
3. [The signature theorem](https://hirzebruch.mpim-bonn.mpg.de/id/eprint/84/1/signature%20theorem.pdf), Section 2, for the dimension-four identity $\langle p_1,[M]\rangle=3\,\mathrm{sign}(M)$. The local curvature observation uses the Chern–Weil representative $-\operatorname{tr}(\Omega\wedge\Omega)/(8\pi^2)$.
