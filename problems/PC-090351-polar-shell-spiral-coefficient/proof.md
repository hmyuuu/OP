# The unrestricted spiral coefficient on a screened polar shell

## Result and scope

For [PC-90351, proposal 3242](https://github.com/OpenRSI-Foundation/physics-commons/issues/3242), the answer is **yes**. For every fixed $`\lambda>0`$, both minima have expansion

```math
 2\pi(\log(2/\epsilon)+\gamma)
 +\epsilon\min_{0\le s\le1}(\lambda B s^2-A s)+o(\epsilon).
 \tag{1}
```

Here $\theta$ is colatitude and $\phi$ is longitude relative to a chosen axis. The constants in (1) are defined in §2. A polar $H^1$ map $P$ into the unit sphere is defined on $`1-h/2<|x|<1+h/2`$, $h=\lambda\epsilon^3$. Its energy is

```math
 F(P)=\frac1{2h}\int_{\Omega_h}|\nabla P|^2+
 \frac{\mathcal D(\mathbf1_{\Omega_h}P)}{2h\epsilon^2},
 \qquad
 \mathcal D(W)=\langle-\mathrm{div}W,(1-\Delta)^{-1}(-\mathrm{div}W)\rangle_{\mathbb R^3}.
```

The minima $m,m_{\rm ax}$ use all such fields and those equivariant for rotations about a fixed axis, respectively. No trace, degree, sign or thickness ansatz is imposed on $m$. The proof uses actual surface minimizers, so it gives the corresponding lower bound for every volume competitor. It does not imply exact symmetry at positive $\epsilon$.

The normalization, thin-shell estimate, scalar profile and axial trials follow [Zhang and Cui, pinned research note, §§2–6](https://github.com/DelicateNorman/screened-polar-shell/blob/4842aec0ffeeff89dc0e935c03646c10dfb75f4c/proof.md). The new issue is the unrestricted lower bound. We prove it without their §7 latitude-mean hypothesis. The two centers are initially independent. A rigidity identity identifies their blow-ups. A second variation estimate with **free boundary** then allows matching to the exterior at a fixed large multiple of $\epsilon$, with the linear boundary terms cancelling. This gives control strong enough to identify a single phase, even across annuli of diverging conformal length.

For context, [Ignat and Jerrard, Problem 3, Theorem 11.1 and §12](https://arxiv.org/abs/1910.02921) give the order-one framework with a variational core constant. [Ignat and Nguyen, Theorem 1.3](https://arxiv.org/abs/2111.07669) prove local minimality for prescribed disk data. Their [Euclidean-target global theorem](https://arxiv.org/abs/2609.35398) concerns a different potential and target. Below we give the arguments needed here, including localization and identification of the core, using standard analysis facts such as the trace, coarea, compactness and elliptic estimates. The rigidity argument is inspired by [Mironescu, C. R. Acad. Sci. Paris 323 (1996), 593–598](https://www.persee.fr/doc/cras_0764-4442_1996_num_323_6_25372), for the planar Ginzburg–Landau equation.

## 1. Reduction and notation

Write $\nu(x)=x$ on the unit sphere, $p=v+c\nu$, $v\perp\nu$, $q=\mathrm{div}_S v$, $D$ for the tangent connection and $\bar D$ for ambient differentiation along the sphere. Set

```math
 Q(q)=\tfrac12\iint q(x)Y(|x-y|)q(y)\,dS_xdS_y,\qquad
 Y(d)=e^{-d}/(4\pi d),
```

```math
 G(p)=\tfrac12\int (|\bar Dp|^2+\epsilon^{-2}c^2)\,dS+\lambda\epsilon Q(q).
```

The layer energy $2Q$ equals $`\|q\,dS\|_{H^{-1}(\mathbb R^3)}^2`$ by the screened Green kernel, first for smooth densities and then by continuity. In particular

```math
 Q(\mathrm{div}_S w)^{1/2}\le C\|w\|_{H^{1/2}(S^2)}
```

by trace duality. Also $Q$ is continuous on $L^2$ by the row integral bound, and on $L^{3/2}$ since $Y$ has bounded $L^{3/2}$ norm in either variable, giving $L^{3/2}\to L^3$ by interpolation. The norm interpretation extends to $L^{3/2}$ by approximation. All minima exist by weak lower semicontinuity, strong $L^2$ compactness for the constraint, and closedness of equivariance.

Use $L=1+|\log\epsilon|$ and allow constants to depend on fixed $\lambda$. The surface minima $g,g_{\rm ax}$ are $O(L)$ by using $e_\phi$ rounded to the normal inside caps of radius $\epsilon$ by a linearly varying tilt. We recall the reduction, to specify its precision. For the ray-constant extension with tangential and normal parts $V,C_n$ and with norms on the sphere,

```math
\begin{aligned}
 \mathcal D(V)&=2h^2 Q(q)+O(h^3\|q\|_2^2),\\
 \mathcal D(C_n)&=h\|c\|_2^2+O(h^3\|c\|_2^2+h^2\|c\|_{H^{1/2}}^2),\\
 |\mathcal D(V+C_n)-\mathcal D(V)-\mathcal D(C_n)|
 &\le C h^2\|c\|_2\|q\|_2 .
\end{aligned}
```

Indeed the divergence of $V$ is $q/r$ with no face charge. For shell radii $r,s$ and $d=|x-y|$, write $`D_*^2=(r-s)^2+rsd^2`$. The absolute row and column integrals of $`rsY(D_*)-Y(d)`$ are $O(h)$ by using $C/d$ for $d\le h$ and $C(hd+h^2/d)/d^2$ otherwise with measure $`2\pi d\,dd`$. For the mixed term transfer the divergence of $C_n$ to the potential. The absolute radial derivative kernel is bounded by $C(|r-s|+d^2)/((r-s)^2+d^2)^{3/2}$ with uniformly bounded row and column integrals. Both statements now follow by the Schur bound. Finally Fourier transformation gives

```math
 \|W\|_2^2-\mathcal D(W)=\|W\|_{H^{-1}}^2+\|\mathrm{curl}W\|_{H^{-1}}^2.
```

There is no curl from the normal jumps of $C_n$. The volume curl is $r^{-1}\nabla_S c\times\nu$, so each norm on the right is at most $`C h\|c\|_{H^{1/2}}`$ by uniform traces on scaled spheres. The volume squared norm is $`(h+h^3/12)\|c\|_2^2`$.

If either energy of a ray-constant field is $O(L)$, then $`\|q\|_2+\|c\|_{H^1}=O(\sqrt L)`$ by exchange, and $`\|c\|_2=O(\epsilon\sqrt L)`$ by the estimates just proved or the surface penalization. Interpolation gives $`\|c\|_{H^{1/2}}^2=O(\epsilon L)`$. Hence the energies differ by $O(\epsilon^2 L)$, since angular exchange integrates exactly. This gives the volume upper bounds. For a volume minimizer take a slice with angular exchange at most its average, inheriting equivariance when required by a countable dense subgroup and continuity of rotations. For its extension $W$, integration on rays gives $`\|P-W\|_2\le C h^{3/2}\sqrt L`$. Since $\mathcal D^{1/2}$ is a seminorm dominated by the volume norm and $\mathcal D(P)^{1/2}=O(\epsilon\sqrt{hL})$ with zero extension understood, the normalized charge cost changes by $O((h/\epsilon+h^2/\epsilon^2)L)$. Dropping radial exchange proves

```math
 |m-g|+|m_{\rm ax}-g_{\rm ax}|=O(\epsilon^2 L).
 \tag{2}
```

An integration by parts on the sphere gives

```math
 G=E+2\int c q\,dS+\lambda\epsilon Q(q),\qquad
 E=2\pi+\tfrac12\int (|Dv|^2+|dc|^2+(1+\epsilon^{-2})c^2)\,dS .
 \tag{3}
```

Indeed $\bar Dp$ has tangent and normal parts $`Dv+c\,{\rm Id}`$ and $dc-v^\flat$. The middle term of (3) is $O(\epsilon L)$ at energy $O(L)$.

## 2. The reference core and the upper bound

Use the scalar minimum

```math
 \gamma=\min_{0\le f\le\pi/2}
 \int_0^\infty \left(r f_r^2+
 \frac{\sin^2 f-\mathbf1_{r>1}}r+r\cos^2 f\right)dr .
```

Profiles are locally absolutely continuous. The integrand is nonnegative and a linear rise followed by a constant gives finite cost. Local compactness and exhaustion give existence. In $t=\log r$ the derivative is square integrable and deviations from $0,\pi/2$ are square integrable at the respective ends, giving these limits. Folding real angles into the interval gives the unconstrained equation for a minimizer $f$,

```math
 f_{tt}=(1-r^2)\sin f\cos f .
 \tag{4}
```

Interior strict inequalities follow by ODE uniqueness. The derivative $f_t$ increases up to $r=1$ and decreases thereafter, with limits zero, so it is positive. Uniqueness follows by convexity in $y=\sin^2 f$. The derivative cost is $`r(y_r^2/y+y_r^2/(1-y))/4`$, the other terms affine. Equality for an average forces equal logarithmic derivatives of both $y$ and $1-y$, hence identical profiles.

Write $S=\sin f$, $C_0=\cos f$. At zero $f=k r+O(r^3)$ with $`k>0`$, also after $t$ differentiation. Indeed on a negative half-line $a^2 f\le f_{tt}\le f$ for any fixed $`1/3<a<1`$, giving $a f\le f_t\le f$ by multiplication by $f_t$. Thus $f=O(r^a)$ and $f/r$ is nonincreasing. Integrate $`(\partial_t+1)(f_t-f)=O(r^{3a}+r^{2+a})`$ from $-\infty$ to obtain a finite positive limit for $f/r$, then repeat with $a=1$ in the error. At infinity $u=\pi/2-f$ satisfies $`u_{rr}+u_r/r\ge u/2`$, so comparison with a multiple of $e^{-r/2}$ and integration of (4) give exponential decay of $u,f_r$ and, by the equation, their needed derivatives. The map

```math
 M(y)=(S(r)e_r,C_0(r)),\qquad r=|y|,\quad e_r=(\cos\phi,\sin\phi),
```

is a smooth critical point of $`\mathcal E=\frac12\int_{\mathbb R^2}(|\nabla M|^2+M_3^2)`$ under compact variations. This follows from (4) off zero, bounded first derivatives at zero and elliptic regularity. We use the functional on bounded sets when its total is infinite.

Define

```math
 I=\int_0^\infty C_0(r)(r S_r+S)\,dr,\qquad A=8\pi I,\qquad B=Q(\cot\theta).
```

These are finite and positive, using $\cot\theta\in L^{3/2}$ and the norm interpretation of $Q$. On each hemisphere use scaled stereographic radius $r=2\tan(\vartheta/2)/\epsilon$ from its pole, where $\vartheta$ is angular distance to that pole. The metric is $\epsilon^2 K^2(dr^2+r^2d\phi^2)$ with $K=(1+\epsilon^2r^2/4)^{-1}$. Use

```math
 v=S(r)(b e_\theta+a e_\phi),\qquad c=\sigma_i C_0(r),\qquad
 b^2+a^2=1,\quad \sigma_i=\pm1,
```

cutting $f$ to $\pi/2$ over the last unit interval up to $2/\epsilon$ at exponentially small cost. Here $e_\theta$ points south on both hemispheres and $`e_\phi=\nu\times e_\theta`$. The finite energy fields extend across the poles in $H^1$ by logarithmic cutoffs. For this trial the local energy $E$ equals the sum over hemispheres of

```math
 \pi\int_0^{2/\epsilon}\left[r f_r^2+S^2/r+(1+2\epsilon^2)K^2 r C_0^2\right]dr .
```

Indeed the unit tangent direction has connection $`\cos\theta\,d\phi`$ and $\cot^2\theta=\csc^2\theta-1$. Thus $E=2\pi(\log(2/\epsilon)+\gamma)+O(\epsilon^2)$. The divergence is $b(\partial_\theta S+S\cot\theta)$, so

```math
 2\int c q=4\pi\epsilon I b(\sigma_N-\sigma_S)+o(\epsilon),\qquad Q(q)\to b^2B .
```

The first follows by scaling, the second by strong $L^{3/2}$ convergence since the derivative term has norm $O(\epsilon^{1/3})$. Taking opposite signs to minimize the linear term gives the upper bound in (1). We only need this trial bound for $g_{\rm ax}$.

## 3. Localization with a bounded error

Take surface minimizers along any sequence $\epsilon\downarrow0$. All subselections below can be made starting from this sequence. By (3) and the upper bound,

```math
 E_0=\tfrac12\int (|Dv|^2+|dc|^2+\epsilon^{-2}c^2)
 \le 2\pi\log(1/\epsilon)+O(1).
```

We give details of the ball estimates used to get information at scale $\epsilon$.

**Continuity.** Write $`D_x(s)=\int_{B_s(x)}|\bar D p|^2`$ for geodesic balls. For a.e. $`0<s\le\epsilon`$,

```math
 D_x(s)\le C sD_x'(s)+C(s/\epsilon)^2+C\epsilon L^{3/4}s^{1/2}.
 \tag{5}
```

In fact one can fill the trace with a sphere-valued map of exchange at most $C sD_x'(s)$. Take its Euclidean harmonic extension in a conformal disk (the Fourier series gives this bound), radially project from a point in the ball of radius $1/2$ onto the sphere along rays from that point, and average over the point. For a projection center $a$ and argument $z$, the derivative is bounded by $C/|z-a|$. The integral of $|z-a|^{-2}$ in $a$ over the half-radius ball is bounded uniformly for $|z|\le1$. In fact one can avoid the image of the extension when choosing $a$, since the interior map is smooth from a two-dimensional disk and the continuous trace is sphere-valued. The image is compact by continuity up to the boundary. Averaging the energy in $a$ proves the filling bound. The trace is fixed. If $`sD_x'(s)>L`$ the inequality already holds. Otherwise the difference of fields has $L^2$ norm $O(s)$ and $H^1$ norm $O(\sqrt L)$, so the change in the charge term is at most $`C\epsilon \sqrt L\, s^{1/2} L^{1/4}`$ by §1. The normal penalty of the filling is at most $C(s/\epsilon)^2$. Minimality proves (5). Integrating the differential inequality with factor $s^{-\beta}$ for $`0<\beta<\min(1/C,1/2)`$ gives

```math
 D_x(s)\le C(D_x(\epsilon)+1)(s/\epsilon)^\beta .
```

By the Morrey estimate in two dimensions (Poincaré and summation of nested averages), $p$ is continuous, initially with an $\epsilon$-dependent bound.

**Circle estimate.** For $n=v/|v|$ write $\omega_n=\langle Dn,Jn\rangle$ where $J$ rotates tangent vectors positively by $\pi/2$. Thus $d\omega_n=-dS$ off zeros, and around a positively oriented disk of radius $s$,

```math
 \oint\omega_n=2\pi d-2\pi(1-\cos s)
```

where $d$ is winding in a smooth oriented frame on the disk. These identities follow in a polar frame, and hold for continuous $H^1$ fields by local angle lifts and a.e. slicing. Disjoint disks containing all zeros in their interiors have total index $2$ by integration on the complement.

On circles with $|c|\le1/2$, $s\ge R_0\epsilon$, $s$ small, put $k_d=\min(|d|,2)$. Then

```math
 \int_{\partial B_s}\left(\tfrac12|D_\tau v|^2+\tfrac14\epsilon^{-2}c^2\right)
 \ge \pi k_d^2/s-C s .
 \tag{6}
```

To see this, bound $(1-c^2)\omega_n(\tau)^2/2$ below by
$z\omega_n(\tau)-z^2/(2(1-c^2))$ with $z=\mathrm{sign}(d) k_d/\sin s$. The excess cost over $z^2/2$ is absorbed by the potential for a fixed large $R_0$. Integration gives (6). For zero degree use zero as lower bound, at any radius.

**Initial radii.** We claim

```math
 \epsilon^{-2}\int c^2+\sup_x E_0(B_\epsilon(x))\le C .
 \tag{7}
```

For this estimate we can work with smooth maps of the same upper bound, by smooth approximation of continuous $H^1$ maps in both norms followed by normalization. Reserve the energy

```math
 K_0=\tfrac18\int(|dc|^2+\epsilon^{-2}c^2+
                   \mathbf1_{|c|\ge1/2}|Dv|^2).
```

Indeed $`\int_{\{1/4<|c|<1/2\}}|dc|\le C\epsilon K_0`$ by Cauchy. By coarea choose a regular level of $|c|$ in $(1/4,1/2)$ of total length at most $C\epsilon K_0$. Cover its components by disks of radii twice their lengths and merge touching disks into one of radius the sum by taking a center on a shortest connecting geodesic. Outside these disks $|c|$ is below the level, since the complement is connected and the high set has small area. The sum of absolute degrees is at most $C(1+K_0)$. Indeed take $\eta(|v|)\omega_n$ cut off to zero near $v=0$ and equal to $\omega_n$ for $|v|\ge\sqrt3/2$. Its exterior derivative plus $dS$ is supported where $|c|\ge1/2$ and bounded by $C(1+|Dv|^2)$ there, by differentiation using a local frame. Integrating over each disk gives $2\pi d$ by Stokes, which proves the degree bound by disjointness. Increase each charged radius by $R_0\epsilon$, include an arbitrary test disk $B_\epsilon(x)$, and merge overlaps. Total radius $`s_0\le C\epsilon(1+K_0)`$ tends to zero, and every charged disk has radius at least $R_0\epsilon$.

Grow the radii proportionally, merging at contacts with radii added, until total radius is a fixed small $`s_*`$. Degrees add, the swept annuli are disjoint up to boundaries, and between mergers each radius $s_j$ has $`ds_j/s_j=ds/s`$ for total radius $s$. Since $`\sum k_{d_j}^2\ge2`$, (6) applied to the unreserved energy gives at least $`2\pi\log(s_*/s_0)-C`$ in these annuli. Indeed $`\int \sum s_j^2\,ds/s\le s_*^2/2`$. The unreserved energy in the initial test disk dominates a fixed fraction of its $E_0$. Hence

```math
 K_0+\tfrac12 E_0(B_\epsilon(x))\le C+2\pi\log(1+K_0),
```

which proves (7) on passing to the limit. Since $|\bar Dp|^2\le C(1+|Dv|^2+|dc|^2)$, (5) now gives uniform Hölder control after scaling by $\epsilon$.

**Clusters.** Take a maximal $\epsilon$-separated subset of $`\{|c|\ge1/4\}`$. Its size is bounded, since each point uses a fixed amount of the scaled potential on a disjoint disk of radius $\delta\epsilon$ by uniform Hölder continuity. Pass to a fixed number and group points whose scaled distances stay bounded, taking all other pairwise scaled distances to infinity by subselection. Disks of radius $K_1\epsilon$ at one representative per group, for a sufficiently large fixed $`K_1>R_0`$, are disjoint and contain the high set in their interiors. Repeat the growth estimate from these disks. The excess integral

```math
 \int_{s_0}^{s_*}\left(\sum_j k_{d_j}^2-2\right)\frac{ds}{s}
```

is bounded, since now $s_0$ is a fixed multiple of $\epsilon$. Before the first merge (or stopping) the logarithmic interval tends to infinity by the separation in scaled distances. Thus initially $`\sum k_{d_j}^2=2`$ for all sufficiently small $\epsilon$. Since $\sum d_j=2$, exactly two degrees are $+1$, all others zero. Pass to a fixed labeling. The two charged groups stay a positive distance apart. Otherwise they would merge by total radius tending to zero, after which the sum is $4$. To justify the merge assertion, with $N$ initial equal disks each surviving disk contains a disk about each of its original representatives of radius at least $s/N$ at total radius $s$. This follows by containment at mergers and growth at speed at least $1/N$ between them.

## 4. Blow-ups and rigidity

Around each representative use oriented stereographic coordinates scaled as in §2 and a smooth orthonormal tangent frame parallel along radial geodesics. On bounded scaled disks the metric factor after scaling tends smoothly to one and the frame connection is $O(\epsilon^2 |y|)$ in scaled coordinates. In fact it is $(\cos\vartheta-1)d\phi$. By (5)–(7) the component triples converge locally uniformly and weakly in $H^1_{\rm loc}$ on the plane after subselection. The limit $`m_*=(w,c_*)`$ has uniformly bounded unit-disk energy and uniform local Hölder bounds, by the same estimates at arbitrary centers. It minimizes $\mathcal E$ for compact changes, and convergence is strong in $H^1_{\rm loc}$.

Here are details of the last assertions. In any fixed scaled disk the local part of $G$ converges as a functional to $\mathcal E$ up to $o(1)$ on bounded $H^1$ sets, by the frame formulas (before integrating by parts). A bounded-energy local change alters the charge term by $O(\epsilon L)=o(1)$ by the $L^2$ kernel bound. For a competitor equal to the limit off a compact set take a larger circle with zero mass for a local weak limit of the exchange measures, and use the competitor inside. Join the limit to the original field on a collar of width $\delta$ just outside by normalized linear interpolation in component triples. Uniform convergence makes the denominator bounded below, and the interpolation derivative cost from the cutoff is $`O(\delta^{-2}\int_{\rm collar}|m_\epsilon-m_*|^2)=o(1)`$ at fixed $\delta$. The remaining collar cost is bounded by a constant times the two collar energies plus its area, vanishing in the iterated limit by the choice of circle. Weak lower semicontinuity gives minimality, and using the limit itself gives convergence of the energies and hence strong convergence on an exhaustion.

The weak equation is

```math
 \Delta m_*=c_* e_3-(|\nabla m_*|^2+c_*^2)m_* .
 \tag{8}
```

It gives smoothness and bounded gradient as follows. On any small disk of radius $s$ subtract the componentwise harmonic replacement $H$. Testing with $`m_*-H`$ (a bounded $H^1_0$ test, admissible by bounded approximation or directly by normalized variations) bounds $`\int|\nabla(m_*-H)|^2`$ by $`C s^{\beta/2}(\int|\nabla m_*|^2+s^2)`$ by the uniform Hölder bound and maximum principle. Harmonic energy on the concentric $\alpha s$ disk is at most $\alpha^2$ times that on the $s$ disk. Choose $\alpha$ small, then $s$ small, so the resulting coefficient $2\alpha^2+C s^{\beta/2}$ is below $\alpha^{3/2}/2$. Iteration gives energy $O(s^{3/2})$ uniformly. The gradient of the local logarithmic potential of the right side of (8) is bounded by summing $O(s^{1/2})$ on dyadic shells. The harmonic remainder has bounded interior gradient by boundedness of the map and potential. Standard interior estimates now bootstrap (8). This argument applies also to any folded limit once minimality is established.

For every fixed large $R$, restart ball growth at radii $R\epsilon$ in all groups for sufficiently small $\epsilon$. The exterior costs at least $2\pi\log(1/(R\epsilon))-C$ with $C$ independent of $R$. Passing to the limit gives

```math
 \sum_{\rm groups}\mathcal E(m_*;B_R)\le 2\pi\log R+C .
 \tag{9}
```

Using geodesic instead of stereographic radii here has the same limit by strong local convergence. Outside a fixed large disk each limit has $`|c_*|\le1/4`$ and its winding is the group degree by uniform convergence on fixed circles. For either positive group the planar version of (6) costs at least $`\pi\,dr/r`$ on large circles, leaving the radial energy and at least a quarter of the normal potential unused. More precisely it also leaves the square

```math
 \tfrac12(1-c_*^2)\left(\omega(\tau)-\frac{1}{r(1-c_*^2)}\right)^2 ,
```

where $\omega=d\arg w$, by completing the same square. Thus (9) gives finite energy for each neutral limit and finite total of the indicated excesses for each positive one, including the angular derivative energy of $`c_*`$.

A neutral limit is impossible. In the variable $t=\log r$ the equation implies

```math
 \frac{d}{dt}\int_0^{2\pi}
 \frac{|m_{*\phi}|^2-|m_{*t}|^2+r^2 c_*^2}{2}\,d\phi
 =\int_0^{2\pi} r^2 c_*^2\,d\phi
```

by multiplication by $`m_{*t}`$. The quantity being differentiated vanishes at $-\infty$ and along a sequence at $+\infty$ for finite energy, contradicting $`|c_*(0)|\ge1/4`$. In a positive group the finite excesses give a sequence $t\to\infty$ with

```math
 \int (|m_{*t}|^2+r^2 c_*^2)\,d\phi\to0,\qquad
 \int |m_{*\phi}|^2\,d\phi\to 2\pi .
 \tag{10}
```

Indeed the tangential square controls $`\partial_\phi\arg w-1/(1-c_*^2)`$ in $`L^2(dt\,d\phi)`$, and the difference of the second term from one is controlled by the potential. These conclusions hold after any fixed translation, by (9) with radii enlarged by a constant and the same exterior winding.

The folded map $`(w,|c_*|)`$ is also minimizing for compact changes. To transplant such a change to $`m_*`$, join the folded and original maps between radii $R,2R$ by cutting the normal component from $`|c_*|`$ to $`c_*`$, retaining the unit direction of $w$ and adjusting its length. The normal gradient cost there is bounded by $`C\int_{R<r<2R}(|\nabla c_*|^2+c_*^2/R^2)=o(1)`$ and the potential does not increase. The extra phase cost is at most $`C\int_{R<r<2R} c_*^2|\omega|^2=o(1)`$ by bounded gradient, $|w|$ bounded below and finite normal potential. The two maps have identical energy elsewhere before the change. This proves the assertion. The folded map is smooth by the preceding regularity argument, and its normal component is strictly positive by (8) and Harnack, since it is positive somewhere. Thus each original limit has one sign throughout. There is a zero of $w$ by winding. Translate it to zero and reflect the third component if necessary.

**Rigidity identity.** Denote the resulting map by $m'=(w,c')$, $`c'>0`$, $c'(0)=1$. Set

```math
 z=-\log c',\quad z_0=-\log C_0,\quad
 b_0=S^{-2},\qquad a_0=-\tfrac12\partial_t b_0>0 .
```

In this calculation subscripts $t,\phi$ denote cylinder derivatives, and $\nabla_{\rm cyl}$ uses these two variables. On finite cylinders take the tangent variation

```math
 X=b_0 m'_t-a_0(m'-e_3/c').
```

Then $`\int \mathcal J\,dt\,d\phi=[\int W\,d\phi]`$ between the two ends, where

```math
\begin{aligned}
 \mathcal J&=a_0(2|m'_t|^2+|\nabla_{\rm cyl}z|^2)
       +a_{0t}z_t+b_0 r^2(c')^2-a_0 r^2,\\
 W&=b_0(|m'_\phi|^2-|m'_t|^2+r^2(c')^2)/2+a_0 z_t .
\end{aligned}
\tag{11}
```

In fact $`m'_\ell\cdot\partial_\ell(m'-e_3/c')=|m'_\ell|^2+z_\ell^2`$. Writing $e=(|\nabla_{\rm cyl}m'|^2+r^2(c')^2)/2$, the first variation density is

```math
 b_0(e_t-r^2(c')^2)+b_{0t}|m'_t|^2
 -a_0\big(|\nabla_{\rm cyl}m'|^2+|\nabla_{\rm cyl}z|^2+r^2((c')^2-1)\big)
 -a_{0t}z_t
 =\partial_t(b_0 e)-\mathcal J.
```

By the equation its integral equals the boundary term from $m'_t\cdot X$. Subtraction gives $`W=b_0 e-m'_t\cdot X`$. This proves (11) with no division by $|w|$.

Where $w\ne0$, writing $\Phi=\arg w$ gives

```math
 \mathcal J=j(t,z,z_t)+a_0(z_\phi^2+2|w|^2\Phi_t^2),\qquad
 j(t,z,q)=a_0\,q^2/\tanh z+a_{0t}q+b_0 r^2 e^{-2z}-a_0r^2 .
```

The first quotient is jointly convex since $q^2/s$ is convex and decreasing in $`s>0`$ and $\tanh z$ is concave on $z\ge0$. Give it value zero at $(z,q)=(0,0)$ and $+\infty$ at $z=0,q\ne0$. At $w=0$ the inequality $\mathcal J\ge j$ still holds as $z_t=0$. The exponential term is strictly convex in $z$.

At the reference map $M$, $X=0$. Explicitly (4) gives

```math
 h_0=j_q(t,z_0,z_{0t})=\frac{f_t^2}{S^4}+(1-r^2)\frac{C_0^2}{S^2},
 \qquad
 \partial_t h_0=-4a_0 f_t^2/S^2-2b_0r^2 C_0^2=j_z(t,z_0,z_{0t}).
```

Consequently $`\mathcal J-\mathcal J_0-\partial_t(h_0(z-z_0))\ge0`$, with subscript zero denoting evaluation on $M$. Its integral is the boundary difference of $`\int (W-W_0-h_0(z-z_0))\,d\phi`$.

At the origin write $w=\Lambda y+O(r^2)$ with a real matrix $\Lambda$, $`F_1=|\Lambda e_r|^2`$, $`F_2=|\Lambda e_\phi|^2`$ in planar coordinates. Here $z=r^2F_1/2+O(r^3)$, $`z_t=r^2 F_1+O(r^3)`$ and $`(r^2b_0,r^2a_0,r^2h_0)\to (1,1,2)/k^2`$. Then $`W\to(F_1+F_2+1)/(2k^2)`$ and $`h_0(z-z_0)\to F_1/k^2-1`$. Thus the integrated boundary difference vanishes since the angular integrals of $`F_1,F_2`$ agree. At infinity $\Delta c'=(1-(c')^2-|\nabla m'|^2)c'$ has bounded coefficient, so unit-ball Harnack and the interior gradient estimate give bounded $|\nabla\log c'|$ in plane coordinates. Thus $|z|+|z_t|=O(r)$ at large radii and likewise for $z_0$. Since $`a_0,h_0`$ decay exponentially and $b_0\to1$, the integrated difference tends to zero along (10). Integrating on expanding finite cylinders now forces the nonnegative remainder to vanish on every compact subcylinder. Strict convexity gives $z=z_0$, and $\Phi_t=0$ off zero. The phase equation $\mathrm{div}(S^2\nabla\Phi)=0$ then gives $\Phi_{\phi\phi}=0$, so the degree fixes $\Phi=\phi+\text{constant}$ modulo $2\pi$.

We have shown that, after recentering by bounded scaled distances, the two limits are exactly $M$ up to independent rotations of the first two components and signs of the third. Changes of stereographic centers by bounded scaled distances give plane translations in the limit, by smooth dependence of the charts and frames. Outside disks of some fixed large scaled radius we have $|c|\le1/4$.

## 5. Stability on a large disk without prescribed trace

This step rules out a loss at the matching circles. Let $`Z_1,Z_2`$ be the plane derivatives of $M$, $`Z_3=(S e_\phi,0)`$ its target rotation derivative. Fix a smooth nonnegative radial weight $\zeta$ supported in $`1<r<2`$, positive on a subannulus. For tangent sections $\eta\perp M$ on the plane disk $D_T$ consider

```math
 \mathcal H_T(\eta)=\int_{D_T} \left[|\nabla\eta|^2+\eta_3^2-
               (|\nabla M|^2+C_0^2)|\eta|^2\right],\qquad
 \int \zeta\,\eta\cdot Z_j=0\quad(1\le j\le3).
 \tag{12}
```

We prove that for every sufficiently large $T$, $`\mathcal H_T\ge c_T\|\eta\|_{H^1(D_T)}^2`$ under these three conditions, with $`c_T>0`$ and **no trace condition**.

Write $`\eta=U(C_0 e_r,-S)+V(e_\phi,0)`$. Direct differentiation gives the integrand

```math
 |\nabla U|^2+|\nabla V|^2+P U^2+P' V^2+
 2 C_0(U V_\phi-V U_\phi)/r^2 ,
 \tag{13}
```

where $P=(C_0^2-S^2)(r^{-2}-1)$ and $`P'=C_0^2/r^2-f_r^2-C_0^2`$ (the prime is a label). For compactly supported sections away from zero, take angular Fourier modes. At frequency zero the radial operators $`-\partial_{rr}-r^{-1}\partial_r+P`$ and the one with $P'$ send $r f_r,S$ to $2SC_0,0$ respectively by (4). Both test functions are positive. For any such scalar operator $\mathcal L$ with potential $V_0$ and positive $y$,

```math
 \int (u_r^2+V_0 u^2)r\,dr
 =\int \left(y^2|(u/y)_r|^2+(\mathcal Ly/y)u^2\right)r\,dr .
```

Thus only the rotation survives at frequency zero in the nullspace.

At frequency $n\ge1$ the two pairs of modes $(U,V)=(u\cos n\phi,-v\sin n\phi)$ and $(u\sin n\phi,v\cos n\phi)$ have the same radial form up to the common angular factor. Add $n^2/r^2$ to both potentials and off-diagonal entries $-2nC_0/r^2$. At $n=1$ the positive pair $`y_1=f_r,y_2=S/r`$ solves this system at zero by translation invariance, or by differentiating (4). The scalar identity on each component gives the sum of the two derivative squares and

```math
 (2C_0/r^2)y_1 y_2(u/y_1-v/y_2)^2
```

under the radial integral. For $`n>1`$ the added matrix over frequency one is at least $(n-1)^2/r^2$ times the identity. Indeed the smaller eigenvalue of the difference is $(n^2-1-2(n-1)C_0)/r^2$. These calculations give nonnegativity on compact supports and identify the only possible null directions as $`Z_1,Z_2,Z_3`$.

To justify passage to free boundaries, use the squared norm

```math
 N_T=\|\eta\|_{H^1(D_3)}^2+
       \int_{3<r<T} (|\nabla U|^2+|\nabla V|^2+U^2).
```

This is equivalent to squared $H^1$ for each finite $`T>3`$. Radial integration and the trace at $3$ give

```math
 \int (U^2+V^2)(r,\phi)\,d\phi\le C(1+\log r) N_T,\quad 3\le r\le T .
 \tag{14}
```

At large $r$, (13) dominates a fixed positive multiple of the outer norm density minus $C e^{-\kappa r} V^2$ for some $`\kappa>0`$, by Cauchy and exponential decay. Its absolute integral there is bounded by the norm and the same exponential error. On the plane with $`N_\infty<\infty`$, define the form using (12) inside a fixed disk and the combined integrand (13) outside. This matters for the rotation, for which the separate integrals in (12) need not converge at infinity. By (14) and the preceding bounds the form is continuous in the norm $N_\infty^{1/2}$. Compact sections avoiding zero are dense in this norm. At the origin use ordinary smooth approximation in a smooth frame then a logarithmic cutoff of vanishing Dirichlet integral. At infinity the bound (14) is $o(\log r)$ for each fixed section, by starting the integration at any large fixed radius and using the vanishing tail of the derivative integral. Cutting from $R$ to $R^2$ linearly in $\log r$ thus costs $o(1)$ in squared norm. Consequently the plane form is nonnegative and its zero space is precisely the indicated span. Indeed all nonnegative squares on any compact annulus in any fixed mode pass to the limit and are bounded by the full form.

If the asserted estimate in $N_T$ failed uniformly for large $T$, take $T_j\to\infty$ with $`N_{T_j}=1`$, satisfying the constraints and $`\mathcal H_{T_j}\le o(1)`$. Extract a weak local $H^1$, strong local $L^2$ limit with finite $N_\infty$. The tail lower bound and (14) give plane form at most zero by first taking the limit on fixed disks then sending their radii to infinity. The constraints kill its entire kernel by the positive weighted Gram matrix. Hence the limit is zero. On a fixed large disk the negative zero-order terms in (12) now vanish, and on its exterior the exponential error is uniformly small as the disk grows. The positive gradient term inside and outer norm outside therefore force $`N_{T_j}\to0`$ (on fixed annuli frame derivatives are bounded). This contradiction proves $`\mathcal H_T\ge c_* N_T`$ with $`c_*>0`$ independent of large $T$.

**Fitting and the disk estimate.** Choose centers $`x_1,x_2`$ by further $o(\epsilon)$ shifts and angles $\alpha_i$ by $o(1)$ shifts from the blow-up angles, so the scaled triples, after undoing the phase and sign, can be written

```math
 m_\epsilon=(1-|\eta|^2)^{1/2}M+\eta,\qquad \eta\perp M,
```

with the three constraints of (12) on each disk. To verify existence, take the three weighted integrals against $Z_j$ of the aligned triple itself. As functions of a small scaled center shift and phase shift these converge in $C^1$ near zero to those for the translated and rotated limit. Indeed the chart transition converges smoothly to translation with its parameter derivatives and the frame change tends to the identity, choosing base frames smoothly. Changing variables moves all parameter derivatives to smooth compactly supported weights and frame matrices. At zero the limit vanishes and the derivative is the weighted Gram matrix up to column signs. It is invertible. The inverse function argument gives the required shifts. For each fixed $T$ the new $\eta$ tends to zero uniformly and in $H^1(D_T)$.

Fix $T$ sufficiently large, also so all $`|c|>1/4`$ are strictly inside the two disks. Use scaled stereographic disks $`r<T`$ at $x_i$, denoted $\mathcal B_i$. On their boundaries put

```math
 g_c=\arcsin c,\qquad g_i^0=\sigma_i(\pi/2-f(r)),\qquad u=g_c-g_i^0 .
```

Let $E_{\rm var}=E-2\pi$, the integral in (3), localized by restriction. Then for a positive constant $c_T$,

```math
 E_{\rm var}(\mathcal B_i)
 \ge \mathcal E(M;D_T)
   +T(g_i^0)_r(T)\int_0^{2\pi}u(T,\phi)\,d\phi
   +c_T\|\eta_i\|_{H^1(D_T)}^2-O_T(\epsilon^2).
 \tag{15}
```

In fact the connection and potential errors relative to the plane are $O_T(\epsilon^2)$ by bounded scaled energy. The plane expansion has linear term $T\int M_r\cdot\eta$ by (8), quadratic term $\mathcal H_T/2$ and remainder $`o(1)\|\eta\|_{H^1}^2`$ at fixed $T$. Indeed for $l=\sqrt{1-|\eta|^2}$ one has $l-1=O(|\eta|^2)$ and $|dl|\le 2|\eta||d\eta|$. In the square of $d(lM+\eta)$ use $M\cdot dM=0$ and $M\cdot d\eta=-\eta\cdot dM$. The terms beyond second order in both energy densities have integral bounded by $`C_T\|\eta\|_\infty\|\eta\|_{H^1}^2`$. On the boundary $`M_r\cdot\eta=(g_i^0)_r u+O(f_r|\eta|^2)`$ by Taylor expansion at the aligned reference, with uniform constant for large $T$. The error in the integral is at most $`C T f_r(T)(1+\log T)N_T`$ by (14). It is absorbed by choosing $T$ large before taking $\epsilon$ small. This proves (15).

## 6. The exterior and the matching estimate

Write $`\mathcal O=S^2\setminus\bigcup_i\mathcal B_i`$, $`d=|x_1-x_2|`$ (chordal), and let $`*`$ rotate covectors positively, so $`*dr=r\,d\phi`$ in oriented planar polar coordinates. Set

```math
 \Psi(x)=\log|x-x_1|+\log|x-x_2|,\qquad j=*d\Psi ,
```

where $d$ acting on a function denotes its differential. Each logarithm has Laplacian $`2\pi\delta_{x_i}-1/2`$ by radial differentiation. Thus $j$ is divergence free, has exterior curl $-1$, and has circulation $2\pi$ minus enclosed area about either single puncture. Near $x_i$ use unscaled stereographic radius $\rho=\epsilon r$, metric $K^2(d\rho^2+\rho^2d\phi^2)$, $K=(1+\rho^2/4)^{-1}$. Then

```math
 j=d\phi+\beta_i,\qquad \beta_i \text{ smooth with uniformly bounded first derivatives and norm}.
 \tag{16}
```

Indeed $|x-x_i|=\rho\sqrt K$ and the other logarithm is smooth on a fixed small disk by separation. On the exterior $n=v/|v|$ has

```math
 \omega_n=j+d\chi
```

for a single-valued real $H^1$ phase correction $\chi$, since the closed difference has zero period around a generator. More explicitly, on simply connected coordinate patches the unit field admits continuous local angle lifts with $L^2$ gradients. Subtract a smooth primitive of $j$ minus the frame connection from these lifts. The resulting local primitives of $\omega_n-j$ differ by constants on connected overlaps and continue around the annulus with zero increment, by the degree-one circulation formula. This gives a continuous representative up to both boundaries. On a punctured cap $`j=d\phi+\omega_{\rm frame}+d\psi_i`$ with $\omega_{\rm frame}=(\cos\vartheta-1)d\phi$ and smooth $\psi_i$ vanishing at the center, because the smooth difference is closed. The oscillation of $\chi$ on each matching circle is $o(1)$ by the fitted uniform convergence and this formula (take a continuous lift of the small angular difference there). In particular

```math
 \int_{\mathcal O}j\cdot d\chi=o(\epsilon).
 \tag{17}
```

Indeed on each circle the normal flux of $j$ vanishes in integral, its normal component is bounded by (16), and the length is $O_T(\epsilon)$. Here and below $T$ is fixed.

Define $g^0$ on $\mathcal O$ by $g_i^0$ near the two circles, multiplied by smooth radial cutoffs supported in disjoint fixed small disks, equal to one on the concentric half disks. Let $u=g_c-g^0$ throughout $\mathcal O$ and set

```math
 \mathcal R(g)=\tfrac12\int_{\mathcal O}
   \left(|dg|^2+(\epsilon^{-2}+1-|j|^2)\sin^2 g\right).
```

We give the estimates for replacing the exterior by the two reference tails. Direct expansion gives

```math
 E_{\rm var}(\mathcal O)
 =\tfrac12\int_{\mathcal O}|j|^2+\mathcal R(g_c)
 +\int_{\mathcal O}j\cdot d\chi
 +\int_{\mathcal O}\left(\tfrac12\cos^2 g_c|d\chi|^2-\sin^2 g_c\,j\cdot d\chi\right).
 \tag{18}
```

Both angles $g_c,g^0$ have magnitude at most $\arcsin(1/4)$, and $`\epsilon\|j\|_\infty\le C/T`$ for small $\epsilon$. Thus the Taylor remainder of $\mathcal R$ at $g^0$ is bounded below by a fixed positive multiple of $\int (|du|^2+\epsilon^{-2}u^2)$ by $\cos(2g)\ge7/8$. In the last integral of (18), replacing $\sin^2 g_c$ by $\sin^2 g^0$ costs at most $`(C/T)\|\epsilon^{-1}u\|_2\|d\chi\|_2`$, which can be absorbed. Each radial weight $\sin^2 g^0$ times $d\phi$ pairs to zero with $d\chi$ by angular integration. Its product with $\beta_i$ has $L^2$ norm $O_T(\epsilon)$ by exponential decay, costing $O_T(\epsilon^2)$ after absorbing a small multiple of $`\|d\chi\|_2^2`$.

The first variation and value of $\mathcal R$ satisfy

```math
\begin{aligned}
 \mathcal R'(g^0)u
 &= -\sum_i T(g_i^0)_r(T)\int u(T,\phi)\,d\phi
       + O_T(\epsilon)\|\epsilon^{-1}u\|_2,\\
 \mathcal R(g^0)
 &=\sum_{i=1}^2\pi\int_T^\infty
      \big[r f_r^2+(r-1/r)C_0^2\big]dr+O_T(\epsilon^2).
\end{aligned}
\tag{19}
```

For clarity, in unscaled Cartesian chart area the gradient is conformally invariant, and the coefficient of $\sin^2 g$ in the integrand before the factor $1/2$ is

```math
 \epsilon^{-2}-\rho^{-2}+D_i,\qquad
 D_i=\epsilon^{-2}(K^2-1)+K^2
       -2\langle d\phi,\beta_i\rangle_{\rm flat}-|\beta_i|_{\rm flat}^2 .
```

Here $|D_i|\le C(1+\rho^2/\epsilon^2+1/\rho)$ and its angular mean is bounded by $C(1+\rho^2/\epsilon^2)$ since the constant Cartesian covector $\beta_i(0)$ has zero mean pairing with $d\phi$. Thus $D_i\sin g^0$ has bounded flat $L^2$ norm on $\rho\ge T\epsilon$ in this chart, and the signed integral of $D_i\sin^2 g^0$ is $O_T(\epsilon^2)$. Cutoff errors including derivatives are exponentially small. The flat part satisfies the Euler equation by (4) and yields the inward radial derivative at the inner boundary. This proves both lines of (19). In particular discarding the angular cancellation for the value would give insufficient precision.

Finally, with $\delta=T\epsilon$,

```math
 2\pi+\tfrac12\int_{\mathcal O}|j|^2
 =2\pi\log(2/\delta)+2\pi\log(2/d)+O_T(\epsilon^2 L).
 \tag{20}
```

Indeed integrate by parts with $\Delta\Psi=-1$ on $\mathcal O$. The mean of each logarithm on the full sphere is $\log2-1/2$ by the chordal area formula. The omitted disks cost $O(\delta^2|\log\delta|)$ in the integral of $\Psi$. In local Cartesian coordinates $\xi$ at center $i$ we have $\Psi=\log\rho+\log d+\ell_i\cdot\xi+O(\rho^2)$ for a bounded vector $\ell_i$, with differentiated remainder $O(\rho)$. Thus each boundary contribution $\int\Psi\partial_{\rm out}\Psi$ equals $-2\pi(\log\delta+\log d)+O(\delta^2|\log\delta|)$ by zero mean of the linear term and conformal cancellation. This gives (20).

Adding (15) and (17)–(20) cancels the first variations exactly at the matching circles. Each disk energy plus its tail in (19) is $\pi(\log T+\gamma)$. After Young's inequality on the linear error we obtain, for some $`c_T>0`$,

```math
\begin{aligned}
 E&\ge 2\pi(\log(2/\epsilon)+\gamma)
      +2\pi\log(2/d)+c_T\mathcal A-o(\epsilon),\\
 \mathcal A&=\sum_i\|\eta_i\|_{H^1(D_T)}^2+
   \int_{\mathcal O}(|du|^2+\epsilon^{-2}u^2+|d\chi|^2).
\end{aligned}
\tag{21}
```

No smallness of a globally lifted phase has been assumed. The only boundary oscillations used in (17) are on fixed scaled circles.

## 7. Phase, curvature and screened charge

By (7) and $`\|q\|_2=O(\sqrt L)`$, the absolute curvature term in (3) is $O(\epsilon\sqrt L)$. Since the charge energy is nonnegative, (21) and the trial bound imply

```math
 \log(2/d)+\mathcal A=O_T(\epsilon\sqrt L).
 \tag{22}
```

Rotate the first center to the north pole. The second converges to the south pole. On compact belts $j$ converges smoothly to $`\cos\theta\,d\phi`$, the connection of $e_\theta$ (use $\Psi=\log(2\sin\theta)$ at antipodes). The covariant derivative formula for $n$ and (22) then show that its coefficients in the $`(e_\theta,e_\phi)`$ frame have gradients tending to zero in $L^2$ on such belts. By Poincaré and subselection they converge in $H^1$ there to constants $(b,a)$ with $b^2+a^2=1$, the same on all belts by overlap. Since $c\to0$ in $L^2$, $`v\to b e_\theta+a e_\phi`$ strongly in $L^2(S^2)$ by boundedness.

The local tangent phases at the fitted centers are determined by these same constants. On the exterior portion of a fixed small cap around $x_i$, let $z_i$ be the complex unit coefficient of $n$ in the frame consisting of the outgoing geodesic radial vector and its positive quarter turn. Then

```math
 dz_i=\mathrm i z_i(d\psi_i+d\chi)
```

with $\psi_i$ as after (16). In fact $d\psi_i\to0$ uniformly on these caps, including their centers after smooth extension, by the explicit formula for $j$ and the polar connection at antipodes. Writing $\mu_i(\rho)$ for the angular mean of $`e^{-\mathrm i\psi_i}z_i`$, radial integration and Cauchy give

```math
 |\mu_i(\rho)-\mu_i(T\epsilon)|\le
 \left(\frac{\log(\rho/(T\epsilon))}{2\pi}\right)^{1/2}
 \|d\chi\|_{L^2(\mathcal O)}=o(1)
```

uniformly up to a fixed small radius, by (22) and conformal invariance of the Dirichlet integral. The same holds for averaging the outer radius over any fixed small annulus in the cap. On that annulus belt convergence applies, with the outgoing frame converging to $`(e_\theta,e_\phi)`$ in the north and $`(-e_\theta,-e_\phi)`$ in the south. At the inner circle the coefficients converge uniformly to the fitted core direction by §4. Thus the limiting outgoing radial coefficients are $b$ and $-b$, respectively. This use of (22) excludes an independent slow rotation between core and belt.

On a disk of any fixed scaled radius $`R>T`$ at either center, scaling the divergence and using strong local convergence gives

```math
 \lim_{\epsilon\to0}\frac2\epsilon\int_{r<R}c q\,dS
 =4\pi \sigma_i b_i\int_0^R C_0(r)(r S_r+S)\,dr,
 \qquad (b_1,b_2)=(b,-b).
```

Indeed the plane limit has radial component $b_i S$ and angular component constant times $S$, and the scaled frame errors vanish. To pass to the full integral, on $\mathcal O$ replacing $c$ by $\sin g^0$ has error after division by $\epsilon$ bounded by $C\sqrt{\mathcal A L}=o(1)$ from (22). Outside the scaled $R$ disks the reference contribution tends uniformly to zero as $R\to\infty$. For example, each annulus $k\le r\le k+1$ in the cutoff caps is covered by $C(k+1)$ geodesic $\epsilon$ disks, so (7) bounds $`\|q\|_2`$ there by $C\sqrt{k+1}$. On that annulus $`\|\sin g^0\|_2\le C\epsilon\sqrt{k+1}\,e^{-\kappa k}`$, giving a summable bound after rescaling. We conclude

```math
 \frac2\epsilon\int c q\,dS\ \longrightarrow\
 4\pi I b(\sigma_1-\sigma_2)\ge -A|b|.
 \tag{23}
```

Finally $q\to b\cot\theta$ distributionally by the strong convergence of $v$. There is no polar atom, as the boundary flux of a bounded field on shrinking circles vanishes. The volume distributions $`q\,dS`$ converge on smooth compact tests. By the dual norm formula of §1,

```math
 \liminf Q(q)\ge b^2 B .
 \tag{24}
```

Combining (21), (23), (24) and dropping the nonnegative position and error energies yields

```math
 \liminf_{\epsilon\to0}
 \frac{g-2\pi(\log(2/\epsilon)+\gamma)}{\epsilon}
 \ge\lambda B b^2-A|b|
 \ge\min_{0\le s\le1}(\lambda B s^2-As)
```

on a subsequence chosen first for the lower limit and then as above. This proves (1) by $g\le g_{\rm ax}$, the axial trials and (2). In particular

```math
 \displaystyle \lim_{\epsilon\downarrow0}\frac{m_{\rm ax}-m}{\epsilon}=0.
```

The selected magnitude is $\min(1,A/(2\lambda B))$. The numerical enclosures for $A,B$ in the proposal are unnecessary for this comparison.

## Verification scope

The accompanying standard-library checker uses polynomial arithmetic over the rationals for algebraic steps in the proof, including the rigidity identity, the supporting derivative, the radial Jacobi equations and the matching constants. It also checks deliberate sign and coefficient errors are rejected. The analytic estimates, limiting arguments and geometric constructions above are mathematical arguments and are not certified by the script.

