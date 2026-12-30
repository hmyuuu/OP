# A flux law at the cardioid cusp and a bound on a triangular scar

**Partial Result · PC-4737 (PC-004737)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $z=(x,y)=r e^{i\theta}$, with the tip at 0, and let
$\Omega=\{0<r<1+\cos\theta,\ -\pi<\theta<\pi\}$.
Let $u=u_h$ be any sequence of real, normalized Dirichlet eigenfunctions
in $H^1_0(\Omega)$, with $P u=(-h^2\Delta-1)u=0$, $h\to0$.
Use unit flight speed and Weyl quantization for the interior observables, so real symbols have real expectations. The limiting assertions are unchanged under the usual equivalent interior quantizations. All masses are relative to the original normalization.

**Theorem.** Pass to a subsequence giving a phase space limit in the interior
and a weak spatial limit on the closure. The following hold for every such limit.

1. At the tip, uniformly for small $s>0$,
   $$
   \int_{r<s} (u^2+h^2|\nabla u|^2)\,dz\le C s.
   \tag{1}
   $$
   For every fixed $K>0$ the left side at $s=Kh$ is **$o(h)$** along the full sequence.
2. If $B$ is the mass on the boundary, the restriction of the spatial limit to the boundary is $B\,ds/8$, where $ds$ is arclength.
   The mass $A$ in the interior on the horizontal segment from the tip to $(2,0)$, with horizontal velocity of either sign, satisfies
   $$
                       B=2A,\qquad B\le 2/3,\qquad A\le 1/3 .
   \tag{2}
   $$
   Thus every interior limit has mass at least $1/3$.
3. The interior measure splits into an invariant measure on complete regular trajectories and constant time densities on a countable set of directed cusp-to-cusp excursions, including the axial round trip. For each excursion put its time density at the horizontal component $q$ of its initial velocity. Add $B/8$ at $q=-1$ for the boundary. The resulting finite measure $\sigma$ satisfies
   $$
                             \sigma(E)=\sigma(-E)
   \tag{3}
   $$
   for all Borel sets of $[-1,1]$. In particular positive weights must belong to periodic chains after identifying mirror images across the horizontal axis. The precise chain rule is in Section 8.
4. Consider the triangle from the tip to the two wall points of polar angles
   $\pi/4,-\pi/4$ and back, in either orientation. Its combined interior phase space mass $T$ obeys
   $$
   T < \frac{3+2\sqrt{2}}{1258+3+2\sqrt{2}} < \frac1{216}.
   \tag{4}
   $$
   This is an unconditional bound for exact eigenfunctions. The first inequality uses a finite interval calculation in Section 9.

The central point is the equality of **all** the reflected horizontal fluxes in (3).
The cusp has opening $2\pi$. Applying smooth-wall specular reflection at the tip would assume a critical part of the conclusion. We instead exclude wavelength-scale concentration by combining a radial estimate with countability of returning directions. This makes high order differential multipliers admissible after cutting out one wavelength.

For a direct formulation using the card's observables, first truncate the triangular legs to compact subsegments in the interior. For smooth cutoffs between zero and one equal to one there and with supports shrinking to the directed subsegments in a fixed compact interior set, the limsup over the sequence followed by the limsup as the supports shrink is at most the middle bound in (4). Indeed for each fixed cutoff the inner limsup is a maximum over the compact set of subsequential limits (in the vague topology). Extract a convergent subsequence of maximizing measures as the supports shrink. Each fixed continuous larger cutoff equal to one in a neighborhood of the subsegments eventually bounds the smaller cutoffs. Pass to the limit and then use continuity from above. The bound persists on exhausting the legs. It makes no assertion that the mass is attained.

For every $\varepsilon>0$ there is a **single** smooth phase space symbol between zero and one with compact interior support whose expectation is at least $1/3-\varepsilon$ for all sufficiently high real normalized eigenfunctions. To see this, take smooth spatial cutoffs $0\le f_j\uparrow1$ compactly supported in $\Omega$. For some fixed $j$, all sufficiently high eigenfunctions must satisfy $\int f_j u^2\ge 1/3-\varepsilon/2$. Otherwise take counterexamples with $h_j\to0$. Every subsequential interior limit then integrates each fixed $f_k$ to at most $1/3-\varepsilon/2$ by pointwise comparison for $j\ge k$. Monotone convergence contradicts (2). For the resulting fixed $j$, multiply $f_j$ by a smooth compact velocity cutoff between zero and one equal to one near the unit circle. This changes the expectation by $o(1)$ by interior ellipticity.

## 2. A radial estimate including the singular endpoint

All bounds below are uniform for $0<h\le1$, unless a fixed $h$ is specified.
The maps and identities on the wall are
$$
 z=\tfrac12(1+e^{i\theta})^2,\quad c=\cos(\theta/2)=\sqrt{r/2},
 \quad ds=2c\,d\theta,\quad n=e^{3i\theta/2},\quad
 \kappa=3/(4c),\quad n_x=4c^3-3c,\quad z\cdot n=2c^3 ,
 \tag{5}
$$
where $n$ is outward. The length is 8. In the change of variables $z=w^2/2$ the domain lifts to $|w-1|<1$ and the equation becomes
$-h^2\Delta_w U=|w|^2U$. The pullback belongs to $H^1_0$ of this disk by conformal invariance of Dirichlet energy and approximation by compactly supported functions. The weak equation follows first for interior tests and then by density. Smooth Dirichlet regularity on the disk gives, at fixed $h$,
$$
 u=C_h\sqrt r\cos(\theta/2)+O_h(r).
 \tag{6}
$$
The expansion can be differentiated in $\theta$ and $r\partial_r$ by Taylor expansion in $w$. No uniform bound on the Taylor remainder is needed.

Write $dN=|h\partial_n u|^2 ds$ on the regular wall. The divergence-free tensor
$2h^2\nabla u\otimes\nabla u+(u^2-h^2|\nabla u|^2)I$
has wall traction $n\,dN$ after multiplication by $ds$. On an excised circle its integrated traction tends to
$-(\pi/2)h^2 C_h^2 e_x$, since the leading gradient is
$C_h( \cos(\theta/2),\sin(\theta/2))/(2\sqrt r)$ and the excision normal is $-e_r$.
Testing by $z$ and $e_x$, respectively, gives
$$
              \int 2c^3\,dN=2,\qquad
              \int n_x\,dN=(\pi/2)h^2 C_h^2 .
 \tag{7}
$$
The trace of the tensor is $2u^2$. The weighted wall integrals converge by (6).
In particular $\int c\,dN\le4/3$ by (5). The sign of the crack term matters here.

Let $\alpha(r)=\arccos(r-1)$, $I_r=(-\alpha,\alpha)$, $v=\sqrt r\,u$, and use angular integrals over $I_r$. Set
$$
 D(r)=\int(v_\theta^2-v^2/4)\,d\theta\ge0,\qquad
 F(r)=\int(v^2+h^2v_r^2)\,d\theta-h^2D(r)/r^2.
$$
The inequality follows by the Dirichlet interval Poincaré inequality since $2\alpha\le2\pi$.
The equation is $v_{rr}+h^{-2}v+r^{-2}(v_{\theta\theta}+v/4)=0$.
Differentiation gives an identity of measures in $r$,
$$
            F'(r)\,dr=2h^2D(r)r^{-3}\,dr-r_*(c\,dN).
 \tag{8}
$$
Indeed at each moving end $v_r=\mp\alpha' v_\theta$. Combining endpoint differentiation with angular integration by parts gives
$h^2\alpha'((\alpha')^2+r^{-2})v_\theta^2$ per end.
Here $-r\alpha'/\sqrt{1+(r\alpha')^2}=c$ and
$|\partial_n u|^2=r^{-1}((\alpha')^2+r^{-2})v_\theta^2$.
By (6), $F(0+)=\pi h^2 C_h^2$, since the leading angular mode has zero $D$ on the full slit interval.
Some $r_0\in[1/2,1]$ has $F(r_0)\le C$ by normalization and $\|h\nabla u\|_2=1$.
Integrating (8) gives $F(r)\le C$ on $(0,1/2)$ and
$\int_0^{1/2} h^2 D(r) r^{-3}dr\le C$.
It follows that
$$
         \int_0^s\!\!\int_{I_r}(v^2+h^2v_r^2)\,d\theta\,dr\le Cs .
 \tag{9}
$$
The one-dimensional Hardy inequality in $r$ gives
$\int_0^s \int h^2v^2/r^2\le4\int_0^s\int h^2v_r^2$, extending by zero at the moving ends. This and the $D$ estimate yield (1), including the angular energy. In particular there is no limiting spatial atom at 0.

## 3. Estimates on annuli and the regular-wall transport law

Here are details of the local analysis used in passing to limits. They also specify which regularity is required of the boundary. Use $D_j=-i\partial_j$ in differential operators. On the annulus $\rho<r<2\rho$, $h\le\rho\ll1$, set
$X=z/\rho,\ V(X)=\sqrt{\rho}\,u(\rho X),\ \epsilon=h/\rho$.
On enlarged fixed annuli $V$ has uniformly bounded $L^2$ norm by (1), and solves
$(-\epsilon^2\Delta_X-1)V=0$.
The two sides near the negative axis are treated in separate one-sided charts. They are graphs with all fixed-order derivatives, including their heights, $O(\sqrt\rho)$ in the scaled coordinates. Indeed $x=r(r-1)$, $y=\pm r^{3/2}\sqrt{2-r}$ there. The chart on each side uses only the domain on that side, so the small exterior gap costs no chart radius.

On smaller charts all fixed derivatives $(\epsilon D_X)^\beta V$ are uniformly bounded in volume $L^2$. This is local elliptic regularity after scaling balls to radius $\epsilon$, with Dirichlet data at the boundary, and summing squared estimates with bounded overlap. The analogous $L^2$ bounds on the wall hold **without** a trace loss. For detail, take a compactly localized product $W$ of scaled tangential derivatives of $V$, with smooth tangent extensions (order zero allowed). Then $W|_{\partial}=0$, its scaled volume derivatives are bounded, and
$\|(-\epsilon^2\Delta_X-1)W\|\le C\epsilon$ by commutation.
Integrate the divergence of the stress tensor from Section 2 for $W$, with parameter $\epsilon$, against an extending normal field supported in the chart and equal to the normal on the wall support of $W$. For complex $W$ sum the two real identities. The volume terms are bounded by
$$
 C(\|W\|^2+\|\epsilon\nabla W\|^2)
 + C\epsilon^{-1}\|(-\epsilon^2\Delta_X-1)W\|\,\|\epsilon\nabla W\| .
$$
This bounds $\|\epsilon\partial_n W\|^2_{\partial}$.
In normal coordinates $(s,t)$, arclength and signed distance, the equation expresses
$(\epsilon\partial_t)^2 V$ as a smooth bounded combination of $V,(\epsilon\partial_s)^2V$ and first scaled derivatives with coefficients $O(\epsilon)$ on the first derivatives. Differentiation and induction give the trace bounds for all mixed derivatives. More precisely, for at most one normal derivative these follow using the commuting coordinate derivatives and zero boundary values. For $j\ge2$ normal derivatives, apply $j-2$ normal derivatives and the desired tangential derivatives to the equation. The principal terms reduce the normal count by two, and every derivative of a coefficient gains $\epsilon$. This also proves that every ordered jet with **even** normal count has wall norm $O(\epsilon)$, using the vanishing of the pure tangential traces as the base. The same arguments work at fixed smooth wall patches away from 0 with $\epsilon=h$.

In particular, for each fixed positive integer $m$, in original units on the annular wall,
$$
 \|h\partial_n u\|_{L^2(ds)}\le C,\qquad
 \|(hD_x)^m u\|_{L^2(ds)}\le C_m\sqrt\rho .
 \tag{10}
$$
For the second estimate flatten each scaled graph $Y=g(X_1)$ using $Y-g(X_1)$. In these coordinates each term in $(\epsilon D_{X_1})^m$ other than the pure coordinate tangential derivative contains a positive-order derivative of $g$. All such derivatives are $O(\sqrt\rho)$, and the remaining jets are bounded by the trace estimates. The factor $\sqrt\rho$ in the definition of $V$ exactly compensates for the length scaling in the squared trace norm.

We describe the limit measure up to the regular wall to avoid using any propagation theorem at the singularity. On compact patches of $\overline\Omega\setminus\{0\}$, extract limits of
$\int\bar u\,a(z,hD)u\,dz$ for polynomials in velocity with smooth left coefficients. They give a positive measure $\mu$ on $(\overline\Omega\setminus\{0\})\times S^1$ as follows.

* The volume bounds give subsequential coefficient measures for all monomials by diagonal extraction. Integration by parts incurs $O(h)$ errors for differentiating coefficients or for boundary products by the trace bounds. Thus absolute squares of polynomials have positive limits, and the relation $|\xi|^2=1$ holds in all moments by the equation.
* For a nonnegative spatial test the resulting positive functional on trigonometric polynomials is bounded by its value at 1 times the supremum norm on real tests, by factorization of nonnegative trigonometric polynomials as absolute squares (Fejér–Riesz). Equivalently one can localize the coefficient measures with respect to the spatial limit of $u^2$. Each Fourier coefficient measure is dominated in variation by this limit by positivity on the span of $1,e^{ik\varphi}$, where $\xi=e^{i\varphi}$. Their Radon–Nikodym derivatives give positive functionals almost everywhere by a countable dense family of squares. Riesz representation on the circle then gives $\mu$.
* The spatial marginal is the limit on the closure and has mass one by (1). Real-valuedness gives reversal symmetry $\xi\mapsto-\xi$ by conjugation and integration by parts. On interior patches the measure agrees with the usual semiclassical measure by interior elliptic localization to $|\xi|=1$ and polynomial approximation there. More explicitly, a frequency cutoff equal to one near the sphere can be inserted in each localized moment with $o(1)$ error by the interior elliptic parametrix, using nested spatial cutoffs. The usual interior semiclassical compactness theorem identifies the cutoff moments and density identifies the measures. No extension of a higher normal derivative across the wall is used.

We claim
$$
                     \int \xi\cdot\partial_z a\,d\mu=0
 \tag{11}
$$
for smooth tests supported away from 0 whose boundary values agree on reflected unit velocities. For polynomial tests with only even normal powers at the wall, use Green's formula
$$
 \int \bar u[P,a(z,hD)]u\,dz=h^2\int (a(z,hD)u)\,\partial_n\bar u\,ds .
$$
After division by $h$, the right side is $O(h)$ by the even-jet estimate (coordinate reordering errors carry $h$). The left side limits to $-2i$ times (11). For general tests, localize in $z$ and truncate the circle Fourier series in the angle relative to the local wall tangent extended into the chart. Cosines have polynomial representatives even in normal velocity, and the sine coefficients vanish on the wall. These expansions converge in $C^1$. Interior patches need no symmetry.

A distance test $a=t\chi(t/\delta) b(z)(\xi\cdot\nabla t)$ with $\chi=1$ near zero and compactly supported, $t$ inward distance, shows that the boundary part is tangent. Indeed the derivatives are bounded and at $t=0$ the integrand in (11) is $b(\xi\cdot\nabla t)^2$. Let $\delta\downarrow0$.
In the interior (11) gives translation invariance in straight flow boxes by testing time derivatives. Across transverse reflections it identifies the incoming and outgoing section measures. To see this, label rays by hit arclength and tangential velocity, and use signed flight time from the hit on each side. In each half box the measure is a section measure times $dt$ by interior translation invariance. Test with an arbitrary smooth compactly supported function of the labels times a time cutoff equal to one at zero, using the common trace on both sheets. These are smooth up to the wall separately in disjoint velocity patches, and vanish near glancing. Integration in time gives equality of the two section measures. This proves local invariance at every regular flight and transverse hit.

## 4. Finite excursions and their angular support

Every hit from the interior at a regular wall point is transverse by strict local convexity. There are no infinite collision sequences in finite time. Here are details for this billiard.

If hit points accumulate in finite time they tend to a single point. At a smooth limit the short chords eventually run in one arclength direction by reflection, with consecutive arc lengths $\ell_i$ summable. At their common vertex the two grazing angles are
$\kappa_i\ell_{i-1}/2+O(\ell_{i-1}^2)$ and $\kappa_i\ell_i/2+O(\ell_i^2)$ by Taylor expansion. Equality and $\kappa_i$ bounded below imply
$|\log(\ell_i/\ell_{i-1})|\le C(\ell_i+\ell_{i-1})$, inconsistent with $\ell_i\to0$.
Near the tip the hits must be on one arm, since a segment between opposite arms in $x<0$ crosses the excluded negative axis. The same direction argument applies since the tangent extends continuously on each arm and its variation on the tail tends to zero. Toward the tip curvature increases. On each short arc use its increasing turning angle $\phi\in[0,\beta]$ in a suitably oriented frame. The chord is the integral of $e^{i\phi}/\kappa(\phi)$. Pairing $\phi$ and $\beta-\phi$ shows its angle is at most $\beta/2$ since $1/\kappa$ decreases. The terminal grazing angle is thus at least the initial one. Reflection would make these positive angles nondecreasing even though $\beta\to0$. This is impossible.

Consequently a finite end of a maximal interior path is a flight into the tip. Consider the phase points with such a **past** end. Parameterize them by initial polar angle $-\pi<\theta<\pi$ and time $0<t<L(\theta)$ until the next tip, possibly infinite, omitting collision instants. The first flight has length $1+\cos\theta$. This parameterization is injective since the past is unique. It is measurable with measurable inverse, for example by the successive transverse hit maps on finite itineraries. Local flow invariance gives a measure $d\lambda(\theta)\,dt$ in these coordinates. Indeed take section measures on the first flight, first on compact angular intervals with a common short time interval, and transport them through successive transverse boxes. The section measure is supported on finite $L$, since otherwise a positive section mass would give infinite total mass. The reversed argument excludes one-ended paths in the other direction. The complement consists of complete regular trajectories carrying a finite invariant measure. Invariance at fixed times follows by covering each finite flight history by regular flow boxes, identifying reflected states at hits. The sections at any prescribed hit time are null by time disintegration.

There is a uniform positive lower bound on finite excursion lengths. In a small ball only the near-tip arms occur, with $n_y<0$ on the upper one and $n_y>0$ on the lower one. A ray leaving above the axis has increasing $y$ there, with vertical velocity jumping upward at each reflection, so must exit before returning. The lower side follows by reflection in the axis, and the axial flight goes to $(2,0)$. Hence $\lambda$ is finite.

The set of returning angles is **countable**. We give the chord argument, closely related to the convex scattering inequality in [the classical symbolic dynamics analysis, Section 2](https://arxiv.org/pdf/chao-dyn/9511004) and the fixed-end action in [the limaçon analysis, Section 2](https://arxiv.org/pdf/nlin/0104003).
For a flight of length $l$ let $q_i>0$ at its regular endpoints be the absolute normal components. Then
$$
       l^2-l\sum_i q_i/\kappa_i
             = |w_2-w_1|^4/12>0,\qquad w_i=e^{i\theta_i}.
 \tag{12}
$$
A cusp endpoint has $w_i=-1$ and contributes zero to the sum. Indeed with
$p_i=(1+w_i)^2/2,\ c_i n_i=p_i-(1+w_i)/2$,
the term subtracted is $\frac43(c_2n_2-c_1n_1)\cdot(p_2-p_1)$. Expansion using $|w_i|=1$ gives (12).
Vary the wall endpoints in arclength with rates $b_i$, keeping any tip fixed. The second derivative of length is the squared transverse projection of the relative endpoint velocity divided by $l$, minus $\sum_i\kappa_i q_i b_i^2$ by the curvature vectors. Its upper bound is
$$
 \left(l^{-1}\sum_i q_i/\kappa_i-1\right)\sum_i\kappa_i q_i b_i^2
$$
by Cauchy–Schwarz. Thus for any fixed number of hits the total length from tip to tip has negative definite Hessian at a specular critical point. These critical points are isolated in the finite-dimensional space of regular vertices, hence countable by second countability. Taking the union over hit counts proves the claim.

We can now subtract the interior part in (11). On a finite excursion the integral of the derivative is zero since $a$ matches at reflections and vanishes near both ends. On the invariant complete part integrate a difference quotient along the flow. It is bounded by the supremum of the flight derivative because the values match across hits. Thus (11) holds for the boundary part alone. With $s$ oriented arclength, tangent $\tau$, the test $a=f(s)\xi\cdot\tau(s)$ extended normally near the wall has flight derivative $f'(s)$ at each of $\xi=\pm\tau$. The boundary spatial measure is therefore constant times $ds$ on the single open arc. Reversal symmetry gives $b\,ds/2$ per direction, where $b=B/8$. These two directed traversals can be treated as excursions of length 8 for computing endpoint limits.

## 5. Taking a radial trace of the limit

A small ball must be tested on its natural $O(s)$ time scale. Mere absence of a point atom would not justify this. For every regular orbit segment of duration $D_0$ without an interior tip hit,
$$
             |\{t:r(t)<s\}|\le C s(1+D_0) .
 \tag{13}
$$
To see this, let $\eta$ be a radial cutoff equal to one near the tip, supported where $n_x<0$ on the regular wall. Along the segment the sum of $\eta$-weighted jumps of $\xi_x$ is at most $2+C D_0$, by integrating the bounded flight derivative of $\eta\xi_x$. These jumps are nonnegative. Next use
$\eta(r)\,\xi\cdot z/\max(s,r)$. Its flight derivative is at least
$s^{-1}\mathbf1_{r<s}-C$, since the radial unit vector has positive semidefinite derivative outside $r=s$. Its downward jumps are bounded by a constant times the corresponding weighted jumps of $\xi_x$, since $0\le e_r\cdot n=c\le C|n_x|$ there. Integration proves (13). Endpoints at the cusp follow by truncation.

For the invariant complete part, apply (13) on unit time intervals and average against the invariant measure. Each such interval has strictly positive minimum distance from 0 for each complete path. Dominated convergence gives $o(s)$ mass in $r<s$. For the finite excursions the bound divided by $s$ is summable against the section weights since both $\int d\lambda$ and $\int L\,d\lambda$ are finite. For each one only the first and last straight segments contribute as $s\downarrow0$, each with $|dr/dt|=1$. On the two boundary traversals $|dr/ds_{\rm arc}|\to1$ at both ends.

In particular for $f\in C_c^\infty(-\pi,\pi)$ and $g\in C_c^\infty(1,2)$, $g\ge0,\ \int g=1$, we have
$$
 \lim_{\delta\downarrow0}\int \delta^{-1}g(r/\delta)|f(\theta)|^2\,d\mu
                 =2\int |f|^2\,d\lambda .
 \tag{14}
$$
Here reversal identifies the terminal *radial* angles with the initial ones in measure. The boundary disappears because $f$ vanishes close to the ends of the angular interval. By Section 4 the right side is integration against a finite atomic measure.

## 6. No nonzero wavelength profile

Rescale $U_h(Z)=\sqrt h\,u(hZ)$. On every bounded disk (1) bounds both the $L^2$ and Dirichlet integrals by $C R$ for disk radius $R$ and $hR$ small. Compactness up to the tip follows particularly simply in the square-root coordinate. The functions
$$
              W_h(w)=U_h(w^2/2),\qquad
              \Re w>\tfrac{\sqrt h}{2}|w|^2
$$
solve $-\Delta W_h=|w|^2 W_h$ with zero boundary data. Their local gradient norms are bounded by conformal invariance. Local $L^2$ bounds follow by Poincaré on centered balls after zero extension, since they vanish on a half ball. On compact sets the wall flattens smoothly to $\Re w=0$. Standard local elliptic estimates in flattened charts give a subsequence converging smoothly on compact sets up to this wall after identification by the charts. Thus $U_h$ has a limit $U$ on the plane slit along the negative axis, with zero data on both sides. On bounded disks the squared mass and Dirichlet energy converge by change of variables (weight $|w|^2$ for mass and no weight for energy). We prove $U=0$.

Use $v_\infty(R,\theta)=\sqrt R\,U(Re^{i\theta})$, the limit of $v(hR,\theta)$, so
$\int_0^M\|v_\infty(R,\cdot)\|_2^2\,dR\le CM$ for all $M$. For real $f\in C_c^\infty(-\pi,\pi)$, take $r_f>0$ so its support is strictly in $I_r$ whenever $r<r_f$.
Put $w_h(r)=\int f v\,d\theta$ and
$$
 a_h(r)=\tfrac12 e^{-ir/h}(w_h-ih w_h'),\qquad
 w_h''+h^{-2}w_h=-r^{-2}\!\int(f''+f/4)v\,d\theta .
$$
Thus $|a_h'|\le C_f h r^{-2}\|v\|_2$.
By (9) and Cauchy–Schwarz the integral of $\|v\|_2$ over $[s,2s]$ is $O(s)$. Summing dyadically gives
$$
              |a_h(r)-a_h(hM)|\le C_f/M,\qquad hM\le r<r_f ,
 \tag{15}
$$
reducing $r_f$ if needed.
At every fixed $M>0$, $a_h(hM)$ converges to the analogous amplitude $a_\infty(M)$ of $v_\infty$ with parameter 1. Passing to the limit between two fixed radii in (15) shows $a_\infty(M)\to a(f)$ as $M\to\infty$. It also shows $a_h(r)\to a(f)$ uniformly on compact subintervals of $(0,r_f)$, by first keeping $M$ fixed and then sending it to infinity.

Two bounds on this real-linear, complex-valued functional are incompatible unless it vanishes.

* Since $\int f v_\infty\,d\theta=2\Re(e^{iR}a_\infty(R))$, the mean square of this projection over $[M,2M]$ tends to $2|a(f)|^2$. Cauchy–Schwarz and the bound for $v_\infty$ give
  $2|a(f)|^2\le C\|f\|_{L^2(d\theta)}^2$.
* At fixed sufficiently small $\delta$, integrate $w_h^2$ against $\delta^{-1}g(r/\delta)\,dr$. The limit is $2|a(f)|^2$ by uniform amplitude convergence and averaging the exponentials $e^{\pm 2ir/h}$. On the other hand,
  $w_h^2\le 2\pi\int |f|^2 v^2\,d\theta$.
  Take $h\to0$, then $\delta\downarrow0$, and use (14). This gives
  $$
                    2|a(f)|^2\le4\pi\int |f|^2\,d\lambda .
  \tag{16}
  $$
For any fixed such $f$, multiply it by smooth cutoffs between zero and one vanishing on the first $n$ atoms of $\lambda$, with the removed neighborhoods of total angular length tending to zero. The first bound implies convergence of the functional to $a(f)$, while (16) makes the limit zero. The same reasoning handles finite or empty atomic support.

Finally the vanishing limiting mean square extends to all real $L^2$ angular tests by approximation and the uniform averaged norm bound. In particular each sine coefficient $p_k$ of $v_\infty$ in the complete Dirichlet basis $\sin(k(\theta+\pi)/2)$, $k\ge1$, satisfies
$$
              p_k''+p_k=(k^2-1)p_k/(4R^2).
$$
A nonzero solution has positive limiting mean square. Indeed $|(p_k^2+(p_k')^2)'|\le C_k R^{-2}(p_k^2+(p_k')^2)$ on $R\ge1$, so the energy stays bounded above and away from zero. The derivative of $e^{-iR}(p_k-i p_k')$ is integrable, giving a nonzero limiting amplitude and the asserted positive mean square. This contradiction gives $U=0$.

Every candidate subsequence has such a further subsequence. The compactness with convergence of energy proves the $o(h)$ claim of Section 1. In particular $h C_h\to0$ by convergence of the lifted first derivative at zero. This proof uses neither a diffraction expansion for the wave kernel nor a spectral averaging assumption.

## 7. All horizontal moments at the tip

Fix an odd positive integer $m$ and $Q=(hD_x)^m$.
Choose a smooth nonincreasing $\chi$ on $[0,\infty)$, one up to 1 and zero from 2 onwards. For fixed small $\delta$ and $2h<\delta$ use
$\psi=\chi(r/\delta)-\chi(r/h)$.
Since $Q$ commutes with $P$, Green's formula yields
$$
 \frac1h\int\bar u[P,\psi]Q u\,dz
             =\int\psi (Q u)h\partial_n\bar u\,ds .
 \tag{17}
$$
There is no tip term, because $\psi$ vanishes there. The right side is $O_m(\sqrt\delta)$ by (10), Cauchy–Schwarz on each dyadic annulus, and summing the geometric series from $h$ to $2\delta$. For the inner derivative of the cutoff on the left, each volume norm of a fixed scaled jet on $h<r<2h$ is $o(\sqrt h)$ by Section 6 and the scaled elliptic estimates. The operator $[P,\chi(r/h)]/h$ is $O(1/h)$ in scaled first derivatives there. Hence the inner term tends to zero. The outer term at fixed $\delta$ tends to
$$
       -2i\int \delta^{-1}\chi'(r/\delta)(\xi\cdot e_r)\xi_x^m\,d\mu
$$
by the polynomial moments of Section 3. Its absolute value is at most $C_m\sqrt\delta$.

Define
$$
                \sigma=(\cos\theta)_*\lambda+b\,\delta_{-1}.
$$
For each outgoing leg the integral without $-2i$ tends to $-q^m$ per unit time density as $\delta\to0$, since $\int\chi'=-1$. On the terminal leg the radial direction is outward but the velocity is inward, so the contribution is $+(-q_{\rm end})^m=-q_{\rm end}^m$, with $q_{\rm end}$ the horizontal component of the outward radial unit vector there. The boundary traversals have the same limits with $q=q_{\rm end}=-1$, since their outgoing tangents at the tip point left and their incoming tangents point right. Section 5 justifies summation and removal of the complete regular part. Reversal symmetry thus gives
$$
                     \int q^m\,d\sigma(q)=0
                  \quad(m=1,3,5,\ldots).
$$
Continuous odd functions on $[-1,1]$ are uniformly approximated by odd polynomials by antisymmetrizing polynomial approximations. This proves (3).

## 8. Consequences for scars

Reflection across the horizontal axis preserves the table. Thus, up to this reflection, $q\in(-1,1]$ determines a unique outgoing ray from the tip. Define $J(q)$ on the returning directions by taking the horizontal component of the outward radial vector at the terminal end. Include $J(-1)=-1$ for the gliding path. Reversing paths shows $J^2=1$, and by reversal symmetry $J_*\sigma=\sigma$. By (3) the map $q\mapsto-J(q)$ permutes the positive atoms preserving their weights. Every such orbit is finite by finiteness of $\sigma$, proving the periodic-chain assertion. In particular a nonclosing chain or a missing required return forces zero weight. The identification of mirror images here makes no parity assumption about the eigenfunctions.

Only the axial excursion starts with $q=1$. Its length is 4, since the regular end is a normal hit and the path retraces. All interior phase points with horizontal velocity on the open axis lie on this excursion. Only gliding contributes at $q=-1$. Thus (3) gives $A/4=B/8$, proving (2) by $A+B\le1$. In particular no limit can consist entirely of gliding mass or entirely of the axial path. If the projected interior measure charges no part of the open axis, there is no loss of mass to the boundary.

There is also a way to measure the entire boundary loss using the interior spatial projection $m$ of $\mu|_{\Omega\times S^1}$. In fact
$$
 \lim_{s\downarrow0}\frac{m(\{r<s\})}{s}=2\lambda((-\pi,\pi)),\qquad
 B=4\lim_{s\downarrow0}\frac1s\int_{r<s}\frac{x}{r}\,dm.
 \tag{18}
$$
For the first limit use (13) and the two radial ends of each excursion. For the second apply the same argument with multiplier $x/r$, obtaining $2\int\cos\theta\,d\lambda=2b$ before multiplication by 4, by (3). These are limits of the spatial measure after the high-energy limit. In particular $m(\{r<s\})=o(s)$ is equivalent to having only the complete regular component with full mass one. In the forward direction the first limit removes all finite excursions and (2) removes the boundary. The converse follows from Section 5.

Set $d=1/\sqrt2$. The wall points at $\pm\pi/4$ are $((1+d)d,\pm(1+d)d)$. Reflection of the initial unit vector $(d,d)$ at the upper point gives $(0,-1)$ by (5), and symmetry and reversal give the final reflection. The vertical chord is inside the domain, since at fixed $x>0$ the condition $r^2-r<x$ holds between the two boundary heights. The triangle is an excursion, **singular at the tip**, with length
$$
                    l_\triangle=2(1+d)+2(1+d)d=3+2\sqrt2.
$$
Its two orientations are precisely the paths with $q=d$, so
$\sigma(\{d\})=T/l_\triangle$. The matched outgoing paths at $q=-d$ must have this same total time density. If they do not return their weight is zero. Otherwise their length is greater than 1258 by Section 9. These paths and the triangular ones are disjoint in directed phase space by uniqueness of the past tip. If $T>0$ this gives
$$
                      1>T+(1258/l_\triangle)T .
$$
For $T=0$ the desired bound is automatic. Since $215(3+2\sqrt2)<1258$, (4) follows. No long-time semiclassical approximation for a number of bounces depending on $h$ is required.

## 9. A finite certificate for the companion trajectory

The calculation in `verify_all.py` proves a lower bound for the first-return length **if finite**, starting at the tip with velocity $(-d,d)$. Reflection in the horizontal axis covers the other sign. The initial length is $r=1-d$, and the first hit is $p=r(-d,d)$. All subsequent formulas refer to exact real quantities enclosed by the intervals.

The polynomial wall equation and an outward normal at a regular hit are
$$
 H(x,y)=(x^2+y^2-x)^2-(x^2+y^2)=0,\qquad
 N=\nabla H/2=(2r-1)p-r e_x,\quad |N|^2=2r^3 .
$$
For $r>0$ the alternative branch $r^2-x=-r$ is impossible since $x\le r$. Also $H<0$ is exactly the interior there. At an incoming hit with velocity $v_-$ check $v_-\cdot N>0$ and use
$v=v_--(v_-\cdot N)N/r^3$. This preserves unit speed identically. Write
$$
 a=p\cdot v,\quad b=2a-v_x,\qquad H(p+tv)=tF(t),\quad
 F(t)=t^3+2b t^2+(b^2+2r-1)t+2(rb-a).
$$
At the next root update $p\gets p+tv,\ r\gets r+t(t+b)$, the last expression being the new $|p|^2-x$ using the old data.

For a proposed dyadic bracket $[l,u]$ the verifier proves $0<l,\ F(0)<0,\ F(l)<0<F(u)$, and, with $A_0=2b,\ B_0=b^2+2r-1$,
$$
      \frac{F(t)-F(l)}{t-l}=t^2+p_0t+q_0>0\quad (0\le t\le l),
 \qquad p_0=l+A_0,\quad q_0=l p_0+B_0.
$$
The quotient is extended by continuity at $l$. For the quadratic the code uses its value at 0 if increasing, at $l$ if decreasing, or $4q_0-p_0^2>0$ otherwise. Thus $F(t)<0$ all the way to $l$. The bracket contains the first positive root, even if uniqueness inside the bracket is left unchecked. Positivity of the updated $r$ excludes a tip hit. At each subsequent reflection transversality is certified anew. The last endpoint needs only positive radius. These inclusions prove the enclosures inductively. The approximate Newton computation merely proposes a bracket and has no authority in a sign decision.

The script uses integers in units $2^{-8192}$, flooring lower and ceiling upper endpoints of products and quotients, starting with integer square root bounds for $d$. The initial leg plus 672 successive flights has length in $(1258,1259)$. The verifier additionally checks algebraic identities and rejects deliberately corrupted controls. The analytic statements are proved above by hand. The program certifies only the finite calculation.

## 10. Scope and dependencies

The argument uses standard Sobolev approximation, local elliptic estimates and smooth regularity for Dirichlet problems, one-dimensional Hardy and Poincaré inequalities, elementary measure disintegration in flow boxes, Fourier approximation and positivity, and the usual interior semiclassical compactness and elliptic calculus (see [semiclassical analysis notes, Chapters 4–5](https://math.mit.edu/classes/18.157/S2012/semiclassicalEvansZworski.pdf)). Section 3 supplies the regular-wall transport argument. Sections 2 and 6–7 treat the singular point. The proof needs no unproved assumption on the distribution of eigenvalues, level spacing, generic simplicity, or chaotic mixing. The classical chord property and the idea of cusp excursions are prior work. Related [edge diffraction analysis](https://arxiv.org/abs/chao-dyn/9509005) addresses spectral traces. The [quantum ergodicity survey](https://arxiv.org/abs/2606.12098) discusses density-one convergence and the larger uniqueness question.

The new claims proposed here concern individual subsequential limits. The theorem permits invariant singular measures on complete regular trajectories, including unstable periodic ones. It also leaves room for the paired axial and boundary mass and for other periodic chains. It neither realizes such a limit nor proves that all these weights vanish. In particular the triangular path uses the cusp, so (4) cannot be read as a bound for all smooth periodic orbits. The full question of [Physics Commons PC-4737](https://openrsi.foundation/openrsi-physics/commons/p/PC-004737/) remains open in this work.
