# A two-rate test of inverse-temperature viscosity in a clean Coulomb sheet

**Partial Result for [Physics Commons PC-13505](https://openrsi.foundation/openrsi-physics/commons/p/PC-013505/)**

## 1. What is determined

At a common hydrodynamic matching wave number $\Lambda$ let $\eta_b(T)=\rho\nu(T)$, where $\rho=mn$ is mass per area. Let $\eta(q,s,T)$ denote the transverse momentum memory viscosity, probed at wave vector $(q,0)$ and positive Laplace rate $s$. Its arguments matter even in a perfectly clean system.

I obtain a temperature law for a **difference of intrinsic viscosities**. It applies at fixed density in a normal, isotropic, Galilean liquid with unscreened instantaneous $1/r$ repulsion, in particular if such a liquid exists at $E_F^*\ll T\ll\Omega_P$ and meets the hydrodynamic assumptions below. Use units $k_B=\hbar=1$. Write $c\sqrt k$ for the long-wave plasmon frequency and $Dk^2$ for its *energy* linewidth. Set

$$
s_P(q)=(c q D^{1/4}/2)^{4/5}.
$$

In the range $\nu q^2,Dq^2\ll s_2<s_1\ll s_P(q)$, the leading fluctuation contribution gives

$$
\boxed{\quad
\frac{\eta(q,s_2,T)-\eta(q,s_1,T)}{\log(s_1/s_2)}
\simeq \frac{\rho T}{32\pi\eta_b(T)} .
\quad} \tag{1}
$$

Section 4 specifies the limit for the quadratic calculation. Sections 5–9 give nonlinear bounds, their additional hypotheses and two finite examples. The mechanism is dephasing of oppositely propagating plasmons. The shear pair still relaxes diffusively over a range where the plasmon pair has lost its logarithmic rate dependence. In particular, if $\eta_b=C/T$ the predicted slope is $T^2\rho/(32\pi C)$. A $C/T^2$ input gives a cubic slope. No measurement of resistivity or of bulk viscosity is used.

There are three levels of conclusion.

1. In the quadratic hydrodynamic calculation I derive the Coulomb crossover function, a spatial logarithm with a different weight from the temporal one, and two ways of eliminating the plasmon linewidth.
2. For a specified class of **nonlinear** stationary fluctuating hydrodynamics I bound the error of that calculation and prove a lower bound growing as $\log\log(1/s)$ at $q=0$ for *every* fixed positive fluctuation strength. Two finite examples separate the temperature hypotheses with bounds uniform over the allowed nonlinear terms.
3. The hydrodynamic reduction of the microscopic quantum system, especially the nonlinear closure, is an assumption. I do not derive $\eta_b(T)$ or establish the existence of a liquid throughout the window. The examples are predictions for specified parameters. No sample data are fitted.

### Relation to existing results

The [posing paper, §III.3.2, Eq. (22)](https://arxiv.org/pdf/cond-mat/0510422) motivates the inverse law. The [hole-system measurements, discussion of Fig. 4(c)](https://arxiv.org/pdf/2105.06502) span the degeneracy crossover. They do not select an exponent deep in this window.

A logarithmic plasmon correction in a clean 2D electron liquid was already estimated in [cond-mat/0102219, Eqs. (9)–(11)](https://arxiv.org/pdf/cond-mat/0102219). See also [arXiv:2306.13534, Eqs. (32)–(33)](https://arxiv.org/pdf/2306.13534) for a kinetic calculation with intrinsic conductivity, which changes the infrared damping. A neutral-fluid temporal logarithm is familiar from [arXiv:1209.1006, Eq. (37)](https://arxiv.org/pdf/1209.1006). Related rigorous work includes a [lattice gas viscosity bound](https://arxiv.org/abs/math/0505090) and a [weak coupling limit for incompressible fluctuating hydrodynamics](https://arxiv.org/abs/2512.04567). These references give context. The claims here concern the finite-$q$ charged crossover, rate subtraction and its error control with dispersive modes present.

## 2. Matching assumptions and the stress vertex

Adopt a square of side $L$, periodic boundary conditions, wave vectors $2\pi\mathbb Z^2/L$ with $0<|\mathbf k|\le\Lambda$, and Fourier synthesis $L^{-1}\sum_{\mathbf k}f_{\mathbf k}e^{i\mathbf k\cdot\mathbf x}$. Fix the zero modes. Write $k=|\mathbf k|$, $p=|\mathbf p|$, $\mathbf k+\mathbf p=\mathbf q$. Both legs of every sum must be retained. Take $L\to\infty$ before small rate or wave number limits unless a finite box is specified.

Assume there is a common long-wave band where local equilibrium holds, frequencies and damping rates are small compared with both $T$ and the microscopic equilibration rate, retardation and screening by gates are negligible, and momentum is conserved. This can be a very narrow band. Only the retained collective modes use classical thermal fluctuations. Suppress additional slow order, spin, thermal and other modes in the minimal model. We discuss robustness of the leading term in §4. Treat the coefficients as matched at $\Lambda$, positive, spatially local and independent of $q,s$ there. Assume no dissipative charge conductivity relative to mass flow. None of these assumptions follows just from large $r_s$.

Write $U_k=u_0/k$, $u_0>0$, for the density interaction with neutralizing background. In the leading long-wave energy use $|\mathbf g|^2/(2\rho)$ for momentum density $\mathbf g$ and $U_k|\delta n|^2/2$ for charge fluctuations. Normalize

$$
z_{\mathbf k}=(\mathbf v_{\mathbf k},X_{\mathbf k})
=\left(\mathbf g_{\mathbf k}/\sqrt{\rho T},\sqrt{U_k/T}\,\delta n_{\mathbf k}\right).
$$

Use centered Gaussian equilibrium with $z_{-\mathbf k}=\overline z_{\mathbf k}$ and $\langle z_{\mathbf k}z_{\mathbf p}^t\rangle=\mathbf1_{\mathbf k=-\mathbf p}I_3$. Continuity and the linear force $-n\nabla(U*\delta n)$ give the reversible coupling $-ic\sqrt k$ between $v_L=\hat{\mathbf k}\cdot\mathbf v$ and $X$, with $c^2=n^2u_0/\rho$. Denote the transverse unit vector by $\mathbf t_{\mathbf k}=(-k_y,k_x)/k$. Use the orthonormal polarizations

$$
e_0(\mathbf k)=(\mathbf t_{\mathbf k},0),\qquad
e_\pm(\mathbf k)=(\hat{\mathbf k},\pm1)/\sqrt2 ,
\quad \omega_a(k)=a c\sqrt k,\quad
d_0=\nu,\quad d_\pm=D/2. \tag{2}
$$

Here and below $a=0,\pm1$. For the diagonal damped model the positive-time propagator in channel $a$ is $\exp[-d_a k^2 t-i\omega_a(k)t]$. Its noise maintains the equilibrium covariance above. Damping both oscillator quadratures equally is a secular approximation. The ordinary continuity equation with damping only on longitudinal momentum gives the same singular quadratic answer, as shown below. We allow $D\ge\nu$ as for local shear plus nonnegative bulk damping. The leading integrals only require $D>0$.

The quadratic flux into transverse momentum is fixed by momentum convection and the electric force. Convection gives $g_xg_y/\rho$ to this order. The transverse part of $-\delta n\nabla(U*\delta n)$ is, after symmetrizing,

$$
-\frac{i}{2L}\sum_{\mathbf k+\mathbf p=\mathbf q}
(k_y U_k+p_y U_p)\,\delta n_{\mathbf k}\delta n_{\mathbf p}.
$$

Divide by $-iqT$ to obtain the electric part of the normalized shear stress. Isotropic local pressure drops out. Thus, with colons denoting subtraction of Gaussian contractions,

$$
F_q=\frac1L\sum_{\mathbf k+\mathbf p=\mathbf q}
:z_{\mathbf k}^{\,t} B(\mathbf k,\mathbf p)z_{\mathbf p}:,\qquad
B=\begin{pmatrix}0&1/2&0\\1/2&0&0\\0&0&b\end{pmatrix},
\quad b=\frac{k_y(p-k)}{2q\sqrt{kp}} . \tag{3}
$$

At $q=0$ take the directed limit $b=-k_x k_y/(2k^2)$. This is also the uniform shear derivative of the interaction energy, since $k U'_k/U_k=-1$. The inequalities $|p-k|\le q$ and $|k_y|\le\min(k,p)$ imply $|b|\le1/2$ and $\|B\|_F^2\le3/4$. The electric sign and the factor $1/2$ affect the leading logarithm.

## 3. Pair calculation

Define $H(a,w)=a/(a^2+w^2)$ for $a>0$ and $I_L$ by

$$
I_L(q,s)=\frac2{L^2}\sum_{\mathbf k+\mathbf p=\mathbf q}\sum_{a,b'=0,\pm1}
|e_a(\mathbf k)^t B e_{b'}(\mathbf p)|^2
H\big(s+d_a k^2+d_{b'}p^2,\omega_a(k)+\omega_{b'}(p)\big). \tag{4}
$$

For independent linear modes, the real Laplace transform of $\langle F_q(t)\overline{F_q(0)}\rangle$ is (4). Indeed the two cross pairings coincide, the propagators multiply, and integrating a damped cosine gives $H$. The Gaussian pairing rule follows by differentiating the Gaussian exponential moment generating function. The dynamic viscosity correction is $T I_L$, because each physical stress supplies $T$ and the equilibrium response divides by $T$. Section 5 also derives this normalization from the transverse propagator. At finite $q$ the stress in the memory formula is evolved orthogonally to the linear modes. Using the unprojected stress of the full nonlinear dynamics at finite $q$ would include the shear pole itself.

For $s>0$ the continuum $I$ is the Riemann limit with $L^{-2}\sum\to\int d^2\mathbf k/(2\pi)^2$. The exceptional points at zero leg length have zero measure. At $q=0$, put $u=\cos\theta\sin\theta$ for the angle of $\mathbf k$. The transverse-transverse (TT) matrix element has magnitude $|u|$. Opposite plasmon signs give $(-u+u/2)/2=-u/4$ for each of two pairs. Including both Wick contractions the slow weights are $2u^2$ and $u^2/4$, of angular means $1/4$ and $1/32$. The factor of four reduction of the plasmon weight relative to omitting electric stress is essential. Mixed pairs and equal plasmon signs oscillate at order $\sqrt k$ at $q=0$.

## 4. The two scales

**Crossover theorem.** For fixed $c,\nu,D,\Lambda>0$, $s\downarrow0$, $q\downarrow0$ with $q^2/s\to0$ in fixed units (including $q=0$), set

$$
z=\frac{c q D^{1/4}}{2s^{5/4}},\qquad
\Phi(z)=\int_0^\infty \frac{y\,dy}{1+y^2}
\left\langle 8u^2\,\frac{z^2\cos^2\theta}
 {y(1+y^2)^2+z^2\cos^2\theta}\right\rangle_\theta .
$$

Then, with the same finite constant $C_f$ for every such path,

$$
I(q,s)=\frac1{32\pi\nu}\log\frac{2\nu\Lambda^2}{s}
+\frac1{128\pi D}\log\frac{D\Lambda^2}{s}
-\frac1{64\pi D}\Phi(z)+C_f+o(1). \tag{5}
$$

In the diagonal model $C_f$ is the integral of the fast pairs at $q=s=0$. In particular,

$$
\Phi(z)=\frac{3\pi}{32}z^2+o(z^2)\quad(z\to0),\qquad
\Phi(z)=\frac25\left(\log z+\frac14-\log2\right)+o(1)
\quad(z\to\infty). \tag{6}
$$

**Proof.** Use the midpoint $\mathbf l=\mathbf k-\mathbf q/2$, $r=|\mathbf l|$, and measure $\theta$ from the $x$ axis. The disk $r<2q$ costs $O(q^2/s)$ by (3)–(4). The moving outer edge costs $O(q)$. On $r\ge2q$, both legs are comparable to $r$. The TT and opposite-sign weights differ from their zero-$q$ values by $O(q/r)$ uniformly, using
$p-k=-2rq\cos\theta/(k+p)$. The pair damping rates are $2\nu(r^2+q^2/4)$ and $D(r^2+q^2/4)$. The exact opposite-sign difference obeys

$$
c(\sqrt k-\sqrt p)
=\frac{2crq\cos\theta}{(k+p)(\sqrt k+\sqrt p)}
=\frac{cq\cos\theta}{2\sqrt r}\big(1+O(q/r)\big). \tag{7}
$$

The multiplicative form also controls nearly perpendicular directions. The logarithmic derivatives of $H$ with respect to $a$ and $|w|$ have absolute value at most one and two respectively, with continuous interpretation at $w=0$. Replacing weights, dampings and difference frequency by their leading expressions costs at most a constant times $q\int_0^\Lambda dr/(s+\mathrm{const}\,r^2)=O(q/\sqrt s)$. Extending the replaced integrals back to zero costs $O(q^2/s)$. Fast terms on $r\ge2q$ are dominated by $\mathrm{const}/\sqrt r$ by $H(a,w)\le1/(2|w|)$, and converge by dominated convergence.

TT now integrates directly. The slow plasmon integral at zero mismatch is $(128\pi D)^{-1}\log(1+D\Lambda^2/s)$. Subtract the amount lost to mismatch, substitute $r=\sqrt{s/D}\,y$, and obtain (5). Extending the loss integral to infinity costs $O(q^2)$, since beyond $\Lambda$ its radial integrand is bounded by $\mathrm{const}\,q^2/r^6$. This proves (5) even when $z$ is unbounded.

For small $z$, divide the integrand by $z^2$ and dominate by $8u^2\cos^2\theta/(1+y^2)^3$. Its angular numerator averages to $1/2$ and the radial integral of $(1+y^2)^{-3}$ is $3\pi/16$ by $y=\tan v$. For large $z$, put $R=(z|\cos\theta|)^{2/5}$. At fixed angle the radial integral without $8u^2$ is

$$
J(R)=\int_0^\infty\frac{y\,dy}{1+y^2}
\frac{1}{1+y(1+y^2)^2/R^5}.
$$

Subtract $\frac12\log(1+R^2)$, the same integral with the last factor replaced by $\mathbf1_{y<R}$. With $y=Rt$ the difference tends to
$\int_0^\infty[(1+t^5)^{-1}-\mathbf1_{t<1}]\,dt/t=0$
by inversion $t\mapsto1/t$. For $R\ge1$ the integrand of the difference is bounded by $4$ on $(0,1)$ and $t^{-6}$ above one. For $R<1$, $0\le J(R)\le J(1)$. Hence $J(R)-\log R$ for $z\ge1$ is dominated by a constant plus $|\log|\cos\theta||$, which is integrable. Finally $8u^2=1-\cos4\theta$, and its weighted mean of $\log|\cos\theta|$ is $1/4-\log2$. To see this, expand $\Re\log(1+a e^{2i\theta})$ for $0<a<1$, keep only the constant and fourth harmonic after subtracting $\log2$, and let $a\uparrow1$. The identity $|1+a e^{2i\theta}|^2=(1-a)^2+4a\cos^2\theta$ provides an integrable logarithmic majorant for $a\ge1/2$. This proves (6).

**Rate subtraction.** For two rates obeying the stated limits with $s_2<s_1\ll s_P$, the $\log s$ in the plasmon term cancels by (6), so

$$
I(q,s_2)-I(q,s_1)=\frac{\log(s_1/s_2)}{32\pi\nu}+o(1).
\tag{8}
$$

This holds even at a fixed ratio greater than one. The ambiguity of an additive matching constant drops out. One may use $q=\Lambda\epsilon$, $s_i=s_0\epsilon^{a_i}$, $4/5<a_1<a_2<2$, with fixed $s_0>0$. The logarithmic interval then grows.

**A second elimination.** With $A$ the coefficient of $\log(1/s)$ at $q=0$ and $B_s$ the coefficient of $\log(1/q)$ at $s=0$ in $T I$ (fixed reference units),

$$
A=\frac{T}{32\pi\nu}+\frac{T}{128\pi D},\qquad
B_s=\frac{T}{16\pi\nu}+\frac{T}{160\pi D},\qquad
5B_s-4A=\frac{3T}{16\pi\nu}. \tag{9}
$$

For the static limit, the small disk above costs $O(1)$ since $k^2+p^2\ge q^2/2$, and the replacement error outside it is $O(q\int_{2q}^\Lambda dr/r^2)=O(1)$. TT integrates from $2q$ to $\Lambda$. For the plasmon part one can use the replaced plasmon integral with $s=q^2$ in fixed units, at cost $O(1)$ by integrating $\mathrm{const}\,q^2 r^{-4}$ against $r\,dr$ outside that disk and bounding the added core. Inserting (6) gives the stated $1/160$. Thus a common infrared cutoff for both pairs would give the wrong spatial coefficient.

**Robustness at quadratic order.** For the continuity-preserving linear oscillator use the drift on $(v_L,X)$
$$
\begin{pmatrix}-Dk^2&-ic\sqrt k\\-ic\sqrt k&0\end{pmatrix}.
$$
Its poles are $-Dk^2/2\pm i\sqrt{c^2 k-D^2k^4/4}$. For small $k$ their projectors differ from (2)'s by $O(k^{3/2})$ by subtracting the other pole and dividing by the pole gap. The derivative of the positive frequency is $c/(2\sqrt k)(1+O(k^3))$. The latter relative estimate passes to differences by integrating the derivative between the two radii. These changes contribute a common finite constant and $o(1)$ to (5), as follows.

More generally assume changes of pole residues and relative dampings of order $O(k^\alpha)$ for some $\alpha>0$, the same relative bound on frequency derivatives, and continuous bounded behavior away from zero with positive damping. On $r\ge2q$ the difference of the slow integrands has an integrable radial majorant $\mathrm{const}\,r^{\alpha-1}dr$. This also covers complex residues since $|(a+iw)^{-1}|\le1/a$ and relative perturbations of $a,w$ give an $O(r^\alpha/a)$ change. The small disk still vanishes for (5). Pointwise convergence and the previous fast bound prove the claim. A regular local addition to $U_k$ with bounded derivative gives $O(k)$ relative corrections to the restoring force. Additional diffusive fields are harmless for this argument if their extra pair residues in shear vanish with a positive power and dampings are bounded below by a positive constant times $k^2$. Away from zero an oscillator pole collision causes no singularity, because the matrix pair resolvent at $s=0$ is invertible on that compact set by stability even when a matrix is defective. This paragraph does not transfer the nonlinear bounds to a model with degenerate noise.

**Integral certificate.** With $\alpha=z^2/[y(1+y^2)^2]$, the angular average of $8u^2/(1+\alpha\cos^2\theta)$ is $4/(1+\sqrt{1+\alpha})^2$. Indeed the unweighted reciprocal averages to $1/\sqrt{1+\alpha}$ by tangent substitution, then divide the numerator polynomial by the denominator. Put $v=1/(1+y^2)$. The integral becomes
$$
\Phi(z)=\int_0^1\frac{f(\alpha)}{2v}\,dv,\qquad
\alpha=z^2v^{5/2}/\sqrt{1-v},\qquad
f(\alpha)=1-\frac4{(1+\sqrt{1+\alpha})^2}.
$$
Both $\alpha$ and $f$ increase, with $f\le\alpha/2$ by the angular form. The verifier bounds the factors separately on 8192 cells, using $f\le\alpha/2$ in the first, $f\le1$ at the last endpoint, and integer square roots for directed rounding. It gives $0.12909550\le\Phi(1)\le0.12920735$.

## 5. An error bound with nonlinear feedback

A divergent coefficient in (5) alone would not justify taking the small-rate limit of the full viscosity. Here is a class of closures in which the leading calculation has a rigorous error estimate. This section uses the **diagonal damping in (2)**. It imposes a particular Gaussian equilibrium and allows freedom in the quadratic drift of the longitudinal and charge variables. In particular it does not impose exact microscopic charge continuity on those variables.

### Model and definition of response

Use the Gaussian $L^2$ space of the finite box in §2. Let $-S+J$ be the Ornstein–Uhlenbeck generator with propagator (2), $S$ the positive damping operator and $J$ the skew rotation. In real orthonormal Gaussian coordinates $S=\sum_i d_i k_i^2(-\partial_i^2+x_i\partial_i)$, where $d_i$ is the damping coefficient of that coordinate. $J$ rotates the longitudinal and charge quadratures. On a normal ordered product of $j$ variables (a Hermite polynomial of degree $j$), the rates and frequencies add. This follows by applying the Gaussian transition operator to $\exp(t\cdot x-|t|^2/2)$ and comparing powers of the auxiliary vector $t$. In particular $S$ and $J$ commute.

Add a drift $g\mathcal A$, $g=\sqrt{T/\rho}$, where $\mathcal A$ is the first derivative along a real translation-invariant quadratic vector field. The component at wave vector $\mathbf h$ has the form

$$
\mathcal A z_{\mathbf h,i}=\frac1L\sum_{\mathbf a+\mathbf b=\mathbf h}
\sum_{j,l} C^i_{jl}(\mathbf h;\mathbf a,\mathbf b) z_{\mathbf a,j}z_{\mathbf b,l}.
\tag{10}
$$

Assume the following properties.

* The tensor is symmetric under joint interchange of its input legs. It preserves the real field condition, is equivariant under reflections of the square, and satisfies $\sum_{i,j,l}|C^i_{jl}|^2\le 4h^2$ for each split.
* Its transverse projection is exactly $-ih F_h$ in axes aligned with $\mathbf h$, as in (3). Here the projection is of the vector field in (10), before multiplying by $g$.
* The field preserves the quadratic energy $\sum|z|^2$. Its ordinary divergence vanishes since differentiating an output with respect to that mode would require a zero mode in the other input (take the trace in complexified coordinates). Hence $\mathcal A$ is skew by Gaussian integration by parts.

These restrictions define a class, with no perturbative truncation in $g$. Here is an explicit completion showing the class is nonempty. For a triad of nonzero wave vectors $\mathbf k_i$ summing to zero, evaluate each cyclic energy coefficient by contracting the output at $-\mathbf k_i$ with the leg at $\mathbf k_i$. Use real unit polarizations $T,L,X$ on the three legs, the first two transverse and longitudinal velocities. For a $T$ leg the coefficient divided by $i=\sqrt{-1}$ is prescribed. With leg index $a$ and other indices $b,d$ it is, on velocity inputs,

$$
P_a=\tfrac12\left[(\mathbf t_a\cdot\mathbf v_b)(\mathbf k_a\cdot\mathbf v_d)
+(\mathbf t_a\cdot\mathbf v_d)(\mathbf k_a\cdot\mathbf v_b)\right].
$$

On two $X$ inputs it is $-(\mathbf t_a\cdot\mathbf k_b)(k_d-k_b)/(2\sqrt{k_b k_d})$ by (3), and on one $X$ it is zero. Here $\mathbf v_b$ denotes the chosen unit velocity polarization. For three $T$ legs the sum vanishes, since the terms with factor $\mathbf t_a\cdot\mathbf t_b$ contain $(\mathbf k_a+\mathbf k_b)\cdot\mathbf t_d=0$. Otherwise set on every non-$T$ leg

$$
P_a=-\frac{k_a}{\sum_{j\ \mathrm{non}\text{-}T} k_j}\sum_{j\ T}P_j .
$$

The cyclic sum is zero. This defines a tensor by multilinearity. The prescription uses orthogonal projections and radii, so it is reflection equivariant, independent of axis sign conventions, and real as a field because the coefficient in Cartesian coordinates is imaginary and odd under simultaneous wave-vector reversal. For one $T$ leg its contribution has magnitude at most $k_T/2$ by (3)'s operator norm. By the triangle inequality each other leg receives at most half its own radius. For two $T$ legs and a longitudinal leg $a$, the sum of the two prescribed pieces has magnitude at most $3k_a/2$. Indeed the two cross terms use $\mathbf k_b\cdot\mathbf t_d=-\mathbf k_a\cdot\mathbf t_d$ and the terms with $\mathbf t_b\cdot\mathbf t_d$ combine into $-\mathbf k_a\cdot\mathbf v_a$, all with factor $1/2$. For two $T$ legs and an $X$ all pieces vanish. At fixed output the squared tensor norm divided by $h^2$ is bounded by $3/4$ for transverse output, $9/4$ for $L$ on two $T$ inputs, and $4(1/2)^2$ for the ordered mixed inputs $TL,LT$ into $L$ and $TX,XT$ into $X$. Their sum is four. This completion is a device for preserving equilibrium. Its longitudinal terms are not derived microscopic forces.

Write $Q$ for removal of constants and all linear coordinates, $K=Q\mathcal A Q$, $M=s+S$ and
$$
R_g=(M-J-gK)^{-1}\quad\text{on }Q,\qquad
I_g(q,s)=\Re\langle F_q,R_g F_q\rangle,\qquad
\eta(q,s,T)=\rho\nu+T I_g(q,s).
\tag{11}
$$
Box dependence of $I_g$ is implicit. At $q=0$ (11) is the uniform Green–Kubo prescription with local contribution $\rho\nu$. At $q>0$ it also has a direct meaning. Let $G(q,s)$ be the Laplace transform of the normalized transverse momentum autocorrelation under the full generator. Translation invariance and reflection of $y$ isolate that component in the linear block. Its drift into $Q$ is $-igqF_q$ and the opposite block is minus its adjoint. Block elimination in $s+S-J-g\mathcal A$ gives
$$
\eta(q,s,T)=\frac{\rho}{q^2}\Re\big[G(q,s)^{-1}-s\big].
\tag{12}
$$
This is a response accessible in principle from a small transverse velocity grating. Only in a system with the assumed regression of the initial velocity perturbation can one use a measured relaxation in place of the normalized correlation. The two positive Laplace rates set exponential time weights on the relaxation data.

### Resolvent justification and external mathematical inputs

All the estimates below can first be read as finite matrix statements by projecting on Hermite degrees through any $m\ge3$. For clarity, the following gives an operator justification without a degree cutoff. Besides elementary calculus, Hilbert space inequalities, Gaussian identities and dominated convergence, the external mathematical results used here are the following standard theorems.

* Interior elliptic regularity for a smooth uniformly elliptic second-order operator implies a distributional solution with smooth right hand side is smooth locally.
* The contraction semigroup theorem (Lumer–Phillips) says a densely defined closed dissipative operator with $s$ minus the operator onto for some $s>0$ generates a strongly continuous contraction semigroup. Its resolvent at $s>0$ is the Laplace transform of the semigroup.

In a finite box with a finite spatial cutoff and $d=\min(\nu,D/2)>0$, diffusion is strictly elliptic in the independent real variables. Start with the linear span of smooth compactly supported functions and polynomials. For the full generator $H=-S+J+g\mathcal A$, and also for the block diagonal compression to $Q$ and its complement, the real part of $\langle f,(s-H)f\rangle$ is $\|M^{1/2}f\|^2$. The compression subtracts a bounded skew finite rank operator, since $\mathcal A$ of a linear coordinate is quadratic. Formal adjoints on the same domain give closability.

To see that the range is dense, an orthogonal annihilator solves the formal adjoint equation in distributions, with a smooth finite rank term in the compressed case. Gaussian density is smooth and positive. By the stated elliptic theorem the annihilator $w$ is smooth. Test with $\chi_R^2 w$ using radial cutoffs equal to one on $|x|\le R$, zero on $|x|\ge2R$ and with gradient $O(1/R)$. The skew differential fields annihilate $\chi_R$ by energy conservation, and the bounded skew term has real pairing tending to zero as $\chi_R^2 w\to w$. Integrating the symmetric part by parts and absorbing half the gradient square gives
$s\|\chi_R w\|^2\le O(R^{-2})\|w\|^2+o(1)$
with box-dependent constant. Thus $w=0$. The range of the closure is closed by the $s\|f\|$ lower bound, hence onto. Both skew signs work, so adjoint resolvents have the reversed skew signs. The energy identity extends by graph closure, and the semigroup theorem justifies the Laplace formulas. Stationary Gaussian inner products suffice for the definition of $G$. Equivalently the finite-dimensional diffusion has linear damping, constant noise and an energy-tangent polynomial drift, for which the radial energy estimate prevents explosion. No infinite-volume stochastic existence theorem is assumed here.

### Error theorem

Let $N=\lfloor L\Lambda/(2\pi)\rfloor\ge1$. A uniform, deliberately loose, bound is
$$
0\le I_g,\qquad
|I_g-I_L|\le \delta_L I_L,\qquad
\delta_L=16\frac{g^2}{d^2}(2+\log N). \tag{13}
$$
For a thermodynamic estimate at fixed $s>0$ one may use
$$
\limsup_{L\to\infty}|I_g-I_L|
\le 16\frac{g^2}{d^2}\log(1+2d\Lambda^2/s)\, I(q,s).
\tag{14}
$$
In such limits take allowed wave vectors converging to the desired one along the $x$ axis. These inequalities do not require the nonlinear thermodynamic limit to exist.

**Proof.** For any forcing $h$ the energy identity gives
$$
\|M^{1/2}R_g h\|^2=\Re\langle h,R_g h\rangle
\le\|M^{-1/2}h\|^2.
$$
The inequality uses Cauchy–Schwarz in the $M$ norm. In particular $0\le I_g\le\|M^{-1/2}F_q\|^2$. At $g=0$, both $R_0 F_q$ and $R_0^* F_q$ have squared $M$ norm $I_L$, and are quadratic. $K$ takes a centered quadratic to a pure cubic Hermite polynomial because $Q$ removes its linear terms. Iterating the resolvent identity once on each side gives
$$
R_g=R_0+gR_0 K R_0+g^2 R_0 K R_g K R_0
$$
in the pairing with $F_q$, moving the left $K$ by skewness. This identity requires applying $K$ only to the two polynomial test functions. The middle pairing vanishes by parity. Thus the error is bounded by $g^2$ times the product of the two norms $\|M^{-1/2}K R_0^{(*)}F_q\|$.

Write any centered quadratic as $f=\sum_{\mathbf k,\mathbf l}:z_{\mathbf k}^t f_{\mathbf k\mathbf l} z_{\mathbf l}:$ with symmetric joint kernel, including normalization in $f$. Its squared norm is $2\sum\|f_{\mathbf k\mathbf l}\|_F^2$. Differentiating either slot gives a factor two. The squared Gaussian norm of a degree-$j$ Wick polynomial equals $j!$ times the squared norm of its symmetric kernel. To see this, differentiate the expectation of two normal ordered exponentials, $\exp(t\cdot u)$ in real coordinates. Each permutation is one cross pairing and a unitary change to complex Fourier coordinates preserves the norm. Taking the cubic Wick norm gives $3!$ times the squared norm of the symmetrized kernel, bounded by the unsymmetrized one since the weight $s+d(a^2+b^2+l^2)$ is permutation invariant. Using (10) and Cauchy–Schwarz on the substituted index gives

$$
\|M^{-1/2}Kf\|^2
\le 96\sum_{\mathbf k,\mathbf l} k^2\|f_{\mathbf k\mathbf l}\|_F^2
W_L(\mathbf k,l),\quad
W_L=\frac1{L^2}\sum_{\mathbf a+\mathbf b=\mathbf k}
\frac1{s+d(a^2+b^2+l^2)}. \tag{15}
$$

For (13) drop everything in the denominator except $da^2$. Shells of lattice maximum norm $j$ contain $8j$ points, so $W_L\le2(1+\log N)/(\pi^2 d)$. In the resulting sum symmetry replaces $k^2$ by $(k^2+l^2)/2$, while $\|M^{1/2}f\|^2\ge2d\sum(k^2+l^2)\|f_{\mathbf k\mathbf l}\|_F^2$. Thus the squared norm ratio is at most $48(1+\log N)/(\pi^2d^2)$, smaller than the bound used in (13).

For (14) use $a^2+b^2\ge a^2/2+k^2/4$ and enlarge the sum to all $\mathbf a$ in the disk. At fixed $s>0$ this radial Riemann sum differs uniformly from the integral by $o(1)$, by uniform smoothness on the closed disk and a boundary strip of vanishing area. Hence
$$
W_L\le \frac1{2\pi d}\log\left(1+\frac{2d\Lambda^2}{s+d(k^2+l^2)}\right)+o(1). \tag{16}
$$
Here the exact upper integral has fraction $(d\Lambda^2/2)/(s+d k^2/4+d l^2)$, bounded by the displayed fraction. Using symmetry as before and $12/\pi<16$ proves (14).

Consequently (1) is controlled for the nonlinear class in a joint weak-fluctuation, long-wave limit. For the powers $a_i$ following (8), with $c,\nu,D,\Lambda,s_0$ fixed, an error $o(1)$ in the slope divided by $T$ follows if $(g/d)^2|\log\epsilon|\to0$ after the box limit. For a fixed rate ratio along power-law paths one sufficient condition is $(g/d)^2|\log\epsilon|^2\to0$. Indeed (14) bounds the error in the difference by the sum of the two bounds and $I=O(|\log\epsilon|)$. These are parameter limits of the closure. There is no assertion that $T/(\rho d^2)$ is small in every semiquantum liquid.

## 6. Uniform viscosity beyond the small-correction regime

**Lower bound.** At $q=0$ in the nonlinear class, set $a_0=d+2\nu$, $b_0=24g^2/(\pi d)$. For $0<s<d\Lambda^2$ and $g>0$,
$$
\begin{split}
\liminf_{L\to\infty} I_g(0,s)&\ge
\frac1{16\pi b_0}
\log\frac{a_0+b_0\log(2d\Lambda^2/s)}{a_0+b_0\log 2},\\
\limsup_{L\to\infty} I_g(0,s)&\le
\frac3{16\pi d}\log(1+2d\Lambda^2/s).
\end{split} \tag{17}
$$
The lower bound on the *dynamic* viscosity increment has prefactor $T/(16\pi b_0)=\rho d/384$. In this class a finite, rate-independent uniform dc viscosity cannot be obtained by sending $s$ to zero after the thermodynamic limit. The bounds leave the precise divergence rate undetermined.

**Proof.** Take $w=R_g F_0$. For any real centered test quadratic $f$,
$$
2\langle F_0,f\rangle=
2\langle M^{1/2}w,M^{1/2}f+M^{-1/2}(J+gK)f\rangle.
$$
Bound twice the product by the sum of squared norms. In the second squared norm the cross term vanishes by skewness. Restrict $f$ to TT pairs so that $Jf=0$. This gives
$$
I_g\ge2\langle F_0,f\rangle-\|M^{1/2}f\|^2-g^2\|M^{-1/2}Kf\|^2 .
$$
On opposite legs of equal radius $r$, the cost per squared Hermite norm element is bounded above by
$$
m(r)=s+2\nu r^2+b_0 r^2\log(1+2d\Lambda^2/(s+2dr^2))
$$
up to a uniform $o(1)$ for fixed $s$, by (15)–(16) and the quadratic norm factor two. Choose the TT kernel of $F_0$ divided by $m(r)$ on $\sqrt{s/d}\le r\le\Lambda$ and zero elsewhere. Its norm stays bounded at fixed $s$, and the annular Riemann sum tends to the integral. Thus
$$
\liminf I_g\ge\frac1{8\pi}\int_{\sqrt{s/d}}^\Lambda \frac{r\,dr}{m(r)}
\ge\frac1{8\pi}\int_{\sqrt{s/d}}^\Lambda
\frac{dr}{r[a_0+b_0\log(2\Lambda^2/r^2)]}.
$$
Here the weight $1/4$ is the TT angular mean and the last step uses $s\le dr^2$ and $r\le\Lambda$. Integrating proves the first line of (17). For the second, use $\|M^{-1/2}F_0\|^2$, total weight at most $3/2$, and damping at least $2dr^2$.

This argument does not extrapolate (5) into a regime where its error exceeds the leading term. Its test field is insensitive to the arbitrarily rapid reversible plasma rotation. In contrast, the control of the cubic cost in (15) uses positive symmetric dissipation on **all** coordinates.

## 7. Certified finite prediction and a restriction on a temperature law

Here is a separate finite theorem, using no small-$q$ approximation, continuum integral, or unbounded logarithm. In dimensionless units choose

$$
L=2\pi,\quad \Lambda=32,\quad q=1,\quad c=10^6,\quad
s_2=4,\quad s_1=64,\quad T_0/\rho=10^{-6},\quad
\nu(T_0)=1,\quad D(T)\ge\nu(T).
$$

For example, use the fundamental wave number as wave number unit and $\nu(T_0)$ as diffusivity unit. Then $c$ in the table of inputs is the ratio of the fundamental plasmon frequency to the fundamental shear decay rate, and $T_0/\rho$ is in units of $\nu(T_0)^2$. A large $c$ is natural at sufficiently long wavelength for a $\sqrt k$ plasmon, while the small fluctuation strength is a separate assumption. These numbers are selected to exhibit a resolvable mathematical separation in the inequalities, with no claim that these parameters have been measured together. The two temperatures are to be in a common liquid window for the electronic interpretation.

Let $\Delta(T)=\eta(1,4,T)-\eta(1,64,T)$. For **any** allowed nonlinear completion, even with different $D$ at the two temperatures, the following outer bounds hold.

| Temperature | Input $\nu$ | $\Delta(T)/T$ | $\Delta(T)/\Delta(T_0)$ |
|---|---|---|---|
| $T_0$ | $1$ | $[0.0232,0.0237]$ | $1$ |
| $2T_0$ | $[0.499,0.501]$ | $[0.0488,0.0506]$ | $[4.11,4.37]$ |
| $2T_0$ | $1/4$ | $[0.0976,0.1050]$ | $[8.23,9.06]$ |

**No simultaneous exact inverse law at the two rates.** Even if $\nu(2T_0)$ is arbitrary, assume the *observed* viscosity at $s=64$ halves on doubling temperature. Then
$$
\eta(1,4,2T_0)-\tfrac12\eta(1,4,T_0)>0.085\, T_0
\tag{18}
$$
in the diffusivity units above. Indeed $0\le I_g(1,64)\le (3/2)(65)^2/(4\pi^2\,64)<3$ by the energy bound and counting all lattice points in the enclosing square. By (11),
$$
\nu(2T_0)=1/2+10^{-6}\big[I_g(1,64;T_0)/2-2 I_g(1,64;2T_0)\big],
$$
placing it within the middle row. Subtract the assumed identity from the left of (18) and apply $2(0.0488)-(0.0237)/2>0.085$. This obstruction concerns an exact law at two scales. Its guaranteed discrepancy is only $8.5\times10^{-8}$ of $\rho\nu(T_0)$, so it cannot exclude an accurate approximate inverse law. Measuring small differences to this precision could be difficult.

**Reproduction of the bounds.** For $\mathbf k=(x,y)$ put $r=x^2+y^2$ and $t=(1-x)^2+y^2$ in this paragraph only. Enumerate all $0<r,t\le32^2$, giving 3142 ordered pairs. The TT part of (4) is exactly
$$
P_s(v)=\frac1{4\pi^2}\sum_{x,y}
\frac{y^2(2x-1)^2}{2rt}\frac1{s+v(r+t)},\qquad v=\nu.
$$
The numerator follows by applying the velocity block of (3) to the two transverse unit vectors. Both $P_s$ and $P_4-P_{64}$ are decreasing in $v$ by inspection of each term after subtraction.

All other frequency magnitudes are at least $1/h_x$, where
$$
h_x=\frac{4\cdot182}{c|2x-1|}.
$$
Indeed $r-t=2x-1$ is odd and
$|r^{1/4}-t^{1/4}|=|r-t|/[(\sqrt r+\sqrt t)(r^{1/4}+t^{1/4})]$
with denominator at most $4(32)^{3/2}\le4\cdot182$. Mixed and equal-sign frequencies have magnitude at least $c$. Since $H\le1/(2|w|)$ and $|\partial_a H|\le1/w^2$, the non-TT terms in one rate and in the absolute difference are bounded respectively by
$$
U=\frac{3}{8\pi^2}\sum h_x/2<0.0045,\qquad
V_*=\frac{3}{8\pi^2}\sum 60 h_x^2<0.000184 .
$$
The $3/2$ used here includes both Wick contractions. In particular no assumption on a small bulk viscosity enters. From (13), $d\ge v/2$ and $\log32<4$, an absolute error for approximating $\Delta/T$ by $P_4-P_{64}$ on $v\in[v_-,v_+]$ is
$$
V_*+\frac{96g^2}{(v_-/2)^2}
\left[P_4(v_-)+P_{64}(v_-)+2U\right].
\tag{19}
$$
The verifier evaluates the endpoint sums and (19) using fractions. Dividing the doubled rows by the baseline and multiplying by two gives the raw ratios. This finite theorem exploits the gap for an odd external Fourier index. An even index can have zero-frequency opposite-sign pairs and requires a separate bound.

## 8. Finite test with the linear continuity equation

One can avoid the secular damping approximation altogether for the finite prediction. Replace the symmetric damping of the two oscillator coordinates by $D k^2$ on longitudinal velocity and **zero** on charge, as in §4. Keep $J$ and the nonlinear class of §5. More generally, let the two damping coefficients be nonnegative and sum to $D$. Retain independent noise with twice each damping rate as its variance per time. Take $\nu\le D\le2\nu$, independently at the two temperatures. This extension includes exact linear continuity. Its nonlinear charge drift is still a closure.

Keep §7's parameters except increase $T_0/\rho$ by a factor of 100 to $10^{-4}$. In the same order as the rows of §7 the bounds on $\Delta/T$ become
$$
[0.0228,0.0236],\qquad [0.0453,0.0503],\qquad [0.085,0.103].
$$
Hence the raw ratio for the inverse input is below $4.5$ and that for the inverse-square input is above $7.2$. Under the assumption of exact halving at rate 64, the left side of (18) exceeds $0.078\, T_0$. The calibration argument still works because $6\times10^{-4}<0.001$.

**Operator detail for zero damping.** The range argument in §5 also works with nonnegative symmetric damping. In place of elliptic regularity, convolve the distributional adjoint equation locally in the real coordinates with a smooth compactly supported mollifier of radius $\epsilon$. Its second-order coefficients are constant. For a smooth first-order coefficient $a$ the commutator of mollification with $a\partial_j$ tends to zero in local Lebesgue $L^2$. Indeed its kernel up to overall sign is
$$
(a(x)-a(y))\partial_j\varphi_\epsilon(x-y)
+\varphi_\epsilon(x-y)\partial_j a(y).
$$
On a compact set the local operator norms are uniformly bounded by the integrable convolution majorant $C(|x-y||\nabla\varphi_\epsilon|+|\varphi_\epsilon|)$ with uniformly bounded integral. Convergence on smooth functions and density prove the assertion. The formal adjoint equation in Gaussian coordinates has these same smooth coefficients, and its finite rank term is a fixed polynomial forcing. Thus the cutoff estimate holds first at fixed $R$ on the mollified equation with error tending to zero, since Gaussian and Lebesgue norms are equivalent on each compact set. Passing first $\epsilon\to0$ and then $R\to\infty$ proves density of the range. The $s>0$ energy identity is unchanged.

**Proof of the finite bounds.** With $B'=J+gK$, the energy identity gives a useful pair of inequalities for polynomial tests $u,h$ in $Q$,
$$
\begin{split}
 I_g &\ge 2\Re\langle F_q,u\rangle-\|M^{1/2}u\|^2-\|M^{-1/2} B'u\|^2,\\
 I_g &\le \|M^{-1/2}(F_q+B'h)\|^2+\|M^{1/2}h\|^2 .
\end{split}
$$
The first is §6 before choosing the test. For the second use $w=R_g F_q$, giving
$I_g=\Re(\langle F_q+B'h,w\rangle+\langle h,Mw-F_q\rangle)$.
Apply twice-product bounded by sum of squares to the pairing of $M^{1/2}w$ with $M^{-1/2}(F_q+B'h)+M^{1/2}h$ and cancel the cross term. Both tests are valid also for complex Fourier modes by taking real parts.

Let $F_T$ be the TT projection of (3). Take $u=M^{-1}F_T$ and choose $h$ on its orthogonal complement in the quadratic sector by $Jh=-(F_q-F_T)$. The latter inverse exists on the indicated pairs by the odd-index gap. $M$ preserves TT, $Ju=0$, and $Kh$ is cubic. Hence the common leading piece is $P_s$, with only $g^2\|M^{-1/2}Ku\|^2$ to subtract for the lower bound and $\|M^{1/2}h\|^2+g^2\|M^{-1/2}Kh\|^2$ to add for the upper.

Use §7's $r,t,h_x$. Write $\mathcal S f=(4\pi^2)^{-1}\sum_{x,y}f(x,y)$ over the ordered pairs, $n_* =65^2/(4\pi^2)$, and put
$$
A_{xy}=\frac{y(1-2x)}{2\sqrt{rt}},\qquad
Z_{xy}=A_{xy}^2 h_x^2+3/(2c^2).
$$
The longitudinal velocity matrix element is $A_{xy}$, and the electric element is $A_{xy}\sqrt{kp}/(k+p)$, with $k=\sqrt r,p=\sqrt t$. The opposite-sign weight including Wick factors is their squared difference, at most $A_{xy}^2$. Every other non-TT frequency has magnitude at least $c$. Thus the squared norm of $h$ per ordered pair, with measure $\mathcal S$, is at most $Z_{xy}$.

The following costs give the claimed certificate.
$$
\begin{split}
B_s' &=48 n_*\,\mathcal S\frac{2r A_{xy}^2}{(s+v_-(r+t))^2(s+v_- t)},\\
H_s' &=\mathcal S [s+2v_+(r+t)]Z_{xy},\qquad
K_s'=48n_*\,\mathcal S(r Z_{xy}/s),\\
P_s(v)-g^2 B_s' &\le I_g(q,s)\le P_s(v)+H_s'+g^2 K_s'.
\end{split}\tag{20}
$$
Indeed the unsubstituted leg in $Ku$ remains transverse and supplies at least $v_-t$ damping. For $Kh$ retain only $s$. The argument of (15) applies before symmetrization with these lower bounds on the actual three-leg eigenvalue, since the full weight is symmetric in the mode-component pairs. The count of splits per area is at most $n_*$, and the 96 becomes 48 per squared quadratic norm because of the factor two in that norm. For $h$ the bound on $M$ uses the maximum damping of $2v_+$ on each leg. Subtract the upper bound at rate 64 from the lower at 4 and conversely, using monotonicity of the TT difference. The verifier performs these sums with outward bounds on $\pi$.

## 9. A lower bound with undamped charge

There is a way to keep the divergence result even though the estimate (15) loses control of large wave numbers on charge legs. It suffices to correct the test polynomial of §6 by one cubic. This section uses the longitudinal drift of §4 with no symmetric charge damping, $D\ge\nu>0$, and the following two restrictions on (10). Longitudinal output has only velocity-velocity inputs. Charge output has only velocity-charge inputs. The explicit completion in §5 meets both restrictions.

**Theorem.** For $q=0$, $0<s<\nu\Lambda^2$ and $g>0$ the lower bound in (17) holds with $d$ replaced by $\nu$ and $a_0,b_0$ replaced by
$$
a_1=3\nu+\frac{48g^2\Lambda^3}{c^2}
\left(\nu+3D+\frac{384g^2}{\nu}\right),
\qquad
b_1=\frac{96g^2}{\pi\nu}.
\tag{21}
$$
In particular the dynamic increment has a lower bound with prefactor $\rho\nu/1536$ times a double logarithm asymptotically. This is a one-sided statement.

**Proof.** Use a real TT test quadratic $f$ at zero total wave vector, with scalar ordered kernel $f_{\mathbf k}$ in the transverse basis, so $\|f\|^2=2\sum|f_{\mathbf k}|^2$. The cubic $Kf$ splits one leg $\mathbf k=\mathbf a+\mathbf b$ and leaves $\mathbf l=-\mathbf k$ transverse. It contains three velocities or one transverse velocity and two charges. Keep the ordered, unsymmetrized kernel with factor $2f_{\mathbf k}/L$ from differentiation, as in (15). Denote its charge-charge coefficient by $R_{\mathbf k,\mathbf a,\mathbf b}$, so $|R|\le 2|f_{\mathbf k}|k/(2L)$ by (3).

For each of these terms designate the larger charge leg by $\mathbf a$ (interchange the two input slots if needed, with any fixed tie rule preserving simultaneous inversion). In the **same ordered slots** replace $X_{\mathbf a}$ by $v_{L,\mathbf a}$ and multiply $R$ by $-1/(-ic\sqrt a)$. Let $h$ be the resulting Wick cubic. Then $Jh$ cancels the two-charge term exactly, since $Jv_{L,\mathbf a}=-ic\sqrt a\,X_{\mathbf a}$. Its only other term, from $JX_{\mathbf b}$, is a three-velocity term of amplitude at most $|R|$ because $b\le a$. This construction uses no division by the difference of two plasma frequencies. All operations preserve the real field condition, or equivalently one may take real parts at the end.

Set $E=6\sum |R|^2/(c^2\max(a,b))$ over the original ordered splits. Keeping slots means that the choice of which one to rotate introduces no multiplicity in this norm. Before symmetrization the squared Wick norm of the constructed kernel is $E$. The following estimates use $\Gamma=L^{-2}\#\{\text{retained wave vectors}\}\le\Lambda^2$. Indeed the square count gives $\Gamma\le9\Lambda^2/(4\pi^2)$ for $N\ge1$. By the same square shells as in (15), $L^{-2}\sum_{\mathbf a}1/a\le 2\Lambda/\pi^2$. In particular
$$
\|h\|^2\le E\le\frac{96\Lambda}{c^2}\sum k^2|f_{\mathbf k}|^2,\qquad
\|M^{1/2}h\|^2\le (s+3D\Lambda^2)E.
$$
The residual $Kf+Jh$ has velocities only. Its squared $M^{-1/2}$ norm is at most
$$
384\sum k^2 |f_{\mathbf k}|^2 W_L(\mathbf k,k)\quad(d=\nu).
$$
In fact (15)'s bound of 96 applies separately to the original velocity part and the converted part, and squaring their sum costs at most twice the sum of squares. The damping weight for these velocities is at least $s+\nu(a^2+b^2+k^2)$.

We also need
$$
\|M^{-1/2}Kh\|^2\le384\,\Gamma E/\nu. \tag{22}
$$
Here are the details of this estimate. $Kh$ has degrees four and two, with the constant removed. In degree four differentiate the ordered $T_{\mathbf l}v_{L,\mathbf a}X_{\mathbf b}$ kernel in each slot. A split of the transverse slot leaves longitudinal velocity at radius $a$, and $k^2\le4a^2$. A split of the charge slot also leaves this velocity and $b^2\le a^2$. A split of the longitudinal slot produces two velocities whose squared radii sum to at least $a^2/2$. Thus the squared radius of the differentiated slot divided by the new damping is bounded respectively by $4/\nu,1/\nu,2/\nu$. For each fixed ordered slot and its two new ordered input labels the original wave vector is their sum. Cauchy–Schwarz over the original component uses the tensor bound $4$ times the squared radius. The weight is the actual symmetric four-leg damping, so projecting onto symmetric kernels can only decrease the norm. Counting at most $\Gamma L^2$ splits, with $L^{-2}$ from (10), gives the degree-four bound
$$
\frac{3\cdot4!\cdot4\cdot(4+1+2)}{3!}\,\frac{\Gamma E}{\nu}
=336\,\frac{\Gamma E}{\nu}.
$$
Here the factor three is for the square of the sum over original slots. In applying the slot estimates one may retain the original order for the two charge indices. For each kernel entry the three radius ratios sum to at most seven irrespective of which slot was designated.

For degree two, pair by skewness against a zero-total-wave-vector quadratic $\chi$. Only its velocity-charge part contributes, since $K$ acting on two velocities or two charges has even charge count and $h$ has one charge. Wick contractions preserve this parity. On a velocity-charge pair of radii $k,k$ the damping is at least $\nu k^2$. The unweighted version of (15) gives
$\|K\chi_{VX}\|^2\le96\Gamma\sum k^2\|\chi_{VX,\mathbf k}\|_F^2\le48\Gamma\|M^{1/2}\chi\|^2/\nu$.
Thus $|\langle Kh,\chi\rangle|^2\le48\Gamma E\|M^{1/2}\chi\|^2/\nu$. Duality and orthogonality of Hermite degrees prove (22).

Now use $u=f+g h$ in §8's lower inequality. The linear gain is unchanged. The $M$ costs add by orthogonality. Also $B'u=g(Kf+Jh)+g^2Kh$ since $Jf=0$, and the two terms have opposite polynomial parity. Using (16) with $d=\nu$ for the first term and (22) for the second, the cost per squared TT norm element on $\sqrt{s/\nu}\le k\le\Lambda$ is at most
$$
k^2\,[a_1+b_1\log(2\Lambda^2/k^2)]+o(1)
$$
uniformly at fixed $s$. In this computation $s+2\nu k^2\le3\nu k^2$, and the factor 384 in the residual bound is divided by the quadratic norm factor two and by $2\pi\nu$ from (16). Choose the TT projection of $F_0$ divided by the displayed leading cost on this annulus and zero outside. The same integral as in §6 proves (21)'s lower bound.

The restrictions on the nonlinear charge and longitudinal outputs matter in (22). Even this extension implements the exact continuity equation only at linear order. A theory of the microscopic system would have to handle its true equilibrium measure and the relation between mass current and density beyond linear order.

## 10. Scope of the computer check and unresolved physics

The verifier uses integers and rational interval endpoints. Bounds on $\pi$ follow by tangent addition and alternating arctangent series for $\pi/4=4\arctan(1/5)-\arctan(1/239)$ (both sides are in the first quadrant). It verifies angular factors, tests the cyclic completion on exact triads and compares a Cartesian pair propagator inversion with the spectral decomposition on rational mode examples. It encloses $\Phi(1)$ and exhausts the finite pair set for §§7–8 under the nonlinear bounds. The verifier also checks the variational inequalities on finite matrices and the cancellation and norm factors of §9. The negative controls change tensor signs, multiplicity, dispersion, linewidth, conservation, projection or input scales. Sample algebra tests are cross-checks. The proofs of the general inequalities and limits are analytic.

The substantive remaining gap is microscopic matching. A quantum stress calculation would have to supply the temperature dependence of the matching coefficient or data for (12), control any other slow channels and establish a hydrodynamic band. There is no derivation here of the equal-quadrature nonlinear dynamics from a Coulomb Hamiltonian. In particular the lower bounds in §§6 and 9 do not establish divergence for that Hamiltonian. Nor is $\Omega_P$ a gap for 2D plasmons. The long-wave modes used here have energies much smaller than $\Omega_P$ and can be thermally occupied even when particle-scale motion is quantum. The separation in (1) specifies what to measure, and (13)–(22) say what is controlled in the closure. Selecting the actual semiquantum exponent remains open.
