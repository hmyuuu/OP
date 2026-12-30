# Angular energy in local limits of individual surface eigenfunctions

**Partial Result for [PC-4736](https://openrsi.foundation/openrsi-physics/commons/p/PC-004736/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What is proved

Let $M$ be a smooth closed connected Riemannian **surface**, $m=dV_g/\mathrm{area}(M)$, and let $u=u_n$ be any real sequence with
$$
 -h^2\Delta_g u=u,\qquad \int u^2\,dm=1,\qquad h=\lambda_n^{-1/2}\longrightarrow0 .
$$
Write $F_n(y)=u(\exp_x(he y))$, with $x\sim m$ and $e$ a Haar orthonormal frame at $x$. We retain $x,e$ in the joint law. All field limits are in $C^\infty_{\rm loc}(\mathbb R^2)$. The target $B$ is the centered stationary Gaussian law of variance one with spectral measure uniform probability on the unit circle. Section 8 returns to the specific open patches and fixed frames of the question.

The main result is an unconditional constraint on how much the directional spectrum of the field can fluctuate from one translation-ergodic component to another. It includes the case of unbounded fourth moments and singular semiclassical measures. It yields a scalar test for fourth-order Gaussian statistics of the *weak limits*, and a first-order prediction criterion for the remaining distributional question. We do not prove that the tests always pass.

### 1.1. A statistic on the actual modes

Write $H=(0,\pi)$, $v(t)=(\cos t,\sin t)$ and divide $H$ into $N$ equal intervals $I_j$. Ignore grid points in angular integrals. Use dyadic $N$. For a trigonometric polynomial $b=\sum b_k e^{ikt}$ put
$$
 D_b F=\sum_{k\ge0} b_k(-i\partial_1+\partial_2)^kF(0)
          +\sum_{k<0} b_k(-i\partial_1-\partial_2)^{-k}F(0).
$$
On $\exp(iy\cdot v(t))$ this gives $b(t)$. Let $P_L$ multiply the circle Fourier coefficients by $(1-|k|/(L+1))_+$. Extend interval indicators by zero to the rest of the circle. Define
$$
 Z_{I,L}=\sqrt2\, D_{P_L{\bf1}_I}F,\qquad
 A_N(F)=\prod_{j=1}^N(1+|Z_{I_j,N^3}|^2)^{-1}.
 \tag{1}
$$
Only a finite jet is needed at each stage, and $0<A_N\le1$. The high order is convenient for an error bound. No uniform high-order elliptic estimate as $N$ varies is assumed. Take frequency to infinity **first**.

**Theorem A (defect formula).** On every closed surface, for any subsequential joint field limit with field marginal $P$, there is a random finite positive measure $S$ on $H$, the energy measure conditional on translation-invariant information. Set $T=S(H)$ and list its atom masses as $a_\ell$ (counting the atoms separately in each realization of $S$). Then $\mathbb E T\le1$ and
$$
 \lim_{N\to\infty}\mathbb E_P A_N
 =\mathbb E\!\left[e^{-T}\prod_\ell\frac{e^{a_\ell}}{1+a_\ell}\right]
 =:e^{-1}+\delta(P),\qquad \delta(P)\ge0 .
 \tag{2}
$$
Equality holds precisely when $T=1$ a.s. and $S$ is a.s. atomless. The following stronger off-diagonal bound underlies the result. Write the absolutely continuous part **in the base** of any simultaneously extracted semiclassical measure as $dm(x)\,\sigma_x(dv)$, retaining unnormalized fiber masses. In the frame $e$ set $\nu=2(e^{-1}_*\sigma_x)|_H$, identifying covectors with vectors. For almost every $(x,e)$,
$$
 \mathbb E[S\mid x,e]\le\nu,\qquad
 \mathbb E[(S\otimes S)|_{s\ne t}\mid x,e]\le
                 (\nu\otimes\nu)|_{s\ne t}.
 \tag{3}
$$
No estimate on the diagonal is presumed. In particular, if the sequence is microlocally equidistributed, $\nu=dt/\pi$ and
$$
 \left|\mathbb E_P A_N-e^{-1}-\delta(P)\right|\le 8/N .
 \tag{4}
$$
Thus (4) applies, for example, to every field limit along a quantum ergodic subsequence. Section 6 gives quantitative bounds on spectral fluctuations and truncated fourth moments in terms of $\delta(P)$.

**A fourth-moment consequence without a moment assumption.** Along any microlocally equidistributed sequence, every weak limit admits a stationary decomposition into its diffuse spectral part $F_c$ and its individual plane waves, as specified in §4.2. Writing $T_c$ for the diffuse energy, we have
$$
  3(\mathbb E T_c)^2\le\mathbb E F_c(0)^4\le 3,\qquad
  \mathbb E F(0)^4=\tfrac32\mathbb E\sum_\ell a_\ell^2+R,\qquad 0\le R\le3
  \tag{4a}
$$
in the extended nonnegative reals. Thus an infinite fourth moment of a weak limit in this setting must be carried by the individual plane waves. If they are absent and the field retains unit second moment, one gets the Gaussian moments through degree four. The bound applies in particular to weak limits along a density-one subsequence of any real orthonormal eigenbasis in the question, rescaled to our normalization.

**Theorem B (rigidity).** Suppose the geodesic flow is Anosov, in particular if $K<0$. Then
$$
 \liminf_{N\to\infty}\liminf_{n\to\infty}\mathbb E A_N(F_n)\ \ge e^{-1}.
 \tag{5}
$$
In fact (5) holds on all closed surfaces. If
$$
 \liminf_{N\to\infty}\limsup_{n\to\infty}\mathbb E A_N(F_n)=e^{-1},
 \tag{6}
$$
then the entire sequence is microlocally equidistributed. In every joint limit, $S=dt/\pi$ almost surely. **Every patch limit has all mixed moments through degree four of $B$**, at any points and with any fixed derivatives. This holds even conditionally on the invariant information in the corresponding joint law. Conversely, agreement through degree four in every patch limit implies (6), with a limit in $N$.

An unconditional consequence independent of (6) is that **any translation-ergodic Haar-frame limit** on any closed surface has the Gaussian moments through degree four at its own variance $\tau\in[0,1]$. Finiteness of its fourth moment is part of the conclusion. In particular there is no need to assume bounded fourth moments of the modes in transferring an ergodic limit to this conclusion. Neither conclusion about weak limits asserts convergence of the untruncated numerical fourth moments of the modes.

**Theorem C (the remaining test).** In the setting of Theorem B, the convergence asked for on the surface is equivalent to (6) together with the following tests. Take any dyadic partition of $H$ into equal intervals, any index $j$, and rational complex $c_k$ for $k<j$. Require
$$
 \lim_{L\to\infty}\limsup_{n\to\infty}
 \left|\mathbb E\left[
 Z_{I_j,L}(F_n)\exp\left(i\operatorname{Re}
              \sum_{k<j}c_k Z_{I_k,L}(F_n)\right)\right]\right|=0.
 \tag{7}
$$
Only the first power of the new increment occurs. It suffices to take its **real part in place of the increment**, keeping the complex exponential. There are no target joint densities in these tests. Under (6) the analogous prediction tests against polynomials of degree at most three already vanish in the limiting law. Section 7 proves how prediction against the bounded exponentials determines the full law.

### 1.2. Main steps

An angular product supported away from parallel directions has a trace estimate at almost every basepoint. We obtain this even for singular projections by a second rescaling at Lebesgue points. Then differences of two frequencies in a semicircle uniquely encode the ordered pair, away from the diagonal. This makes the cross terms orthogonal. The part they miss is exactly the invariant random energy. Comparing that energy with the semiclassical measure proves (3). The distinction between these two measures is essential. A uniformly random direction of a single plane wave has uniform mean spectrum and a completely atomic spectrum in each translation-ergodic component.

## 2. Limits and angular variables

We give details of the analytic inputs to distinguish the two passages to a limit. Use standard semiclassical symbolic composition with a remainder of order $h$, elliptic localization including at fiber infinity, and defect measure extraction (see *Semiclassical Analysis*, GSM 138, Chapters 4, 5 and 14, and [this survey, §§1–2](https://arxiv.org/pdf/2103.08093)). With $D=-i\partial$, an operator with symbol $b$ acts to leading order on a local oscillation of covector $\xi$ by $b(x,\xi)$. We use compact frequency cutoffs equal to one near the shell throughout. By the equation these can be inserted on interior patches with errors $O(h^\infty)$ in every fixed smooth norm. The usual commutator with the equation gives invariance of the semiclassical probability $\mu$ by the unit geodesic flow, and reality gives antipodal symmetry. Decompose by the base projection as
$$
                  \mu=dm(x)\,\sigma_x+\mu_s,
       \qquad \pi_*\mu_s\perp m .
$$
Thus $\int\sigma_x(S_x^*M)\,dm\le1$. There is no assumed square integrability of these masses.

Interior elliptic estimates for the rescaled metrics give
$\|F_n\|_{C^k(B_R)}^2\le C_{k,R}\int_{B_{R+1}}|F_n|^2$
for fixed $R,k$ and all large $n$. Haar sampling makes every fixed endpoint uniform by invariance of Liouville measure. This proves tightness by Markov's inequality and diagonal compact embedding, and gives bounded second moments of each fixed jet. All limits satisfy $-\Delta F=F$. The frame bundle with its uniform probability is denoted by $(\mathcal E,\beta)$. In a joint limit disintegrate as $\beta(dx\,de)P_{x,e}(dF)$.

Almost every $P_{x,e}$ is stationary. Indeed, for fixed $w$ move the frame to $\exp_x(he w)$ by parallel transport. This is a measure-preserving change of frame by geodesic flow and uniform choice of the transverse vector. It changes the frame variable by $o(1)$ and gives the change of rescaled coordinates $y\mapsto y+w+o(1)$ smoothly on compact sets. Tightness justifies the replacement against bounded continuous tests. Disintegrate first for a countable dense set of $w$ and use continuity. The same joint law is equivariant under $e\mapsto eR$, $F\mapsto F\circ R$ for $R\in O(2)$.

Use the unitary translation representation on $L^2$ of the joint law, acting only on $F$. Its spectral resolution applied to $F(0)$ gives an orthogonal random measure $W$ supported on the unit circle, with
$$
 F(y)=\int e^{iy\cdot v(t)} W(dt),\qquad W(-E)=\overline{W(E)} .
$$
Here $-E$ denotes antipodes. Indeed the covariance has a finite positive Fourier measure by the spectral theorem, and the Helmholtz equation gives the shell by testing with smooth functions. The representation is in mean square, also for derivatives by bounded frequencies. The total spectral mass $\tau=\mathbb E F(0)^2\le1$ and rotation invariance give the mean spectral measure $\tau\,dt/(2\pi)$. Use $Z_I=\sqrt2 W(I)$ on $H$ and $Z_b=\sqrt2\int_H b\,dW$ for bounded $b$ there. Then $F(y)=\sqrt2\operatorname{Re} Z_{\exp(iy\cdot v)}$.

Let $\mathcal I$ be the invariant sigma algebra, including the frame variable. The conditional spectral measure of $F(0)$ is obtained by conditioning the covariance on $\mathcal I$. Equivalently disintegrate into stationary ergodic laws and use their spectral measures. For a direct construction, condition squared norms of spectral projections on countably many intervals and use the conditional distribution kernel of the finite measure $\mathbb E[{\bf1}_D|W(E)|^2]$ on invariant events $D$ and spectral sets $E$. This measure exists by applying the spectral theorem with commuting invariant multipliers, or by conditional distribution on the ergodic decomposition of the standard Borel action. Multiplication by an invariant indicator commutes with spectral projections. Consequently conditional orthogonality holds on disjoint spectral sets. Doubling the measure on $H$ gives $S$ with
$$
 \mathbb E[Z_b\overline{Z_c}\mid\mathcal I]=S(b\bar c),
 \qquad \mathbb E[Z_b Z_c\mid\mathcal I]=0,\qquad
 T=\mathbb E[F(0)^2\mid\mathcal I].
 \tag{8}
$$
The endpoints are null even conditionally, since the averaged spectral measure is uniform up to the factor $\tau$. Also $S$ is determined by the field alone. For instance, spatial averages of the conditional covariance observables $F(0)F(y)$ converge in $L^1$ to their invariant projections by the mean ergodic theorem and truncation. They depend only on $F$ at every finite stage. Rational $y$ determine the measure.

For smooth circular $b$, the angular observable $\int b\,dW$ is the mean-square limit of finite jet tests. For any positive continuous base and frame weight the liminf inequality for the squared modulus of a jet test, and symbolic composition for its actual second moment, give the first bound of (3), first for squared moduli of trigonometric polynomials. Indeed the jet has symbol $b$ on the shell in frame coordinates. The singular part in the base can be discarded when comparing absolutely continuous densities. Approximation and countable testing then give the measure inequality. The same argument works with a fixed local frame on compact subpatches. For products a separate trace argument is needed.

## 3. A pointwise bound for transverse products

**Lemma 1.** For almost every $(x,e)$, for disjoint intervals $I,J$ of $H$ with dyadic endpoints in units of $\pi$,
$$
       \mathbb E[|Z_I|^2 |Z_J|^2\mid x,e]\le\nu(I)\nu(J).
       \tag{9}
$$
The same estimate with $\nu(|b|^2)\nu(|c|^2)$ holds for bounded angular weights supported there, with the usual a.e. interpretation for each test.

We prove the lemma, including the rescaling that avoids any regularity hypothesis on $\pi_*\mu$. The graph argument in the first step is adapted from the transverse trace calculation in [PC-607, §4](https://github.com/hmyuuu/OP/blob/45a326f9849b34aa7e09414a844e7c2c6d19076d/problems/pc-000607-berry-random-wave-limit-negatively-curved-surfaces/proof.md). We include the proof to specify exactly which estimates survive the rescaling.

### 3.1. Trace for a flat limiting density

Work locally on a fixed coordinate ball, with smooth metrics tending in $C^\infty$ to a constant metric. Allow a sequence of frequencies with small parameter $\epsilon\to0$. Suppose $w$ solves $(-\epsilon^2\Delta_g-1)w=0$ there, has locally bounded $L^2$ norms, and has semiclassical measure with respect to coordinate Lebesgue pairing
$$
                       dz\,\sigma(d\xi)
$$
on this ball. Let two smooth cutoffs in direction have compact supports in disjoint compact subintervals of the open semicircle in an orthonormal frame converging smoothly to a constant frame. Let their symbols on the shell be $b,c$ in the limiting frame. In the following formula the cutoffs can be complex weights, with arbitrary smooth compact radial extension near the unit shell, and $B_\epsilon,C_\epsilon$ denote the properly localized operators. For $\chi$ smooth with compact interior support,
$$
 \int\chi(z)|B_\epsilon w(z) C_\epsilon w(z)|^2 dz
 \longrightarrow
 \int\chi(z)\,dz\int |b|^2d\sigma\int |c|^2d\sigma .
 \tag{10}
$$

To verify this take the product of two solutions and use
$z=x_1,\ s=x_2-x_1,\ \zeta=\xi_1+\xi_2,\ p=\xi_2$.
The two principal equations are
$$
        |\zeta-p|_z^2=1,\qquad |p|_{z+s}^2=1 .
$$
Their Jacobian in $p$ has rows $-2\xi_1^\sharp,2\xi_2^\sharp$. On the selected set its determinant is bounded away from zero. There is a common smooth graph $p=\gamma(z,s,\zeta)$ there for small $s$. For the constant metric two unit vectors with given nonzero sum are determined up to interchange by the chord midpoint. The ordering of the disjoint arcs excludes interchange. Uniform local inversion and compactness give the assertion on slightly enlarged compact supports for all nearby metrics. Equivalently, failure of injectivity along a sequence would give distinct limiting preimages or violate uniform local inversion near a single preimage. Radial cutoffs may be narrowed by ellipticity.

Let $U=w(x_1)w(x_2)$ and $W_Q=QU$ for a compact-symbol operator supported inside this graph neighborhood. Work inside spatial cutoffs with a buffer. Choose common self-adjoint tangential operators $H_i(s,z,\epsilon D_z)$ on Lebesgue space with real Weyl symbols extending $\gamma_i$ from a smaller neighborhood. Then
$$
  (\epsilon D_{s_i}-H_i)W_Q
          =\epsilon W_{R_i}+O(\epsilon^\infty).
 \tag{11}
$$
Indeed write $p_i-\gamma_i$ as a smooth linear combination of the two defining functions by integrating first derivatives in these transverse coordinates. Subtract the corresponding symbol multiples, including the symbol of $Q$, quantized to the left of the two differential equations on $U$. The leading symbol cancels and composition leaves $\epsilon$ times a uniformly bounded family of compact symbols in the same neighborhood. Tangential composition just uses $(z,\zeta)$ with parameter $s$. Cutoffs equal to one on the microsupport allow any fixed finite number of repetitions. All negligible errors, also after fixed derivatives, follow from interior elliptic estimates and separated cutoffs.

For $I_{Q,Q'}(s)=\int W_Q(z,s)\overline{W_{Q'}(z,s)}\,dz$, differentiation cancels the common self-adjoint terms in (11). The derivative is a sum of two inner products of the same kind with coefficients $i,-i$, up to negligible errors. Every such pairing is locally bounded in $L^1(ds)$ by the product-space $L^2$ bounds. Iteration gives local $W^{k,1}$ bounds for fixed $k$, hence precompactness in $C^0$ for $k$ large. Use tensor product cutoffs $B_\epsilon\otimes C_\epsilon$, placing $\chi(z)$ in one operand and localizing near $s=0$. Distributional convergence in $(z,s)$ before tracing follows from the ordinary weak convergence of the two separate squared moduli and the linear coordinate change. The limit near $s=0$ after integrating $z$ is the continuous constant on the right of (10), so evaluation at $s=0$ proves (10).

### 3.2. At a Lebesgue point of a general measure

In coordinates let $dm=m_0(z)dz$ and use a smooth reference frame $e_0(z)$, writing $e=e_0(z)R$ with fixed $R$ for now. At almost every $z_0$, the rescaled measures in Lebesgue pairing have tangent $dz\,\sigma_{z_0}$:
$$
 r^{-2}\int \varphi((z-z_0)/r,\xi)\,\frac{d\mu(z,\xi)}{m_0(z)}
       \ \longrightarrow\ \int\varphi(y,\xi)\,dy\,d\sigma_{z_0}(\xi).
 \tag{12}
$$
This follows by differentiating against a countable dense set of continuous frequency functions, using vanishing density of the singular projection and the mass bound at the point. Covector coordinates are kept fixed in the chart.

For clarity about observing angular filters in the field topology, take smooth weights $b,c$ compactly supported in disjoint open arcs with disjoint closures inside $H$. Choose Schwartz kernels $K_b,K_c$ on the plane with
$\int K_b(y)e^{iy\cdot\xi}dy=\tilde b(\xi)$ and similarly for $c$, where $\tilde b$ is a smooth compact radial extension supported near the shell. Use the operators
$$
 B_{h,R}u(z)=\int K_b(y)\chi_0(hy) u(\exp_z(h e_0(z)R y))\,dy
$$
on the chart interior, with $\chi_0=1$ near zero and supported in a sufficiently small disk. These have the indicated principal symbols. In coordinates this follows by changing variables to the displacement divided by $h$, then Taylor expanding the inverse exponential and Jacobian in the rapidly decreasing kernel. At each fixed order the coefficients are derivatives of the Fourier symbol with polynomial factors, supported in the same frequency patch. Remainders have arbitrarily high order with fixed symbol bounds by Schwartz decay. Spatial buffers and cutoffs are implicit. Under $z=z_0+ry$ (using a new rescaled coordinate $y$) the parameter is $h/r$ and the metric coefficients are $g(z_0+r y)$. One may localize the kernels to the rescaled ball interior with a fixed buffer, with error negligible as $h\to0$ for each fixed $r$. Equivalently rescale the properly supported coordinate quantizations, whose leading symbols are the pulled-back symbols and whose lower orders can be made negligible in (10) by (11).

These operators converge jointly in law with $F_n$ to $\int b\,dW,\int c\,dW$ under random frame sampling with compact base localization. To see this first truncate at $|y|\le D$. This gives continuous field observables. The tails tend to zero in mean square, uniformly as $D\to\infty$, by Minkowski's inequality, the integrable tails of $K_b,K_c$ and the uniform distribution of each endpoint. The limiting integrals agree with the spectral variables by mean-square integration. For a fixed $R$ the tail estimate follows on compact subpatches from the bounded change of variables in $z$ for $|hy|$ small. For convergence in law below we use the joint random-frame version.

Here is a precise localization of the fourth-power comparison. For the fixed filters and a smaller compact chart, the measures
$$
              |B_{h,R}u\, C_{h,R}u|^2 dz\,dR
$$
are locally bounded, where $dR$ is normalized Haar measure. In fact (11) gives the bound before taking the limit, by subdividing in base and angle into finitely many graph patches and using the triangle inequality. For fixed $R$, the scalar integrals against each compact base test converge along the extracted semiclassical subsequence. On small enough base patches the whole ordered pair of supports has a common graph, by the same chord and compactness argument at $s=0$. The $C^0$ precompactness argument then identifies the value at zero uniquely from the distributional limit in $s$, even when that limit is initially given only as a measure. It is the product of the separate weighted semiclassical projections in $(x_1,x_2)$ pushed to $s=x_2-x_1$ after inserting the base test and localizing near the diagonal. Partitioning the base gives a limiting measure $\Lambda_R(dz)$, measurable in $R$. Local bounds are uniform in $R$ by compactness, so the joint limit is $\Lambda_R(dz)dR$.

We claim its density with respect to $dz$ at a.e. $z_0$ is
$$
 \frac{d(\Lambda_R)_{\rm ac}}{dz}(z_0)=
 \int |b|^2\,d(e^{-1}_*\sigma_{z_0})\int |c|^2\,d(e^{-1}_*\sigma_{z_0}),
 \qquad e=e_0(z_0)R .
 \tag{13}
$$
Take a nonnegative smooth bump $\chi$ of integral one around zero. For any sequence $r_k\downarrow0$ take $h_k$ sufficiently far along the original subsequence at each fixed $r_k$ so that the pairing against $r_k^{-2}\chi((z-z_0)/r_k)$ differs from the limiting pairing by $o(1)$, and $h_k/r_k\to0$. At the same time require convergence up to $o(1)$ for the first $k$ of a countable dense family of compact semiclassical tests in the rescaled coordinates and interior squared-mass cutoffs. This is possible because for fixed $r_k$ these are just fixed tests with the change of coordinates in (12). Include mass cutoffs on a larger ball. Thus $w_k(y)=u_{h_k}(z_0+r_k y)$ has bounded local $L^2$ norm there and, by (12), flat limiting density $dy\,\sigma_{z_0}$. The rescaled equation and interior cutoffs meet (10), with the limiting frame at $z_0$. Errors that are negligible at each fixed $r_k$ can also be required to be $o(1)$ in the diagonal choice. Applying (10) proves (13) by differentiation of $\Lambda_R$. This argument identifies **only its absolutely continuous part**.

By lower semicontinuity applied to the joint convergence of the two filters, their limiting product squared, conditionally averaged and multiplied by $dz\,dR$, is bounded by $\Lambda_R(dz)dR$ (insert $1/m_0$ on compact patches). Disintegrate first in $R$ and discard the singular part in $z$. Use (13) and multiply by four for the two $\sqrt2$ factors. Take a countable family of smooth tests, then approximate indicators inside their intervals in mean square and apply Fatou. The dyadic endpoints have zero mass for a.e. frame even for $\sigma_x$ with atoms. Approximation for bounded weights follows in $L^2(\nu)$ at the given frame using the first part of (3) and a countable dense family. This proves (9). $\square$

## 4. Recovering the invariant energy without a fourth-moment hypothesis

Work at a good fixed $(x,e)$, with expectation denoted by $E$. All the following estimates hold for almost every such choice. Equivalently one can localize the joint law to invariant sets of frames on which $\nu(H)$ is bounded and then exhaust. By the latter procedure all conditional identities use the same $\mathcal I$ as (8).

For disjoint grid intervals $J,K$, the product $Z_J\overline{Z_K}$ is in $L^2$ by (9). Its translation spectrum lies among differences $v(s)-v(t)$, $s\in J,t\in K$, up to endpoints. Here and below the support statement for closed subarcs follows by taking distributions in the translation variable. For two $L^2$ variables with compact translation spectra, their translated product is $L^1$-valued and has Fourier support in the sum of the spectra. For example smooth each variable by a Schwartz translation kernel with Fourier transform one near its support, giving smooth band-limited orbits. Pair the product with a bounded random variable and use the Fourier convolution rule for the two compactly supported vector distributions under the continuous bilinear map $L^2\times L^2\to L^1$, or approximate those distributions by smooth convolutions in frequency. Such convolution multiplies the orbit by a bounded scalar tending to one, so passage against Schwartz tests is valid. When the product is in $L^2$, density of bounded tests gives the $L^2$ support assertion.

Away from zero the difference map on $H^2$ is one-to-one. Indeed the two unit vectors $v(s),-v(t)$ are determined up to order by their nonzero sum and the upper-half-plane choice orders them. Consequently the products for distinct ordered pairs of grid cells are orthogonal, also conditionally on $\mathcal I$. To remove endpoint issues first shrink to compact interior subintervals. By (9) the products then converge in $L^2$, splitting the error into terms with one removed strip. Disjoint compact frequency images are orthogonal and invariant indicators preserve their spectral subspaces. Each such product also has zero conditional mean.

Fix a dyadic interval $I$ or all of $H$. Write $\mathcal P$ for increasingly fine dyadic subdivisions of $I$. Then
$$
 |Z_I|^2-\sum_{J\in\mathcal P}|Z_J|^2
         =\sum_{J\ne K\in\mathcal P}Z_J\overline{Z_K}.
 \tag{14}
$$
The right hand sides converge in $L^2$. Indeed refinement retains old rectangles and adds orthogonal products within old cells. The squared norms are bounded by $(\nu\otimes\nu)(I^2\setminus\mathrm{diag})$ by (9). The leftmost variable in (14) need only be in $L^1$. The remaining sum of squares therefore converges in $L^1$. Its translation spectrum shrinks to zero by the difference support rule. Its limit is invariant, since a distribution supported at zero in frequency gives a polynomial orbit and the $L^1$ orbit is bounded (test against bounded variables). Conditioning (14) now identifies the limit with $S(I)$. In particular
$$
 D_I=|Z_I|^2-S(I)\in L^2,\quad
 E D_I^2\le(\nu\otimes\nu)(I^2\setminus\mathrm{diag}),\quad
 \mathbb E[D_I\mid\mathcal I]=0 .
 \tag{15}
$$
For disjoint intervals $D_I,D_J$ are conditionally orthogonal by (14). On the invariant sets $T\le C$, all $|Z_I|^2$ are square integrable by (15), so expansion and then exhaustion yield
$$
 \mathbb E[|Z_I|^2|Z_J|^2\mid\mathcal I]=S(I)S(J)\quad(I\cap J=\varnothing).
 \tag{16}
$$
Taking expectations in (16) gives the second bound of (3) by (9) on dyadic rectangles off the diagonal, which generate that open set by increasing unions of grids. Conditional orthogonality in (14) also gives the equality
$$
 \mathbb E[D_I^2\mid\mathcal I]=(S\otimes S)(I^2\setminus\mathrm{diag}).
 \tag{17}
$$
This is an $L^2$ statement about a **difference**. It does not require either $S(I)$ or $|Z_I|^2$ separately to be in $L^2$.

### 4.1. Conditional fourth moments

For bounded half-circle weights $b$, put $X_b=\sqrt2\operatorname{Re} Z_b$. We have
$$
 \begin{aligned}
 \mathbb E[|Z_b|^4\mid\mathcal I]
   &=2S(|b|^2)^2-\sum_\ell a_\ell^2|b(t_\ell)|^4,\\
 \mathbb E[X_b^4\mid\mathcal I]
   &=3 S(|b|^2)^2-\tfrac32\sum_\ell a_\ell^2|b(t_\ell)|^4 ,
 \end{aligned}
 \tag{18}
$$
where the atoms are at $t_\ell$. To see the first identity, repeat (14) for step weights constant on an initial grid, using coefficients $b_J\bar b_K$ on refined rectangles and (16). The invariant part is $S(|b|^2)$, so (17) gives the formula. On $T\le C$ the resulting fourth norm bound for differences extends the calculation to bounded measurable weights by uniformly bounded step approximation in the mean spectral measure. Indeed $S(|b|^2)^2\le C\|b\|_\infty^2 S(|b|^2)$ there. This also allows weights truncated away from the endpoints to approximate those meeting them.

For the second identity all fourth-order terms with unequal numbers of conjugates vanish. Four unit vectors summing to zero pair into opposites, by the chord midpoint argument, including a zero first pair sum. For weights supported in a compact subarc of $H$ unequal counts therefore exclude zero from the fourfold frequency sum. Apply the support rule on $T\le C$ with four $L^4$ factors and use invariance. Exhaust the intervals and $C$. The remaining coefficient in $(\sqrt2\,\operatorname{Re} Z_b)^4$ is $6/4$.

If $S$ is atomless, all conditional cubic moments vanish as well. Here are details to avoid assuming any summability of a three-frequency density. On $T\le C$ split the full circle into equal small half-open arcs by subdividing $H$ and reflecting antipodally. Each factor of a real linear statistic is a sum of variables on these arcs, with fourth norm conditional on $\mathcal I$ bounded by a constant times the square root of the corresponding $S$-mass, by (18). Three unit vectors summing to zero are $120$ degrees apart. Thus each first cell has only a bounded number of possible partner cells and each cell occurs a bounded number of times, by the support rule with closures. Conditional Hölder bounds the sum by a constant times $T$ times the square root of the maximum cell mass, tending to zero. The conditional first moment vanishes by shell support. By real polarization, when $S=\tau\,dt/\pi$ the conditional moments through degree four of all evaluations and derivatives agree with those of $\sqrt\tau$ times the Gaussian wave. This computation is consistent with the finite-fourth-moment classification proposed in [PC-1334, #12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707). The point here is how (9) and (14) obtain the needed integrability after conditioning, and constrain $S$ by the original sequence.

Finally, translation ergodicity of $P$ makes $S$ deterministic because it is invariant and determined by the field. The mean spectrum then gives $S=\tau\,dt/\pi$. This proves the unconditional ergodic-limit assertion.

### 4.2. A bound on the diffuse part of the actual limiting field

Write $S_c=S-\sum_\ell a_\ell\delta_{t_\ell}$ and $T_c=S_c(H)$. Equation (8) defines the angular integral also for bounded weights measurable in the invariant information and $t$. First take weights constant as functions of the invariant data on each set of a finite invariant partition. Multiplying by the partition indicators gives (8) and (18) on each set. Extend by uniformly bounded approximation in the finite measure $\mathbb E[S(dt)]$ with the invariant variable retained, that is, integrate a nonnegative function $g$ by $\mathbb E\int g(\omega,t)S_\omega(dt)$. Simple rectangles suffice by the monotone class theorem. Convergence for (18) follows on $T\le C$ as in §4.1, including the diagonal term since the atomic weights there are bounded by $C$. The cubic argument works on replacing $S$ by its restriction to an invariantly chosen angular set. Indeed each fixed grid cell still has spectral support in its closure by invariant approximation.

Take $b(t)={\bf1}_{\{S(\{t\})=0\}}e^{iy\cdot v(t)}$ in $X_b$ to define $F_c(y)$. Joint measurability of the singleton mass follows by shrinking intervals. Translation multiplies the integrand by the corresponding character since the selector is invariant. The complement is a sum of plane waves with the phases of the original field. To make this explicit, enumerate the atoms by decreasing mass with angular tie breaks. Such an enumeration is measurable, for instance by isolating the finitely many atoms above each positive rational threshold using nested dyadic intervals and their masses. On a selected singleton the complex integral $Z$ has $|Z|^2=a_\ell$ almost surely by (8) and the zero conditional variance in (18). Its contribution is therefore $\sqrt{2a_\ell}\cos(y\cdot v(t_\ell)+\arg Z)$. No independence of these phases is asserted. The decomposition holds in mean square in every compact Sobolev norm by (8), finite expected mass and unit frequencies, hence gives smooth versions agreeing with $F$. It is orthogonal in second moments.

By (18) the diffuse field has $\mathbb E[F_c(0)^4\mid\mathcal I]=3T_c^2$. The exact nonnegative decomposition for the whole field is
$$
 \mathbb E F(0)^4=\tfrac32\mathbb E\sum_\ell a_\ell^2
             +3\mathbb E (S\otimes S)(H^2\setminus\mathrm{diag}).
$$
The off-diagonal mass is at least $T_c^2$. Its expectation conditional on $(x,e)$ is at most $\nu(H)^2$ by (3), even for arbitrary semiclassical measures. For Liouville measure this is one, proving (4a). If $\mathbb E T_c=1$ then $S=S_c$ and $T_c=1$ by the first bound in (3) and Jensen, hence the variance argument in §6 applies. This result is about the original weak limits before any phase modification.

## 5. A bounded defect with an explicit angular error

First replace the finite jets in (1) by $Z_{I_j}$. For the indicator of any arc the nonconstant Fourier coefficients have modulus at most $1/(\pi |k|)$. Parseval gives
$$
 \|P_L{\bf1}_I-{\bf1}_I\|^2_{L^2(dt/(2\pi))}
 \le\frac{2}{\pi^2}\left(\frac L{(L+1)^2}+\frac1L\right)
 \le\frac1{L+1}\qquad (L\ge1).
$$
By the uniform mean spectrum, $\mathbb E_P\sum_j |Z_{I_j,L}-Z_{I_j}|^2\le 2N/(L+1)$. For each list the expected sum of squared moduli is at most one by contraction. The function $f(q)=\prod_j(1+q_j)^{-1}$ on the positive orthant has each partial derivative bounded by one in modulus. Cauchy–Schwarz bounds the error in expectation by $2\sqrt{2N/(L+1)}\le3/N$ for $L=N^3$, uniformly over weak limits.

Set $q_j=|Z_{I_j}|^2$, $s_j=S(I_j)$ and
$$
 R_N(\nu)=\sum_j(\nu\otimes\nu)(I_j^2\setminus\mathrm{diag}).
$$
At a fixed good frame we claim
$$
 0\le E f(q)-E f(s)\le R_N(\nu).
 \tag{19}
$$
The lower bound is conditional Jensen since $f$ is convex (its logarithm is convex) and (8) holds. Put $g=\log f$ and $c=g(s)-\sum D_{I_j}/(1+s_j)$. Taylor's theorem gives $0\le g(q)-c\le\tfrac12\sum D_{I_j}^2$. Since $c\le g(q)\le0$, we have $e^{g(q)}-e^c\le g(q)-c$ and $e^c-e^{g(s)}\le e^{g(s)}(c-g(s))+(c-g(s))^2/2$. The expectation of the linear term vanishes and conditional orthogonality bounds the expected square by $\sum E D_{I_j}^2$. Now use (15).

Let $\phi(t)=t-\log(1+t)$ for $t\ge0$. We have $0\le\phi(t)\le t^2/2$ and
$$
   0\le\phi(a+b)-\phi(a)-\phi(b)
           =\log(1+ab/(1+a+b))\le ab .
$$
Splitting off finitely many atoms in a cell and passing to the limit gives
$$
 0\le\sum_j\phi(s_j)-\sum_\ell\phi(a_\ell)
    \le\tfrac12\sum_j(S\otimes S)(I_j^2\setminus\mathrm{diag}).
$$
Both exponents obtained by subtracting $T$ are nonpositive. By (3), replacing $E f(s)$ by $E\exp(-T+\sum_\ell\phi(a_\ell))$ therefore costs at most $R_N(\nu)/2$. The total error before the jet approximation is bounded by $\min(1,3R_N(\nu)/2)$ at each frame. It tends to zero by continuity of finite measures from above, even for atomic $\nu$. Integrate by dominated convergence. For Liouville measure $R_N=1/N$, proving (4) with room in the constant.

Since $\phi(t)>0$ for $t>0$ and $\mathbb E T\le1$, strict convexity of $e^{-t}$ proves the positivity and equality assertions in (2). In fact Jensen directly gives $\mathbb E_P A_N\ge(1+1/N)^{-N}$ by the expected squared norm bound for the finite list and arithmetic-geometric mean. For fixed $N$ these are bounded continuous tests on the field space. Compactness proves (5). Under (6), any single joint limit has its expectation at each $N$ bounded above by the corresponding $\limsup_n$. Taking the indicated lower limit in $N$ gives $\delta(P)=0$ for **every** limit. This order of reasoning needs no uniformity of (2) over singular semiclassical measures.

## 6. Rigidity and stability

Assume $\delta(P)=0$. Then $T=1$ almost surely. The first bound in (3) gives $\sigma_x(S_x^*M)\ge1$ a.e. since antipodal symmetry and the Haar frame remove the endpoint issue. Total mass is at most one. Thus $\pi_*\mu=m$ and the singular part vanishes. Here we use the uniform-projection theorem for oriented finite-area surfaces with ergodic geodesic flow, [arXiv:2611.18817, Theorem 1.1](https://arxiv.org/pdf/2611.18817), a preprint dependency. The geodesic flow on a closed Anosov surface is Liouville ergodic by the [ergodicity theorem for smooth volume-preserving Anosov flows, Theorem 8.1.27](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=387). If necessary lift the measure with equal weights to the orientation double cover, whose geodesic flow is again Anosov, and project back. The result is $\mu$ Liouville. This is the only use of the uniform-projection theorem. If microlocal equidistribution is assumed, the rest of the argument works on any closed surface.

Now $\nu=dt/\pi$, and equality of total masses gives $\mathbb E[S\mid x,e]=\nu$. Since $S$ is atomless, (3) implies for every dyadic $I$
$$
               \mathbb E[S(I)^2\mid x,e]\le\nu(I)^2 .
$$
There is no variance left. Taking a countable intersection proves $S=\nu$. Section 4.1 proves the moment claim. When (6) holds this argument applies to every extracted semiclassical measure by simultaneous compactness.

Conversely, if every patch limit agrees through degree four, the Haar-frame limits do too by the rotation and averaging in §8, passing to simultaneous patch limits. For such a law, the disk average of $F(t)F(t+y)$ converges in $L^2$ to the target covariance at $y$. Indeed the fourth-order formula gives two cross pairings in the variance. Both are bounded and tend to zero when the separation of the two integration points tends to infinity, since the circle transform decays. Pairs of bounded separation have vanishing relative volume. The invariant projection of each average equals that of $F(0)F(y)$, proving $S=dt/\pi$ by (8) at rational $y$. In each simultaneous extraction the argument above gives Liouville measure, so (4) is uniform over these limits. Compactness thus gives the converse in (6), including the asserted outer limit.

### 6.1. Quantitative statement on equidistributed sequences

Assume $\mu$ Liouville. Denote Euler's number here by $\mathrm e$, and set $d=\delta(P)$, $G=\{T\le2\}$. The following estimates apply to each real linear combination $X_b$ of field samples and derivatives scaled so that $|b|\le1$, and more generally to every such angular filter. Put $p=\int_H |b|^2 dt/\pi$, $Y=S(|b|^2)$ and $C_0=\mathrm e+2\mathrm e^2$. Then
$$
 \begin{aligned}
 \mathbb E|Y-p|&\le\sqrt{(10\mathrm e^2+2\mathrm e)d}+2\mathrm e^2d,\\
 \left|\mathbb E[{\bf1}_G X_b^4]-3p^2\right|
    &\le(6C_0+9\mathrm e^2)d .
 \end{aligned}
 \tag{20}
$$
Only $G$ truncates the fourth-power test. In particular the bounds do not assert control of rare arbitrarily large invariant energies.

Indeed, set $r(t)=e^{-t}-\mathrm e^{-1}+\mathrm e^{-1}(t-1)$. The decomposition (2) gives
$$
 d\ge\mathrm e^{-1}(1-\mathbb E T)+\mathbb E r(T)
                         +\mathbb E[e^{-T}\sum_\ell\phi(a_\ell)] .
$$
Convexity gives $r(t)\ge\mathrm e^{-2}t/2$ on $[2,\infty)$ by the value and slope at 2. Also $\phi(a)=\int_0^a t/(1+t)\,dt\ge a^2/6$ for $a\le2$. Hence
$$
 1-\mathbb E T\le\mathrm e d,\quad
 \mathbb E[{\bf1}_{G^c}T]\le2\mathrm e^2 d,\quad
 \mathbb E[{\bf1}_{G}\sum_\ell a_\ell^2]\le6\mathrm e^2d .
$$
By (3), $p-C_0d\le\mathbb E[{\bf1}_G Y]\le p$, using the first measure inequality also on $1-|b|^2$. Similarly $\mathbb E[{\bf1}_G Y^2]\le p^2+6\mathrm e^2d$ by the off-diagonal estimate, with lower bound $p^2-2C_0d$ by Jensen. Expanding the squared difference of $\mathbf1_G Y$ and $p$, then adding the discarded first moment, proves the first line of (20). Apply (18) for the second line, using $18\mathrm e^2\le6C_0+9\mathrm e^2$. These bounds apply to every local limit along a density-one quantum ergodic subsequence of a real eigenbasis when the flow is ergodic, by [quantum ergodicity, Theorem 2](https://arxiv.org/pdf/2103.08093). There is no assertion that $d$ is small there.

## 7. From one-step prediction to the full Gaussian law

For a fixed grid the tests in (7) have linear growth in a fixed jet at each $L$. The second-moment estimate in §2 gives uniform integrability for passage to a joint limit. As $L\to\infty$ the angular variables converge in mean square by §5. Products with the exponentials converge in $L^1$ by Cauchy–Schwarz and $|e^{ia}-e^{ib}|\le|a-b|$ for real arguments. Therefore (7) implies in each limiting law
$$
        \mathbb E[Z_{I_j}\mid Z_{I_k},\,k<j]=0 .
 \tag{21}
$$
Indeed continuity extends the tests to all complex coefficients and uniqueness of Fourier transforms applies to the finite complex measure on the earlier coordinates. Conversely under Haar-frame Berry convergence the inner expectations converge for each fixed $L$, and the limiting disjoint spectral increments are independent centered Gaussian vectors, so (7) follows.

For the real-part version, refine the grid and sum future cells to obtain the conditional identity for $\operatorname{Re}Z_I$ against the sigma algebra generated by **all** dyadic subintervals earlier than $I$. Finite collections fit a common refinement. This sigma algebra is invariant under each translation, since translation multiplies an angular integrand by $e^{iy\cdot v}$ and step approximation on earlier intervals converges in $L^2$. Thus all translates of $\operatorname{Re} Z_I$ are orthogonal to its $L^2$ space of earlier data. Their closed complex linear span contains $Z_I$ by separating the positive semicircle from its antipode in the spectral representation. Explicitly the exponentials $e^{iy\cdot v}$ span a dense subspace on the circle in the spectral $L^2$ norm by Stone–Weierstrass, and projecting $\operatorname{Re} Z_I$ onto $H$ gives $Z_I/2$. This proves (21).

Now (6) supplies $S=dt/\pi$ and §4.1 gives the Gaussian second and fourth joint moments. We include a direct characteristic function argument so that independence is not inserted into (21). Fix a bounded complex dyadic step weight $b$ and refine its partition to $N$ cells. Write
$$
 X_j=\sqrt2\operatorname{Re}(b_j Z_{I_j}),\quad
 v_j=|b_j|^2/N,\quad L_j=\sum_{k\le j}X_k,\quad
 w_j=\exp(-\tfrac12\sum_{k>j}v_k).
$$
Then $\mathbb E X_j^2=v_j$, $\mathbb E X_j^4=3v_j^2$, and $X_j^2-v_j$ are mutually orthogonal with squared norms $2v_j^2$. By telescoping with the deterministic Gaussian tail factors $w_j$, Taylor expansion and (21),
$$
 \mathbb E e^{iL_N}-e^{-\sum_j v_j/2}
  =-\tfrac12\sum_j w_j\mathbb E[e^{iL_{j-1}}(X_j^2-v_j)]
      + O_b(N^{-1/2}).
 \tag{22}
$$
In fact the linear terms vanish and the errors are bounded by $\sum_j(\mathbb E|X_j|^3/6+v_j^2/8)$. No conditional variance identity has been used.

Divide into $K$ consecutive equal blocks, $K$ dyadic and $N\ge K$. Freeze the exponential $e^{iL_{j-1}}$ at the start of each block. Its $L^2$ change is at most $\|b\|_\infty/\sqrt K$ by orthogonality of the increments. The total cost in the sum is $O_b(1/\sqrt K)$ by Cauchy–Schwarz and $\sum_j\|X_j^2-v_j\|_2=\sqrt2\sum v_j$. After freezing, the weighted sum of centered squares in one block has norm at most $\sqrt2\|b\|_\infty^2/\sqrt{NK}$. The total remaining error is $O_b(\sqrt{K/N})$. Let $N$ and then $K$ tend to infinity. Since $L_N=X_b$ at every refinement this gives the Gaussian characteristic function for each step weight, including all real multiples. Extend by mean-square approximation to all bounded weights. This proves the Gaussian joint laws of evaluations, which determine the law on $C^\infty_{\rm loc}$ (rational evaluations separate points and generate the Borel sigma algebra). Thus every subsequential field marginal equals $B$.

With (6) alone, the vanishing polynomial prediction moments through total degree four follow from the joint moment conclusion and Gaussian orthogonality between disjoint cells. This observation concerns the limiting laws. Replacing the bounded exponential in (7) by arbitrary polynomials on the modes would require additional integrability.

## 8. Patches and fixed frames

The Gaussian law $B$ is translation ergodic. For instance its covariance tends to zero at infinity by the oscillatory circle integral, hence it is mixing on Gaussian cylinder tests and then by density. If the joint limit has marginal $B$, stationarity of $P_{x,e}$ and extremality of an ergodic law give $P_{x,e}=B$ for $\beta$-almost every frame. This can also be seen by restricting the joint law to any frame set, giving an invariant submeasure of $B$ whose Radon–Nikodym derivative must be constant.

To recover a prescribed smooth frame $e_*(x)$ on an open patch, push forward the joint law there by
$$
                     (x,e,F)\longmapsto F\circ(e^{-1}e_*(x)).
$$
This recovers exactly the samples in the question. Use continuous compactly supported weights inside the patch first and then exhaust it in $m$-measure for bounded field tests. The same operation transfers the conditional moment conclusion in Theorem B since the reference Gaussian moments are orthogonally invariant. Conversely convergence on the given finite disjoint full-volume family implies Haar-frame convergence by independently rotating each patch field and averaging. Tightness and subsequence extraction therefore give the stated equivalences for the original sequence. No assumption of global triviality of the frame bundle enters.

## 9. What is left after changing the phases

Here is an all-orders consequence for a modified observation. It distinguishes two effects that can obstruct Berry convergence. It also explains why testing energy alone leaves the question of prediction.

**Theorem D (random phase comparison).** Let $\theta_j$ be the midpoints of the $N$ cells. Draw $U_j$ independently and uniformly on the complex unit circle, independently of the frame. For a field $F$ set
$$
 \mathcal R_N(F,U)(y)=\sqrt2\operatorname{Re}
             \sum_j U_j Z_{I_j,N^3}(F)e^{iy\cdot v(\theta_j)}.
 \tag{23}
$$
Along any subsequence with joint limit, let $n\to\infty$ first, then $N\to\infty$. The resulting law of (23) is the following mixture. Given $S$, write $S=S_c+\sum_\ell a_\ell\delta_{t_\ell}$ with $S_c$ atomless. Generate, independently conditional on $S$,

* a centered Gaussian wave with covariance $\int_H\cos((y-z)\cdot v(t))\,dS_c(t)$,
* the sum of waves $\sum_\ell\sqrt{2a_\ell}\cos(y\cdot v(t_\ell)+\Theta_\ell)$ with independent uniform phases.

Add the two fields. For **almost every sequence of masks** $(U^{(N)})_N$ sampled with the above marginal at each dyadic $N$, the same iterated convergence holds with the mask fixed across all frames and modes at that $N$, along the given convergent subsequence. The exceptional set can depend on the subsequence. All these statements hold on any closed surface. Under (6) on an Anosov surface the modified limit is $B$. There is no assertion here that the all-ones mask is typical.

**Proof.** For fixed $N$ pass to the limiting law $P$ by continuity. Write $q_j=|Z_{I_j}|^2$, $s_j=S(I_j)$ as before. Conditional on the field, the characteristic function of a real linear combination of evaluations of the modified field, using the exact angular increments for now, equals
$$
       \prod_j J_0\!\left(\sqrt{2q_j}\, |b(\theta_j)|\right),
 \qquad b(t)=\sum_k c_k e^{iy_k\cdot v(t)},\quad c_k\in\mathbb R ,
 \tag{24}
$$
where $c_k$ are the coefficients of the real linear combination and $J_0(u)$ is the circle mean of $e^{iu\cos\theta}$. Using (1) instead of the exact increments changes the linear combination by $o(1)$ in joint mean square by independence of the phases and §5.

By (15) and conditional orthogonality, $\sum_j b_0(\theta_j)D_{I_j}\to0$ in probability for every bounded deterministic $b_0$, and $\sum_j D_{I_j}^2\to0$ in probability. Indeed the conditional second moment of the first expression is at most $\|b_0\|_\infty^2 R_N(\nu)$ at a fixed frame and the conditional mean of the second is at most $R_N(\nu)$. Integrate the probability bounds capped at one. It follows that $\sum q_j|b(\theta_j)|^2\to S(|b|^2)$, $\sum q_j\to T$, and $\max_j|q_j-s_j|\to0$ in probability.

For detail on (24), pass from any subsequence to a further subsequence on which these three facts hold almost surely. Isolate the cells containing the first $k$ largest atoms, which are eventually distinct and have masses tending to those atoms. The largest remaining cell mass has limsup at most the largest remaining atom, since a finite diffuse measure has maximum cell mass tending to zero and one can discard a tail of arbitrarily small atomic mass. This also holds for $q_j$. For small $q$,
$$
  \log J_0(\sqrt{2q}\,|b|)=-q|b|^2/2+O_b(q^2)
$$
by the circle integral, with positive argument of the logarithm. Thus on the remaining cells the total log error is bounded by a constant times their maximum $q_j$ times $\sum q_j$. Let $k$ increase. Keeping the finitely many large factors outside the logarithm also handles their possible zeros and signs. The result is convergence in probability to
$$
   \exp(-S_c(|b|^2)/2)
             \prod_\ell J_0(\sqrt{2a_\ell}|b(t_\ell)|).
 \tag{25}
$$
The product converges by summability of the masses, and the factors are bounded in modulus by one. This proves the claimed characteristic functions, even after inserting bounded field weights at the limiting $P$ stage. The conditional series defines a smooth field in the sense of convergence in mean square in every compact Sobolev norm, by square summability of the amplitudes and unit frequencies. The Gaussian summand has the same regularity by its covariance, giving smooth versions.

To see the assertion with a common mask, put $z_j=Z_{I_j,N^3}$. The synthesis map $(d_j)\mapsto\sum d_j z_j$ into $L^2(P)$ has squared operator norm at most $1/N$ by disjointness before Fejér contraction and the uniform mean spectrum. Write
$$
 H_N(U)=\mathbb E_P\exp(i\sqrt2\operatorname{Re}\sum_j U_j b(\theta_j) z_j).
$$
Differentiate in the independent phase angles. By the adjoint bound for the synthesis map and its conjugate,
$$
   \sum_j|\partial_{\arg U_j} H_N|^2\le 2\|b\|_\infty^2/N .
$$
Indeed the common exponential has $L^2(P)$ norm one and each derivative is a combination of the two pairings with $z_j,\bar z_j$, with coefficients of modulus $|b(\theta_j)|/\sqrt2$. Fourier series on the phase torus give $\mathbb E_U|H_N-\mathbb E_U H_N|^2\le2\|b\|_\infty^2/N$ by omitting the constant mode. Summability over dyadic grids and countable testing give convergence almost surely for rational coefficients and rational points. Finally the same synthesis bound gives $\mathbb E_P|\mathcal R_N(y)|^2\le2$ uniformly in $y,N,U$. The Helmholtz equation and interior estimates give tightness in the smooth topology for every sequence of masks. This proves the claim. $\square$

### 9.1. Examples checking the boundary

A stationary plane wave of amplitude $\sqrt2$ with independent uniform phase and direction has $T=1$ and a single atom of mass one. Its scalar limit is $1/2$ and its fourth moment is $3/2$. A mixture of centered Gaussian waves with random variance $T$ equal to zero or two with equal probabilities has no directional atoms and scalar limit $(1+e^{-2})/2$. Both have the target covariance. The latter violates (3) for Liouville $\mu$, since disjoint positive-length cells would have twice their allowed cross moment. These are comparisons among stationary laws, not claimed realizations by closed Anosov eigenfunctions.

For a separate illustration of prediction, take the five directions at $t_j=\pi/10+j\pi/5$, $0\le j\le4$. They satisfy $v_0-v_1+v_2-v_3+v_4=0$ by the geometric series. Let $U_0,\ldots,U_3$ be independent uniform unit phases and set $U_4=\bar U_0 U_1\bar U_2 U_3$. The wave $\sqrt{2/5}\operatorname{Re}\sum_j U_j e^{iy\cdot v_j}$ is stationary because translation preserves the relation and rotates the first four phases independently by deterministic angles. A phase monomial with signed exponent vector $m$ has nonzero expectation exactly when $m$ is an integer multiple of $(1,-1,1,-1,1)$. Through total degree four its moments therefore match those with five independent phases. Yet the last phase is exactly predictable from the earlier four. This example has atoms and does not satisfy (6). It illustrates the distinction between polynomial tests and (7) without showing that (6) alone can fail to imply (7).

## 10. Relation to earlier work and open boundary

The [local weak limit formulation](https://arxiv.org/abs/1712.03431), [Benjamini–Schramm formulation](https://arxiv.org/abs/1810.05601), and [equivalence result](https://arxiv.org/abs/2305.14906) set the background. We used the actual patch law and justified the return from frame averaging directly. The [cubic moment theorem](https://arxiv.org/abs/2610.16157) concerns signed integrals on the original modes. Weak limits without a higher-moment assumption require a separate analysis.

The closest public tracker work found was on other cards. [#14209](https://github.com/OpenRSI-Foundation/physics-commons/issues/14209) gives the graph trace under an $L^2$ projection assumption and a rigidity argument from an upper bound on the actual fourth moments. [#14282](https://github.com/OpenRSI-Foundation/physics-commons/issues/14282) treats a positive quartic test, crossing measures and a change of sampling. [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707) treats stationary-field correlators assuming a fourth moment. These are public submissions, not relied on as refereed theorems. We claim as advances the a.e. comparison (3) including irregular projections, recovery (14)–(17) under only the original normalization, the bounded defect (2) with its rigidity and stability estimates, and the prediction and phase results (7), (23)–(25). The geometric graph construction, circle chord geometry and the fourth-moment combinatorics have precedents as indicated. The comparison is a priority assessment based on the sources located, not a guarantee of novelty.

What remains open here is to establish (6) and (7) for arbitrary actual real modes on the stated surfaces, or exhibit a failure. In particular we do not establish (6) even on all constant-curvature surfaces, nor (7) under (6) alone. Treating a random rephasing as if it were the original field would skip precisely a dependence question. In dimensions above two both the graph trace and the uniqueness of the ordered pair from a difference break down. No solution of the higher-dimensional conjecture, the card's surface milestone, or its formal Lean statement is claimed.

### Verification scope

The accompanying Python verifier uses rational arithmetic, exact Laurent coefficients and rational series enclosures. It checks the trace Jacobian and chord geometry on a rational shell, angular variance and atomic corrections, finite phase and block identities, the splitting and stability estimates on specified inputs, the circle series and the five-direction example. Its deliberate mutations are required to fail. These are finite checks. They do not establish any analytic passage to a limit, external theorem, or claim about actual high eigenfunctions.
