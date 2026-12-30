# Local temporal spectra and rigidity of weak limits for the Coulomb Hartree atom

**PC-1129 (PC-001129) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Let $Z>0$, $v(0)=\phi\in H^1(\mathbb R^3;\mathbb C)$ and write
$$
 i v_t=(-\Delta+U)v,\qquad U=-Z/|x|+V,\qquad
 V=|x|^{-1}*|v|^2.                                             \tag{1}
$$
Use the global energy solution on the entire real time axis. A time spectrum is the support of the distributional Fourier transform with kernel $e^{it\omega}$. Empty support is allowed. A *slab* is $a<e\cdot x<b$, with $e$ a unit vector and $a<b$ finite. It extends indefinitely in both transverse directions.

**Theorem A (observation in one slab).** Suppose there is a slab $S$ and a real locally absolutely continuous $\theta$ with $\theta'\in L^\infty(\mathbb R)$ such that the set of $x\in S$ for which
$$
                  t\longmapsto e^{i\theta(t)}v(t,x)
$$
has compact time spectrum has positive Lebesgue measure in **each** nonempty open ball contained in $S$. Then
$$
 v(t)=e^{-i\mu t}\phi,\qquad
 (-\Delta-Z/|x|+|x|^{-1}*|\phi|^2)\phi=\mu\phi,\qquad
 -Z^2/4\le\mu\le 0.                                            \tag{2}
$$
In particular it suffices to have compact spectrum almost everywhere in one slab, with no common band, even just for $\theta=0$. The phase in the hypothesis is common to all points. The conclusion is in the original gauge.

**Theorem B (radial observation without phase).** Suppose $\phi$ is radial and $R>0$. If the enclosed mass
$$
                  M(t,r)=\int_{|x|<r}|v(t,x)|^2\,dx
$$
has compact time spectrum for every $r\in(0,R)$ apart from at most countably many radii, then (2) holds. There is no uniform bandwidth assumption, no observation outside the ball and no restriction on the time spectrum of the wave in this theorem.

**Application to the card.** Given $u(t_n)\rightharpoonup\phi$ in $H^1$ with $t_n\to+\infty$, take $v$ in these tests to be the local limit of the time translates $u(t_n+t)$. Section 2 proves that this limit exists along the given sequence. Radiality in B is needed only for the limit. Thus every counterexample must, in each slab and for each allowed choice of phase, have a ball where almost every point has unbounded time spectrum. A radial counterexample must have unbounded mass spectrum at uncountably many radii in **every** centered ball. These are restrictions on actual counterexamples with no spectral assumption on the initial data.

Both tests give equivalences within their respective settings, since a stationary wave passes them with $\theta=0$. One equivalent formulation of the full conjecture for a fixed original orbit is the following frequency exclusion condition. For just one fixed slab $S$, for all $h\in\mathcal S(\mathbb R)$ with $\widehat h$ compactly supported off $[-Z^2/4,0]$, and all balls $D\Subset S$,
$$
 \lim_{s\to\infty}\left\|\int h(-t)u(s+t)\,dt\right\|_{L^2(D)}=0. \tag{3}
$$
Indeed every sequence has a weakly converging subsequence. The local limit passes through the integral by truncation, so (2) for all limits gives (3). Conversely (3) confines the spectrum of every translated limit on $S$ to that interval, by time translations of the test and separability, so A applies. For sufficiency one can replace the interval in (3) by any fixed compact interval. In B the same test with enclosed masses in place of the wave, at a dense set of radii with a common compact interval, suffices by continuity in $r$.

There is also a **single-filter test along the given sequence**. Fix any $\Omega\ge Z^2/4$ and use the Schwartz kernel $h_\Omega$ with
$$
 \widehat h_\Omega(\omega)=
 \begin{cases}
 0 & |\omega|\le\Omega,\\
 \exp(-\omega^2-1/(\omega^2-\Omega^2)) & |\omega|>\Omega .
 \end{cases}
$$
For the slab case set $Y(t)=u(t)|_S$ in $L^2(S,e^{-|x|^2}dx)$. For a radial limit one may instead take $Y(t)(r)=\int_{|x|<r}|u(t,x)|^2 dx$ in $L^2(0,R)$. In either case (2) for this particular $\phi$ is equivalent to
$$
              \int_0^1\|(h_\Omega*_{t}Y)(t_n+s)\|^2\,ds\to0.     \tag{3a}
$$
The convolution uses the full trajectory. Only its output is restricted to a unit interval. Indeed the translates of $Y$ converge uniformly on compact times in the indicated space to the corresponding observable of $v$, by Section 2 and the Gaussian spatial tail bound in the slab case. They are uniformly bounded, so convolution preserves that convergence. The filtered limit is entire in the time variable. To see this, the inverse Fourier integral defining $h_\Omega(z)$ and its derivatives converges for complex $z$ by Gaussian decay, and integration by parts in $\omega$ gives arbitrary polynomial decay in $\operatorname{Re}z$ on each horizontal strip. Convolution against a bounded function thus extends holomorphically. Vanishing on $[0,1]$ implies vanishing everywhere by scalar testing. Division by the nonzero multiplier locally off the band confines the limit observable's spectrum to $[-\Omega,\Omega]$. Fubini in the slab, or continuity in radius for the mass, gives A or B. The converse follows from (2).

**Open boundary.** We do not prove (3) or the hypotheses of A or B for arbitrary weak late-time limits. In particular an infinite harmonic series, even one with rapidly decreasing coefficients, need not have compact spectrum. Neither time periodicity nor spatial tightness is asserted to suffice. No general exclusion of a nonstationary limit with unbounded spectra is obtained.

### Relation to prior work

The target is [*Dynamical ionization bounds for atoms*, Conjecture 1, pp. 1185–1186](https://msp.org/apde/2013/6-5/apde-v6-n5-p07-p.pdf), also [arXiv:1207.6898](https://arxiv.org/abs/1207.6898). The time averages in Theorem 4 of the published paper leave the time spectra here uncontrolled. The related [AIM problem 1062](https://github.com/MColbrook/AIM/blob/main/problems/1062-late-time-local-mass-and-kinetic-energy-of-hartree-atoms.md) discusses Conjecture 3 there.

The spectral strategy has a precedent in [*Solutions with compact time spectrum to nonlinear Klein–Gordon and Schrödinger equations*](https://arxiv.org/pdf/1810.09047) and [*On Solutions with Compact Spectrum*](https://doi.org/10.1137/21M1411330). Those results for local scalar nonlinearities give important motivation. A bound on the wave's spectrum in a region does not initially bound the field there, since the Coulomb integral sees the whole exterior. Our contributions are a differential elimination on measurable sets, continuation of the coupled wave and field from a slab at energy regularity, and a different elimination using only interior radial masses. We also give an independent sign proof in Section 6. No novelty claim is made for the general spectral strategy or for the sign conclusion.

## 2. Analytic preliminaries and time translates

We use global $H^1$ well-posedness, mass conservation and energy conservation for (1), as recorded on [p. 1184 of the published source](https://msp.org/apde/2013/6-5/apde-v6-n5-p07-p.pdf). Other general inputs include Sobolev, Hardy, local Rellich compactness, interior elliptic regularity, Plancherel, Baire category, and the classical compact-distribution convolution theorem (Theorem 1 of [this reference](https://arxiv.org/pdf/1810.09047)). We give the continuation estimates below.

Write $r=|x|$. Translated Hardy and Cauchy–Schwarz give
$$
 \|V\|_\infty\le 2\|v\|_2\|\nabla v\|_2,\quad
 \|\nabla V\|_\infty\le 4\|\nabla v\|_2^2,\quad
 -\Delta V=4\pi |v|^2.
$$
Also $\nabla V\in L^2$ uniformly on bounded $H^1$ sets, by the dual Sobolev inequality with $|v|^2\in L^{6/5}$ (equivalently test the Poisson equation in $\dot H^1$ by approximation). The potential belongs locally to $H^2$ since $|v|^2\in L^2$. Conservation of
$\|\nabla v\|_2^2-Z\int |v|^2/r+\tfrac12\int V|v|^2$
and mass gives a uniform $H^1$ bound. The equation gives a uniform $H^{-1}$ bound on $v_t$. These same bounds apply to $u$.

The translates are equicontinuous in $L^2$ by interpolation, with modulus $C|t-s|^{1/2}$. On every compact time interval a diagonal extraction gives strong convergence in $C_t L^2_{\rm loc}$ and a uniform global $H^1$ bound for the limit, including at each time. The potentials converge uniformly on compact spacetime sets. For $x$ in a fixed ball the source beyond radius $L$ contributes $O(1/L)$, while on the remaining ball the density difference divided by $|x-y|$ is controlled in $L^1_y$ by local $L^2$ convergence of the waves times their translated Hardy bounds. Local $L^2$ convergence also handles the nuclear factor against tests. The distributional limit therefore solves (1) and takes the specified initial value.

For clarity, uniqueness even in this bounded weak class follows by the $L^2$ difference estimate. For $H^1$-bounded $v_1,v_2$ the same translated Hardy argument gives
$\|V_1-V_2\|_\infty\le C\|v_1-v_2\|_2$.
In differentiating the squared distance the common real potential and Laplacian cancel and the derivative is at most $C\|v_1-v_2\|_2^2$ in absolute value. The $H^1,H^{-1}$ pairing is justified by time regularization, or the Hilbert triple chain rule. Gronwall in both directions identifies the limit with the global energy solution. This proves convergence along the full sequence in $C_t L^2_{\rm loc}$ on compact intervals.

For almost every $x$ a time trace defines a tempered distribution, by integrating the squared amplitude with weight $(1+t^2)^{-1}$ and using Fubini. Spectral support tests on such traces can always be reduced to countably many smooth frequency tests on rational intervals by separability. We use two Fourier facts. Support at one point gives a polynomial times an exponential, with the polynomial constant for bounded functions. For nonzero scalar functions with compact time spectra, endpoints of the spectra of their product are the sums of the respective endpoints by the convolution theorem. For upper inclusions alone, a continuous multilinear map of Banach-valued band-limited functions gives support in the Minkowski sum. This follows by taking the tensor product of the compact frequency distributions and pushing forward by addition, or by first smoothing those distributions on slightly enlarged bands and passing to the limit.

## 3. Eliminating the field on measurable sets

Set $z=e^{i\theta}v$, $P=U-\theta'$, $F=Pz=(i\partial_t+\Delta)z$. Away from the nucleus, $\Delta P=-4\pi |z|^2$. Formally
$$
 z^2\Delta F-zF\Delta z-2z\nabla F\cdot\nabla z
       +2F\nabla z\cdot\nabla z=-4\pi z^4\bar z .                 \tag{4}
$$
Dots are bilinear. The left hand side is cubic in wave and field-product factors, whereas the right hand side has five wave factors. We only need this identity with regularized factors on specific sets. In particular we do not assume $z$ has four ordinary spatial derivatives.

Fix rational $a<b$ and let $E$ be the measurable set of traces supported in $[a,b]$ in frequency, away from the nucleus. For every Schwartz temporal test $k$, $\int k z\,dt$ is locally $H^2$ by (1), integrating the time derivative by parts, since $F$ is uniformly locally $L^2$. For a frequency test $\psi$ take $k(t)=\int e^{it\omega}\psi(\omega)\,d\omega$. If $\psi$ avoids $[a,b]$, this spatial function is zero a.e. on $E$, as is the integral against $k'$. Its first and second weak spatial derivatives vanish there as well. Here we use the Sobolev level-set property twice, first on the function and then on each first derivative. The property follows by absolute continuity on almost every coordinate line and vanishing derivative a.e. on a level set in one dimension, applied separately to real and imaginary parts. Thus the equation implies that $F(\cdot,x)$ also has spectrum in $[a,b]$ a.e. on $E$. Use a countable dense family of tests to make the exceptional set independent of the test.

For rational $\epsilon>0$ let $L$ be a smooth temporal Fourier multiplier equal to one near $[a,b]$, supported in $[a-\epsilon,b+\epsilon]$. Put
$$
                        p=Lz,\qquad q=L(Pp).
$$
Both are bounded functions of time locally in $H^2_x$ off the nucleus. For $p$ this follows as for the integrated test above, uniformly under translations. For $q$ use local $H^2$ multiplication and the bounds on $P$. On $E$, $p=z$ and $q=F=Pp$ almost everywhere in spacetime. Consequently for almost every time the spatial derivatives through order two of $q$ and $Pp$ agree a.e. on $E$, again by the level-set property. Expanding the derivatives of $Pp$ proves (4) there with $(z,F)$ replaced by $(p,q)$, including $p^4\bar p$ on the right. This avoids any division at zeros.

Every derivative through order two of $p,q$ has time spectrum in the enlarged band at almost every spatial point, by testing and Fubini as above. Its time representative there is smooth of polynomial growth by compact Fourier support. The resulting product identity holds distributionally in time at almost every point of $E$. If $z(\cdot,x)\ne0$ has endpoints $\alpha,\beta$, the upper endpoint of $p^4\bar p$ is $4\beta-\alpha$, while the left side has upper endpoint at most $3(b+\epsilon)$. Intersecting the full-measure conclusions over the rational choices and shrinking the bands to $[\alpha,\beta]$ yields
$$
                           4\beta-\alpha\le3\beta.
$$
Thus almost every trace of compact spectrum has only one frequency or vanishes. Nonzero such traces are bounded because they agree with $p$, which is locally uniformly bounded by spatial Sobolev embedding.

### Synchronizing the frequencies

For every test the integrated wave is continuous in $x$ off zero by local $H^2$. If a trace has two distinct spectral points, two tests with disjoint frequency supports give nonzero pairings. Using countably many tests and their continuous representatives, such a pair would remain nonzero on an open ball, contradicting the positive-measure hypothesis and the preceding collapse. Hence almost every point of the slab has a zero or single-frequency trace, with boundedness as before. We can shrink the slab to avoid $0$ throughout this step.

For a nonzero wave on this smaller slab, choose a smooth compact frequency multiplier $L_0$ so that $p_0=L_0 z$ at time zero is nonzero on some ball. Such a multiplier exists by a countable exhaustion and the trace description. At a.e. point there,
$$
 p_0(t,x)=p_0(0,x)e^{-i\lambda(x)t},\qquad
 \lambda(x)=i\partial_t p_0(0,x)/p_0(0,x).
$$
On a smaller ball the quotient is real and locally $H^2$, by the uniform convolution bounds and the lower bound on the denominator. The identity holds for all times as an equality of spatial functions by continuity. Differentiating in space, the uniform $H^1$ bound for $p_0(t)$ implies $p_0(0)\nabla\lambda=0$ by dividing by $t$ and letting $t\to\infty$. Thus $\lambda$ equals a single number $\nu$ there, and the original $z$ has that frequency on this ball.

On the slab the pointwise trace description gives $\partial_t z=-i\lambda(x)z$ pointwise in the temporal distribution sense, defining $\lambda$ arbitrarily at zero traces. To see that $P$ is static wherever the wave is nonzero, one can localize as follows. The open sets $\{p_0(0)\ne0\}$ from a countable exhaustion cover the nonzero traces up to null sets. On each small ball as above $z=e^{-i\nu t}f(x)$ with a locally fixed frequency. Substitution into the equation shows $P(t,x)f(x)$ is independent of time there. Taking a countable subcover gives $Pz=P_*z$ a.e. on the slab, with $P_*(x)=\int_0^1 P(s,x)\,ds$ locally bounded.

Average $e^{i\nu t}z(t)$ on $[0,T]$, using the frequency from the first ball. This converges in local $L^2$ by dominated convergence since the modulus is fixed a.e. in time and spatially locally square integrable. The limit $g$ agrees with the nonzero profile on that ball and is zero wherever the trace lacks frequency $\nu$. Averaging the linear equation with potential $P_*$ gives
$(-\Delta+P_*-\nu)g=0$ on the slab, the endpoint term being $O(T^{-1})$ in $L^2$. No open ball can have $g=0$ by elliptic unique continuation. A second occupied frequency would give just such a ball by the same filtered quotient argument. Hence $z(t)=e^{-i\nu t}g$ throughout the slab. For a.e. pair of times the difference of $P$ vanishes on the dense open set where the continuous $g$ is nonzero, and thus everywhere in the slab by spatial continuity. Equivalently $P=P_*$ there a.e.

For completeness, the elliptic fact used here for $H^2_{\rm loc}$ solutions and locally bounded coefficients follows from the estimate
$$
 \|r^{-\sigma}h\|_{L^2(dx/r^3)}
 \le (2/\sigma)\|r^{-\sigma}r^2\Delta h\|_{L^2(dx/r^3)}
$$
for positive half-integers $\sigma$ and compactly supported $H^2$ functions away from the chosen center. In $\log r$ and spherical harmonics the conjugated multiplier factors as
$(i\xi+\sigma-\ell)(i\xi+\sigma+\ell+1)$, with modulus at least $\sigma/2$. Cut off the solution in any relatively compact concentric ball centered in a zero neighborhood. Absorb the bounded potential for large $\sigma$. With cutoff errors at radii $\ge d$, comparison on radii $\le d'<d$ and $\sigma\to\infty$ forces vanishing there. Overlapping balls give the claim on a connected domain.

If instead the wave vanishes throughout the smaller slab, the scalar version of the following continuation argument gives $v=0$ globally.

## 4. Propagation from a slab

We prove the continuation needed for A. For a fixed shift $s$ set
$$
 z_1=z(t+s),\quad z_2=e^{-i\nu s}z(t),\quad w=z_1-z_2,\quad
 q=P(t+s)-P(t).
$$
On the slab both $w,q$ vanish. On all space
$$
 (i\partial_t+\Delta)w=P(t+s)w+qz_2,\qquad
 -\Delta q=4\pi\operatorname{Re}((\bar z_1+\bar z_2)w).          \tag{5}
$$
Here $q$ is real, with no nuclear term. We also allow the scalar case with $q=0$ and only the first equation, for a wave vanishing on a slab. We have $\nabla q$ uniformly in $L^2_x$ and $q$ uniformly in $L^2_x$ on each bounded-width parallel strip reaching from the original slab to a finite plane, by integration in the normal direction from the zero region. This argument does not require global square integrability of $q$.

Write $y$ for the normal coordinate, $x'$ for the two transverse coordinates. Choose $y=0$ inside the slab, and prove vanishing toward $y>0$. Fix any $d>0$. Let $\chi$ be a smooth cutoff that rises to one within the zero region on the negative side, equals one from $0$ to $d$, and falls to zero on $[d,d+1]$. Let $\eta_T(t)=\eta(t/T)$ for a smooth compactly supported function equal to one on $[-1,1]$. Write
$$
 W=e^{-\tau y}\chi\eta_T w,\qquad Q=e^{-\tau y}\chi\eta_T q,\qquad
 D_\tau=\Delta+2\tau\partial_y+\tau^2,\quad L_\tau=i\partial_t+D_\tau.
$$
Use spacetime $L^2$ norms in this section and $\tau,T\ge1$. The conjugated equations have the form
$$
 L_\tau W=P(t+s)W+z_2 Q+E_w,\qquad
 -D_\tau Q=4\pi\operatorname{Re}((\bar z_1+\bar z_2)W)+E_q.
$$
The cutoff errors obey
$$
 \|E_w\|_2+\|E_q\|_2\le C_d(e^{-\tau d}\sqrt T+T^{-1/2}).         \tag{6}
$$
Indeed the spatial errors involve $\chi''$ and $2\chi'\partial_y$ **before** applying the weight, so there is no derivative of the weight in (6). The wave time error uses $\eta_T'$. All terms are in $L^2$ for finite $T,\tau$ by the energy bounds, Hardy and the potential estimates.

**Wave estimate.** For functions supported in a strip of width $l$,
$$
 2\tau\|\partial_y W\|_2\le\|L_\tau W\|_2,\qquad
 \|W\|_2\le \frac l{2\tau}\|L_\tau W\|_2.                        \tag{7}
$$
Indeed the symmetric and skew parts are orthogonal in the real inner product by Fourier transformation, followed by the one-dimensional Poincaré bound. In addition
$$
 \||x|^{-1}W\|_2\le C_l \tau^{-1/2}\|L_\tau W\|_2.               \tag{8}
$$
Here are details to handle the singular plane crossing. For real $\lambda$ and $A>0$ the free resolvent $R=(-\Delta-\lambda-iA)^{-1}$ satisfies
$\||x|^{-1}R\|_{2\to2}\le 2/\sqrt A$ on spatial $L^2$. Its kernel in three dimensions is $e^{i\sqrt{\lambda+iA}|x-y|}/(4\pi|x-y|)$ with positive imaginary part of the square root (by the radial fundamental solution and its flux at zero). Thus the kernel is dominated in modulus by the Newton inverse of $-\Delta$. By Hardy,
$\||x|^{-1}(-\Delta)^{-1/2}\|\le2$, so the norm of $|x|^{-1}R|x|^{-1}$ is at most 4 by domination. Since $RR^*=(\operatorname{Im}R)/A$, the claimed bound follows by squaring, initially with truncated weights. After Fourier transform in time take $\lambda=\omega+\tau^2$ and $A=\tau$. The symmetric part of $L_\tau$ has norm on $W$ at most $\|L_\tau W\|_2$, and $\tau\|W\|_2$ is controlled by (7). This proves (8), also for a translated singularity.

**Field estimate.** Set $B=(\tau^2-\Delta_{x'})^{1/2}$. We claim
$$
 \|BQ\|_2\le C_l \tau\|B^{-1}D_\tau Q\|_2.                       \tag{9}
$$
On transverse frequencies $|\xi'|\le2\tau$, use $B^2\le5\tau^2$ and (7) for $B^{-1}Q$ with the time derivative omitted. The transverse projection preserves normal support. On $|\xi'|>2\tau$ the absolute real part of the spatial symbol is at least $|\xi'|^2-\tau^2\ge(3/5)(\tau^2+|\xi'|^2)$. This gives (9) even with factor one in place of $\tau$ on that region.

For either multiplier $m=z_j$ or its conjugate we have
$$
 \|mQ\|_2\le C\tau^{-1/2}\|BQ\|_2,\qquad
 \|B^{-1}(mW)\|_2\le C\tau^{-1/2}\|W\|_2.                       \tag{10}
$$
Indeed $\sup_y\|m(y,\cdot)\|_4^4\le4\|\partial_y m\|_2\|m\|_6^3$ in space at each time by integration along $y$ and approximation. On each transverse plane the two-dimensional Sobolev interpolation inequality gives $\|Q\|_4^2\le C\|Q\|_2\|\nabla_{x'}Q\|_2\le C\tau^{-1}\|BQ\|_2^2$. Integrate in $y,t$ and use duality. Applying (9)–(10) to the field equation and using $\|B^{-1}\|\le1/\tau$ gives
$$
 \|z_2 Q\|_2\le C_l\big(\|W\|_2+\tau^{-1/2}\|E_q\|_2\big).      \tag{11}
$$
These estimates use only Plancherel and weak derivatives. In particular (7) holds on the indicated graph domain by the pointwise Fourier symbol identity, without separate $L^2$ assumptions on the time derivative and Laplacian.

Use (7), (8), (11) in the wave equation. The coefficient of $\|L_\tau W\|_2$ on the right is at most $C_l(\tau^{-1/2}+\tau^{-1})$, so for all sufficiently large $\tau$ it can be absorbed. Equations (6) and (7) then imply, for $0<d'<d$,
$$
 \|w\|_{L^2(|t|\le T,\,0<y<d')}
 \le C_d \tau^{-1}e^{\tau d'}(e^{-\tau d}\sqrt T+T^{-1/2}).
$$
**Choice of cutoff.** First take $d'<d/2$ and $T=e^{\tau d}$. The right side tends to zero and every fixed finite time interval is eventually included. Since $d$ is arbitrary this proves vanishing on the entire positive side. Reverse the normal for the other side. In the scalar case simply omit the field terms.

This proves $z(t+s)=e^{-i\nu s}z(t)$ globally for every fixed $s$, with equality for all $t$ by continuity. Hence $|v|$ and $U$ are fixed. For nonzero $\phi$, substituting $v(t)=e^{-i(\nu t+\theta(t)-\theta(0))}\phi$ into (1) shows $\nu+\theta'(t)$ is constant a.e. by pairing with any test having nonzero pairing with $\phi$. This yields (2) up to the sign and lower bound in Section 6.

## 5. An independent radial test

### 5.1. A differential identity for enclosed mass

For radial data use $f(t,r)=\sqrt{4\pi}\,r v(t,r)$, a bounded trajectory in $H^1_0(0,\infty)$ by radial integration by parts and density. Define
$$
 \rho=|f|^2=M_r,\qquad J=\operatorname{Im}(\bar f f_r),\qquad K=|f_r|^2.
$$
Here $\rho$ is mass per unit radius. Newton's formula (spherical average $1/\max(r,s)$) and (1) give
$$
 if_t=-f_{rr}+Uf,\qquad U_r=(Z-M)/r^2,\qquad
 M_t=-2J,\quad J_t=\tfrac12\rho'''-2K'-\rho U_r.                 \tag{12}
$$
Primes are radial derivatives. The flux formula follows from the weak continuity equation tested against radial cutoffs constant at zero, then integrated against radius tests. Explicitly for a test $\psi(r)$ use $\int_r^\infty\psi(s)\,ds$ as the spatial weight, so no flux constant is left at the origin. For smooth functions the momentum equation follows from
$J_t=\operatorname{Re}(\bar f f'''-\bar f'' f')-\rho U_r$.
For energy solutions mollify the equation in space and time on interior cylinders. If the smoothed forcing is $G=(Uf)_{\rm sm}$, its contribution is $\operatorname{Re}(\bar G f_{\rm sm}'-\bar f_{\rm sm}G')$. Both smoothed functions converge in local $L^2_t H^1_r$ since $U,U_r$ are locally bounded away from zero radius. This proves (12) distributionally. We also have the a.e. identity
$$
                         \rho K=\rho'^2/4+J^2.                   \tag{13}
$$

Let $I\subset(0,R)$ be any open interval on which all $M(\cdot,r)$ have a common finite spectral bound $[-B,B]$. Take $B$ minimal, with bound zero for the identically zero family. The functions $M,\rho$ are continuous in $r$, uniformly bounded and continuous in time, and the common band passes to $\rho$ by distributional differentiation and continuity. Write $C\le B$ for its minimal symmetric bound. The spectrum of $J$ lies in $[-B,B]$ by (12).

On each relatively compact subinterval, $\rho$ is uniformly $H^1$ and $M$ uniformly $H^2$. Band limitation means convolution with a Schwartz kernel equal to one in frequency on a neighborhood of the band reproduces the function, so all time derivatives are bounded in those same spaces. In particular $J,J_t$ are locally bounded in $H^2$ in space. From (12),
$$
                       (\rho''-4K)'=2J_t+2\rho U_r.
$$
This gives uniform local $W^{2,1}$ bounds for $\rho$. Indeed the primitive on the right is bounded on a compact subinterval, the integration constant is controlled by pairing $\rho''-4K$ with a fixed smooth test of integral one, and $K$ is bounded in $L^1$. These assertions hold for a.e. time by testing on a countable dense family. Filtering now reproduces $\rho$ also as a smooth function of time with values locally in $W^{2,1}$, with the same spectral bound $C$ (use the injective embedding into distributions, or integrate the weak derivatives against tests).

Multiply the momentum equation by $\rho^2$ and eliminate $\rho^2K'$ via $\rho(\rho K)'-\rho'(\rho K)$. This yields
$$
 \rho^2 J_t=\tfrac12\rho^2\rho'''
 -\rho\rho'\rho''-4\rho JJ'+\tfrac12(\rho')^3+2\rho'J^2
 -\rho^3(Z-M)/r^2.                                             \tag{14}
$$
No positivity away from nodes is needed. For rigor, products with derivatives of $L^1$ functions here are defined by one integration by parts. In one dimension $W^{2,1}$ embeds locally into $C^1$, and $\rho''-4K$ has the displayed weak derivative. This justifies multiplying the identity and using the product rule with (13), even at zeros.

### 5.2. Spectral contraction and removal of the uniform bound

In (14) all terms other than $\rho^3 M/r^2$ have upper spectral endpoint at most
$$
                  D=\max(2C+B,3C,C+2B)=C+2B .
$$
This is first an inclusion in spatial distributions, by the continuous multilinear maps just justified on compact subintervals. It holds pointwise in radius for $\rho^3 M$ by continuity after temporal testing. All the functions here are real, so nonempty spectra are symmetric.

Let $c(r),b(r)$ be the upper endpoints of $\rho,M$, taking zero for empty spectra. They are lower semicontinuous because a nonzero frequency test at a point persists nearby. If $C>0$, take $0<\epsilon<C$. On an open subinterval $c(r)>C-\epsilon$. Somewhere in that subinterval $b(r)>C-\epsilon$ as well, since otherwise differentiating $M$ in $r$ would confine $\rho$ there to the smaller band. At this radius the convolution theorem gives
$$
               4(C-\epsilon)<3c(r)+b(r)\le C+2B.
$$
Thus $C\le 2B/3$, also true if $C=0$.

If $B>0$, the part of $M$ above $2B/3$ in frequency is spatially constant on $I$ because $M_r=\rho$. More precisely, every frequency test supported in $(2B/3,\infty)$ gives a constant function of $r$ there. Tests arbitrarily near $B$ have nonzero values somewhere, hence everywhere. Therefore $b(r)=B$ on $I$ and also at any endpoint in $(0,R)$ by continuity of those tests. The endpoint assertion includes the upper bound by closedness of common spectral support. The same constancy is automatic for $B=0$.

Now allow $b(r)=\infty$. Let $S_0$ be the relatively closed set in $(0,R)$ of points without a neighborhood of uniformly finite bound. On each component of its complement, $b$ is locally constant by the preceding argument, hence constant and finite, with the same value at its interior endpoints. Consequently $S_0$ has no isolated points, since at an isolated point the two neighboring intervals and the point itself would have a common finite bound.

If $S_0$ were nonempty it would be a locally compact Baire space, covered by the relatively closed sets $\{b\le n\}\cap S_0$ and at most countably many singleton exceptions by hypothesis. No singleton has relative interior. Thus some open interval $I_0$ meeting $S_0$ has $b\le n$ on $S_0\cap I_0$. Any complementary component meeting $I_0$ has an endpoint in $S_0\cap I_0$ on the way to a fixed point of that intersection. Its constant bound is at most $n$ too. This contradicts the definition of $S_0$. Hence $b$ is constant and finite on $(0,R)$. A positive constant is impossible, since a nonzero constant high-frequency test would persist down to $r=0$, where $M(t,r)\to0$ by dominated convergence in the time test. Thus $M$ is independent of time on $(0,R)$ by boundedness and singleton spectral support.

### 5.3. Recovering the radial wave

On the core $(0,R)$, $\rho$ is static and $J=0$. If $\rho$ is nonzero somewhere, choose an open interval $I_1$ compactly inside the core with $\rho$ bounded below there, and $r_0\in I_1$. Set
$$
 g(t,r)=\exp\left(i\int_0^t U(s,r_0)\,ds\right) f(t,r),\qquad
 H(t,r)=U(t,r)-U(t,r_0).
$$
Then $ig_t=-g''+Hg$, and $H$ is static on the core by (12). On $I_1$ the quotient $g/\sqrt\rho$ has zero spatial derivative by $J=0$ and the fixed modulus. Thus $g(t,r)=a(t)\sqrt{\rho(r)}$ there with $|a|=1$. This holds for all $t$ by continuity. Testing the equation against a real smooth function with nonzero pairing with $\sqrt\rho$ gives $ia'=\nu a$ with real constant $\nu$.

For each fixed $s$ compare $g(t+s)$ and $e^{-i\nu s}g(t)$, writing $w$ for their difference and $q=H(t+s)-H(t)$. They vanish on $I_1$ and
$$
 (i\partial_t+\partial_r^2)w=H(t+s)w+qe^{-i\nu s}g(t),\qquad
 -(r^2 q')'=|g(t+s)|^2-|g(t)|^2 .
$$
On any finite interval away from zero put $k=rq$. Then $-k''$ is the density difference divided by $r$, bounded by a constant times $|w|$. The wave coefficients multiplying $w,k$ are bounded there by one-dimensional Sobolev embedding and (12). Both unknowns are uniformly locally $H^1$. A direct one-dimensional version of (7) applies to both, with the time derivative omitted for $k$.

To spell out the localization when an endpoint is close, place the rising edge inside $I_1$, use a cutoff ending before that endpoint and take $d$ in the available interval as in Section 4. Both weighted norms are controlled by $C/\tau$ times their sum plus cutoff errors (6) times $C/\tau$. Absorb the sum, take $T=e^{\tau d}$, and conclude vanishing out to $d'<d/2$. Recenter inside the enlarged zero region and repeat in either direction. On any fixed compact path inside $(0,\infty)$ this takes finitely many steps by using lengths smaller than its distance from the endpoints. If the entire core was zero, apply the scalar argument to $f$ directly. Thus either $f=0$ or $g(t)=e^{-i\nu t}g(0)$ globally. Now $U$ itself is static, and undoing the gauge gives (2) with $\mu=\nu+U(0,r_0)$ subject to the sign proof below. The original three-dimensional equation supplies the distributional identity also at the nucleus.

## 6. Frequency sign without a pointwise decay assumption on the field

For zero take $\mu=0$. For nonzero $\phi$ the eigenvalue is real by testing against $\phi$. Write $n=|\phi|^2$, $V=|x|^{-1}*n$, $r=|x|$. Completing the square in $\|\nabla\phi+(Z/2)(x/r)\phi\|_2^2$ gives the lower bound in (2). We have $\phi\in H^2$ by Hardy and bounded $V$. Also $V(x)\to0$ uniformly at infinity. Indeed approximate $\phi$ in $H^1$ by compactly supported smooth functions and use the uniform difference estimate in Section 2.

We give a direct proof of $\mu\le0$ for this self-consistent potential. It avoids inferring a uniform Coulomb asymptotic or a radial derivative decay rate from $H^1$ alone. Suppose $\mu>0$. For a positive even integer $p\ge2$ and $L>0$ put
$$
 a(r)=\frac{r^p}{1+(r/L)^p},\qquad h=r a',\qquad X(x)=a(r)x .
$$
Both $a,h$ are bounded for fixed $L$, and $DX=aI+h\,\hat x\otimes\hat x$ is nonnegative. The stationary virial identity gives
$$
 \begin{aligned}
 0={}&2\int a|\nabla\phi|^2+2\int h|\partial_r\phi|^2
 -\tfrac12\int\Delta(3a+h)n-Z\int (a/r)n\\
 &+\tfrac12\iint n(x)n(y)
       \frac{(X(x)-X(y))\cdot(x-y)}{|x-y|^3}\,dx\,dy .
 \end{aligned} \tag{15}
$$
To justify it, first truncate $X$ by a smooth radial cutoff at radius $A$ equal to one inside $A$ and zero beyond $2A$. Test the eigenvalue equation with $2X\cdot\nabla\phi+(\operatorname{div}X)\phi$ for this truncated field, taking real parts. Integration by parts in the kinetic term gives $2\operatorname{Re}\int\partial_j\bar\phi\,\partial_j X_k\,\partial_k\phi-\tfrac12\int\Delta\operatorname{div}X\,n$. The potential gives $-\int X\cdot\nabla U\,n$ by the product rule, with the nuclear singularity integrable by Hardy. Symmetrize the Hartree term before removing the cutoff. The truncated vector fields have uniformly bounded first and third derivatives for fixed $p,L$ and $A\ge1$, by the explicit rational weight and cutoff scaling. The symmetrized integrand is dominated by a constant times $n(x)n(y)/|x-y|$. Dominated convergence yields (15). Its double integral is nonnegative by monotonicity of $X$.

Testing instead with $a\phi$ gives
$\int a|\nabla\phi|^2=\int [a(\mu+Z/r-V)+\tfrac12\Delta a]n$.
Using this in (15) and dropping the nonnegative term yields
$$
 0\ge \int a(2\mu+Z/r-2V)n+
 2\int h|\partial_r\phi|^2-\tfrac12\int(\Delta a+\Delta h)n.       \tag{16}
$$
The radial Hardy inequality applied to $\sqrt h\,\phi$ gives
$$
 2\int h|\partial_r\phi|^2
 \ge \int \left(\frac{h}{2r^2}+\Delta h-\frac{(h')^2}{2h}\right)n .
$$
Indeed expand $2\int|\partial_r(\sqrt h\,\phi)|^2$ and integrate the mixed term by parts. The radial inequality follows by expanding $\|\partial_r b+b/(2r)\|_2^2\ge0$. These operations follow by approximation off zero since for fixed $p,L$ the weight $\sqrt h$ is bounded Lipschitz and all displayed coefficients are bounded near zero and infinity. With $D=r\partial_r$, the remaining coefficient after subtracting $\tfrac12(\Delta a+\Delta h)$ equals
$$
 \frac{h}{2r^2}D^2\log h
 =-\frac{p^3 r^{p-2}(r/L)^p}{(1+(r/L)^p)^4},                    \tag{17}
$$
using $\Delta a=h'/r+h/r^2$. In particular it tends to zero as $L\to\infty$ and is bounded in absolute value by $p^3r^{p-2}$.

Choose $R_0>0$ with $2\mu+Z/r-2V\ge\mu$ outside $R_0$. If $\int r^{p-2}n<\infty$, the error in (17) tends to zero in the integral. From (16), bounding the negative part inside $R_0$ and increasing $L$ to infinity, we get
$$
       \mu\int_{r>R_0} r^p n\le 2\|V\|_\infty R_0^p\|\phi\|_2^2 .
$$
Starting from finite mass, this proves the estimate for all positive even $p$ by induction, without assuming any moments initially. Comparing on $r>R_1>R_0$ and sending $p\to\infty$ gives compact support. The elliptic continuation argument in Section 3 on $\mathbb R^3\setminus\{0\}$ then implies $\phi=0$, a contradiction. This completes both theorems.

## 7. Verification scope

The accompanying program uses exact polynomial operations over rational numbers. It verifies the field cancellation, the two endpoint comparisons, the radial momentum and kinetic eliminations, algebraic estimates in the strip argument, and the weighted Hardy remainder including its truncation. It runs deliberately damaged variants through the same tests. These checks concern finite identities and implications. The compactness, Sobolev, distributional, category, and unique continuation arguments and all uses of external theorems are mathematical parts of the proof above. They have no machine-checked formalization in this package.
