# From weak-trimer spectroscopy to a test of NaK₂ Raman transfer

**PC-8934 (PC-008934) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

There are two distinct experimental ambiguities. A two-colour resonance can originate in the residual atom–molecule continuum. Even a resonance starting in a weak trimer can give a misleading impression of how efficiently a particular final state can be populated. I give quantitative tests for both.

* From ten public $^{23}\mathrm{Na}^{40}\mathrm{K}_2$ binding energies I determine the **exact minimax threshold for discriminating the two origins** in a specified bounded-error, bounded-curvature model. For every curvature budget, at most three of the fields suffice for the best uniform guarantee possible from all ten. Piecewise quadratic witnesses prove the converse.
* For a stationary lossy manifold with two fixed optical coupling vectors, I derive a **spectroscopy formula for the supremum of coherent one-way population** over arbitrary two-envelope pulses. In the reciprocal case the only spectral inputs for that supremum are the upper and lower extrema of a weak two-colour loss response as functions of carrier frequency. I prove attainability in the long-time limit by synthesizing the two envelopes, including their phases. A dissipative error estimate also gives a finite-duration sufficient condition.
* Under explicit, unmeasured optical conditions, the construction gives over 73.3% population in a selected branch and over 70.9% retention of a specified kinetic phase-space density at a 100 nK design point. This bound allows velocity selection. I give a separate prescription for measuring those quantities.

The first result uses experimental **weak-state** data. No new Raman line, absolute ground assignment or deep-trimer density measurement is reported. The second and third results are conditional on the selected branch and on the dynamical model.

## 1. Physical scope and notation

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008934/) requires the lowest rotational and vibrational level on the ground electronic surface, plus ultracold motion and a measured phase-space density (PSD). Write $F$ for one weak magnetoassociated trimer and $G$ for one candidate deep sublevel. The intended $G$ is in the $1\,{}^2A'$ ground manifold, with all vibrations in the ground level and zero end-over-end molecular rotation in spin-free notation. The electron spin must still be coupled in assigning the observed levels. The spin-inclusive angular momentum can be nonzero even at zero rotation. Hyperfine purity is an additional experimental specification.

The [magnetoassociation experiment](https://doi.org/10.1126/science.ade6307) gives a scale of about 4,000 weak trimers and peak PSD about 0.05. The [photoassociation experiment, Fig. 3 and Table I](https://arxiv.org/pdf/2307.15917) reports loss features from a **scattering** entrance near 49 G. The [optical calculation, Sec. II and Tables III–IV, Fig. 7](https://arxiv.org/pdf/2508.18010) uses $^{39}$K for the rovibrational calculation. Its two wells and stronger transitions to a level localized near the other minimum make the brightest feature a poor assignment criterion. Its wavelengths around 1198 and 1212 nm are search guides. No calculated line strength is transplanted to $^{40}$K. The [review, Sec. 3 below Fig. 4](https://arxiv.org/pdf/2607.25519) distinguishes the association experiments from the proposed optical step.

Section 2 uses frequencies in cycles per second. Sections 3–5 use generators in inverse seconds with angular frequency detunings, and amplitude loss rates unless specified. Section 6 restores explicit $2\pi$ factors.

## 2. A sharp test of the initial state using the measured binding curve

### 2.1 Data and uncertainty model

Use the [public workbook DataS1.xls](https://zenodo.org/records/7247988), sheet **Fig2**, A2:C11. The retrieved file was 41,472 bytes with SHA-256
`961dac1a2c00d2fec5868f1e6870978302addadedd1b89b85ffd854730f347f1`.
The second column of the sheet has negative sign. Below, $b_i$ is its magnitude rounded to nearest 0.001 kHz, and $s_i$ is the reported standard error rounded **up** to 0.001 kHz. Fields are taken at the reported hundredths of a gauss.

| $i$ | $B_i$ (G) | $b_i$ (kHz) | $s_i$ (kHz) |
|---:|---:|---:|---:|
|0|44.37|1477.720|4.834|
|1|44.87|855.740|3.281|
|2|45.07|659.968|3.504|
|3|45.27|513.983|5.672|
|4|45.46|407.358|3.167|
|5|45.77|223.805|8.327|
|6|46.05|144.192|5.708|
|7|46.44|74.494|4.013|
|8|46.76|39.533|5.623|
|9|46.95|26.105|4.871|

Define independent uncertainty intervals $[L_i,U_i]=b_i\pm(3s_i+0.001)$ kHz. These are declared robustness budgets. A standard error alone implies no such deterministic guarantee or simultaneous coverage probability. The extra hertz covers tabulation rounding. A new apparatus should remeasure the binding curve or bound its field and frequency offsets. Unbudgeted systematics invalidate the numerical guarantee.

For stimulated emission into Stokes after pump absorption, measure $Y_i=\nu_S-\nu_P$ on the same reproducibly tracked branch, correcting for known recoil and shifts. If the free threshold energy is $E_{\rm th}$, the trimer has energy $E_{\rm th}-h b_i^{\rm true}$. The two hypotheses are therefore

$$
 H_0:\ Y_i=f_0(B_i)+e_{0i},\qquad
 H_F:\ Y_i=f_F(B_i)-\beta_i+e_{Fi},\qquad
 \beta_i\in[L_i,U_i].
$$

Here $f$ includes the threshold-to-final energy difference divided by $h$, and residual smooth shifts. Allow **different** nuisance curves for the hypotheses, arbitrary offset and slope, a Lipschitz derivative with constant at most $K$ in kHz/G², and $|e|\le E$ per center in kHz. Equivalently $|f''|\le K$ almost everywhere for these $C^{1,1}$ curves. Calibration, changes in the sampled collision energy, field errors translated into frequency, density effects and line pulling must fit the budgets. A near crossing may violate the curvature bound. The argument requires one branch across the chosen fields, with a detectable $F$ sample there. Neither $K$ nor $E$ is measured here.

### 2.2 Exact minimax theorem

For $i<j<k$ let $a=B_j-B_i$, $c=B_k-B_j$ and set

$$
 C_{ijk}Y=Y_j-\frac{cY_i+aY_k}{a+c},\qquad
 W_{ijk}=\frac{cL_i+aL_k}{a+c}-U_j .
$$

**Theorem 1.** For the table above, the sets of possible observations are disjoint exactly when

$$
 E<E_*(K),\qquad
 E_*(K)=\max\left(0,\max_{i<j<k}\frac{W_{ijk}-Kac}{4}\right),\quad K\ge0. \tag{1}
$$

When $E_*>0$ any maximizing triple alone achieves this worst-case threshold. This concerns **uniform** discrimination. Particular observations can remain decisive above the threshold, or can reject both models.

**Separation.** Subtract the affine interpolant and compare with the two quadratics of second derivative $\pm K$ that have the same endpoints. Convexity gives $|Cf|\le Kac/2$. Also $|Ce|\le 2E$. Thus $H_0$ gives $CY\le Kac/2+2E$, whereas $H_F$ gives $CY\ge W-Kac/2-2E$. This proves the strict direction of (1). The factor four results from allowing both fits their own errors.

**Example.** With $K=100$, choose fields 44.37, 45.27 and 46.95 G. The contrast is

$$
 Y_3-\tfrac{28}{43}Y_0-\tfrac{15}{43}Y_9.
$$

Here $W=425.800953\ldots$ kHz and $E_*=68.650238\ldots$ kHz. At $E=60$ the continuum upper limit is 195.6 kHz and the trimer lower limit exceeds 230.2 kHz. A value between them is a model failure. A value outside the gap excludes at least one origin, subject to the other consistency checks. These are design limits for a future contrast measurement.

**Converse.** Overlap is equivalent to the existence of a difference curve $H=f_F-f_0$ satisfying

$$
 |H''|\le 2K,\qquad L_i-2E\le H(B_i)\le U_i+2E. \tag{2}
$$

Indeed choose $\beta_i$ by clamping $H(B_i)$ to the binding interval, take $f_F=H/2$, $f_0=-H/2$, and $e_{0i}=-e_{Fi}=(H(B_i)-\beta_i)/2$. This constructs identical data. Necessity follows by subtraction.

The following finite witness proves (2) for the entire graph of (1). Each row gives a knot and the active constraint immediately to its right. The displayed numbers are rounded. **Exact** knots are zero and the intersections of successive affine functions in the last column of this table, where the final function is zero.

|row|$K$|$E_*$|triple defining $(W-Kac)/4$|
|---:|---:|---:|:---|
|0|0|108.257725|0,4,9|
|1|64.495502|82.070939|0,3,9|
|2|137.469902|54.486616|0,2,9|
|3|210.830333|30.351034|0,2,8|
|4|231.108881|24.353653|0,2,7|
|5|304.180204|6.834803|0,2,6|
|6|308.589885|6.078543|0,2,4|
|7|397.652788|0|zero|

At each knot use the indicated $k$ (use $k=4$ in the last row). Start with

$$
 H(B_0)=L_0-2E_*,\quad H'(B_0)=
 \frac{L_k-L_0}{B_k-B_0}-K(B_k-B_0).
$$

On $[B_j,B_{j+1}]$ take $H''=2u_j$. Set every $u_j=K$ with the following exceptions, in the table's units.

* Rows 5 and 6 use $u_7=u_8=K-300$.
* Row 7 uses $(u_4,u_5,u_6,u_7,u_8)=(150,330,200,0,0)$.

Continue values and first derivatives across knots by adding $H'\Delta+u_j\Delta^2$ and $2u_j\Delta$, respectively. The verifier checks all 80 interval inclusions and all curvature bounds by rational arithmetic. It also compares every one of the 120 lines with the envelope at every knot and checks both adjacent supports there. Affineness extends the comparisons between knots. For larger $K$ all triple lines decrease. Linear interpolation **of the witness functions** between rows preserves (2), since the budgets interpolate affinely too. Beyond the last row use its witness unchanged. Increasing $E$ only enlarges the boxes. This proves the converse, including equality. The sufficiency of triples in (1) is proved for this specific table, with no general assumption that three-point inequalities characterize bounded-curvature interpolation.

### 2.3 How to set a curvature budget

One sufficient check for a simple isolated eigenbranch of a twice differentiable Hermitian frequency matrix $M(B)$ with gap $g>0$ is

$$
 |\nu''|\le \|M''\|+2\|(1-P)M'\psi\|^2/g,\quad P=|\psi\rangle\langle\psi|.
$$

Differentiate the eigenvalue equation in parallel-transport gauge, bound the inverse on the orthogonal complement by $1/g$, and differentiate $\nu'=\langle M'\rangle$. Sum bounds for the threshold constituents and final branch and include systematic shifts. This requires independent spectroscopic bounds across each interval. A broad estimate from the same three candidate points would be circular. Simultaneous free and bound references to the same final line, if available, can cancel the unknown final contribution much more directly.

The test discriminates the **origin**. Any deep vibrational impostor with the same entrance shift can pass. A separate assignment is indispensable.

## 3. How much coherent transfer can two-colour spectroscopy certify?

### 3.1 Model

Fix the field, polarization, momentum class and one final sublevel. Use the rotating-wave model for two endpoint amplitudes $x=(x_1,x_2)=(F,G)$ and a finite excited vector $e$. Absorb a fixed factor of $i$ into $e$. In a frame with endpoint phases removed,

$$
 \dot e=-A e+Vu,\quad w=V^\dagger e,\quad
 u_j=c_j x_j,\quad \dot x_j=-\bar c_j w_j,\qquad
 A=D+iH,\ D=D^\dagger\ge dI>0,\ H=H^\dagger.                 \tag{3}
$$

$V=(v_1,v_2)$ has two nonzero columns, including half-Rabi frequencies at the allowed peak fields. $c_j$ are independently programmable complex envelopes of modulus at most one. $x(0)=(1,0),e(0)=0$. Couplings to many interfering lines, unequal widths, and mixing within the excited manifold are allowed. With $D$ an amplitude sink, the squared norm loss is $2e^\dagger D e$. Emitted or otherwise lost particles are excluded from the coherent yield. There is no direct endpoint coupling, extra long-lived storage state or recycling. Time-dependent endpoint detunings can be put in the phases of $c_j$. A varying excited-state Hamiltonian, additional polarizations with independent vectors, or coherent optical coupling of each laser to the wrong leg generally requires a different model.

Use the convention $e^{-i\omega t}$, and put

$$
 Z(\omega)=V^\dagger(A-i\omega I)^{-1}V,\quad
 a=\Re Z_{11},\quad b=\Re Z_{22},\quad
 B=Z_{12}/\sqrt{ab},\quad C=Z_{21}/\sqrt{ab}.
$$

Here $B,C$ are dimensionless optical entries, unrelated to the field or contrast in §2. The Hermitian part of $Z$ is $V^\dagger(A-i\omega I)^{-\dagger}D(A-i\omega I)^{-1}V$. Thus $a,b>0$ and $|B+\bar C|\le2$. Reciprocity here means $Z_{12}=Z_{21}$ in a suitable constant port phase convention. Real $V$ and real symmetric $D,H$ suffice. A magnetic field alone gives no license to assume reciprocity.

### 3.2 Weak spectrum

Hold a nonzero constant Stokes field $c_2$ and fix the pump carrier $\omega$. In the pump carrier frame add $-i\delta x_2$ to the endpoint equation. Linearize at vanishing pump with $x_1=1$, and take the stationary first-order response. This is well-defined because the unforced $(e,x_2)$ subsystem is dissipative and any undamped eigenvector must have $e=0$, hence $v_2 c_2 x_2=0$. Thus $w=Zu$ and

$$
 u_2=-Z_{21}u_1/(Z_{22}+i\delta/|c_2|^2).
$$

The initial-state depletion rate in this weak, quasistationary regime divided by its Stokes-off value $2a|c_1|^2$ is

$$
 L_\omega(\xi)=1-\Re\frac{BC}{1+i\xi},\qquad
 \xi=(\delta/|c_2|^2+\Im Z_{22})/b.                         \tag{4}
$$

The linear-response limit is taken after the auxiliary transient and before significant pump depletion. The ratio is of background-corrected **rates**. A fixed-duration raw loss fraction, the width of a Gaussian fit to a free-bound loss feature, and the depth of a single uncalibrated dip are unsuitable substitutes. Inhomogeneous broadening, unresolved endpoints and extra dephasing require separation or a validated model before applying (4).

Let $m_\omega$ and $M_\omega$ be the infimum and supremum of (4) over the whole two-photon scan, including the baseline. For $r=\Re(BC)$, $p=|B|$, $q=|C|$,

$$
 m=1-(r+pq)/2,\qquad M=1-(r-pq)/2.                          \tag{5}
$$

Indeed the subtracted term is $(r+\xi\Im(BC))/(1+\xi^2)$, a real Rayleigh quotient on $(1,\xi)$. In the reciprocal case write $B=C=X+iY$. Then $m=1-X^2$, $M=1+Y^2$. The dispersive part can make the maximum large even with no dip. For pulse design one also needs $a,b$ and the complex response at the chosen carrier. In the ideal reciprocal model one can recover $BC$ from a calibrated line shape, take a square root up to an irrelevant sign of the target ket, measure $a$ by weak pump loss, $b$ and $\Im Z_{22}$ by the fitted width parameter and center versus Stokes power, and $\Im Z_{11}$ by a pump light shift. Independent calibration is needed for degenerate or featureless fits.

### 3.3 Exact dynamical supremum

**Theorem 2.** In (3) with reciprocity, stable endpoints and unrestricted duration, the supremum of $|x_2(T)|^2$ over all envelopes is

$$
 \boxed{\ \sup_{\omega\in\mathbb R}\rho(\omega),\qquad
 \rho=\frac{\sqrt M-\sqrt m}{\sqrt M+\sqrt m}\ }.         \tag{6}
$$

There is no slow-pulse assumption in the upper bound. A single carrier with $M/m\ge ((1+s)/(1-s))^2$ suffices for supremal yield at least $s$ (interpret $m=0$ by continuity). The ratios for 50%, 80%, and 90% are 9, 81, and 361. A local failure of this test never excludes a better carrier. A global exclusion needs a certified response over all frequencies allowed by (3), including the tails. A supremum can be a limit at infinite detuning or infinite time. The model permits arbitrary phase modulation. Actual laser bandwidth may constrain it.

**Upper bound.** Shut both fields off at $T$, extend $u$ by zero, and allow $e$ to ring down. With

$$
 J_j=\int_{\mathbb R}2\Re(\bar u_jw_j)\,dt,
 \quad J_1=1-|x_1(T)|^2,\quad J_2=-|x_2(T)|^2,
$$

the causal convolution $u\mapsto w$ has Fourier multiplier $Z$. For $0\le t\le1$ (here $t$ denotes a proposed population ceiling), Parseval gives $tJ_1+J_2\ge0$ if at every frequency

$$
 \begin{pmatrix}2ta&tZ_{12}+\bar Z_{21}\\
 t\bar Z_{12}+Z_{21}&2b\end{pmatrix}\succeq0.
$$

The determinant divided by $ab$ is

$$
 4t-|tB+\bar C|^2
 =4t-(1+t)^2 X^2-(1-t)^2Y^2
 =(1+t)^2m-(1-t)^2M.                                         \tag{7}
$$

This is nonnegative exactly when $t\ge\rho$ in the indicated interval. Taking $t=\sup\rho$ gives $|x_2(T)|^2\le t J_1\le t$. The off-diagonal entries in the matrix come from **endpoint-resolved** power flows. Total norm loss alone cannot yield this conclusion.

**A choice of port amplitudes.** At a fixed $\omega$ with $0<s<1$ and $s\le\rho$, take

$$
 z=(1,z_2),\qquad
 z_2=-\sqrt{sa/b}\,\frac{\overline{sB+\bar C}}{|sB+\bar C|}.
$$

Define $L_j=2\Re(\bar z_j(Zz)_j)$, $\ell=L_1$. Then

$$
 sL_1+L_2=2a(2s-\sqrt{s}|sB+\bar C|)\le0,\qquad
 \ell\ge 2a(1-\sqrt{s})>0.                                  \tag{8}
$$

For the second inequality, $\Re[B\overline{(sB+\bar C)}]=(1+s)X^2-(1-s)Y^2$ and $|sB+\bar C|\ge(1+s)|X|$, with $|X|\le1$. Set $\sigma=-L_2/\ell$. Passivity and (8) give $s\le\sigma\le1$. The next section realizes this vector despite the bilinear constraint $u_j=c_j x_j$ and the empty target. That step is necessary for equality in (6).

### 3.4 Directionality and a finite-time upper bound

In general the fixed-frequency threshold is the smallest $t\in[0,1]$ with $4t\ge|tB+\bar C|^2$. The inequality holds at 1 and its feasible part in $[0,1]$ is an interval ending at 1. For $pq>0$ the threshold is

$$
 \rho_{\to}=(q/p)(\sqrt M-\sqrt m)/(\sqrt M+\sqrt m).
$$

To see this, multiply the determinant by $2pq$ to obtain
$2m(q+pt)^2-2M(q-pt)^2$. For $p=0$ the threshold is $q^2/4$, and for $q=0$ it is zero. The same supremum statement holds. At $s$ strictly below a positive threshold the vector above makes $sL_1+L_2<0$, and passivity then forces $\ell>0$. The construction in §4 works with that $\ell$, without the reciprocal lower estimate in (8). Approach the threshold from below.

The weak scan cannot by itself resolve direction. In units with $V=I$, take $A$ equal to the real matrix with diagonal $(1,1)$, upper entry zero and lower entry one, or its transpose. Both have $D\ge I/2$. Both give identical diagonal responses and $BC=0$ at every carrier. For the lower triangular choice $|C|=1$, $B=0$ at every carrier, so the forward supremum is $1/4$. The transpose gives zero. This example also illustrates why simply assuming a fixed optical phase is inadequate if mixing breaks reciprocity.

For a deadline $T$ and additional endpoint population loss rates at least $\gamma_j\ge0$, an optional upper test is

$$
 P_G(T)\le\inf_{\lambda\ge0}e^{\lambda T}
 \sup_\omega\rho_{\to}\!\left[
 V^\dagger(A+\lambda I/2-i\omega I)^{-1}V+
 \tfrac12{\rm diag}(\lambda+\gamma_1,\lambda+\gamma_2)\right].       \tag{9}
$$

Here the brackets mean use the matrix determinant test, with its own normalization. Scale all amplitudes by $e^{-\lambda t_{\rm phys}/2}$. The scaled endpoint losses in the integrated balances dominate $(\gamma_j+\lambda)\int|u_j^{\rm scaled}|^2$ since $|c_j|\le1$. Adding these smaller losses to each flow leaves the first flow at most one and the second at most minus the scaled yield. Parseval proves (9). This is an upper bound only. Loss rates alone need not determine the full spectrum in (9).

### 3.5 When a ceiling below unity survives arbitrary detuning

There is a useful dichotomy for the finite reciprocal model. With both columns nonzero, a strict ceiling below one in (6) holds **if and only if** $v_1^\dagger v_2=0$. To prove it, dependent columns give a rank-one Hermitian part and $m=0$ everywhere. For independent columns that part is positive definite at each finite carrier. In the reciprocal gauge put $R_Z=(Z+Z^\dagger)/2=\Re Z$. Then

$$
 \frac{M}{m}=1+\frac{|Z_{12}|^2}{\det R_Z},\quad
 Z=\frac{iV^\dagger V}{\omega}+\frac{V^\dagger A V}{\omega^2}
       +O(|\omega|^{-3}),\quad
 \omega^4\det R_Z\longrightarrow\det(V^\dagger D V)>0.
$$

If the overlap is nonzero the ratio diverges, while no finite carrier has $m=0$. For orthogonal columns the ratio has a finite limit at both ends and is continuous on the real axis, hence bounded. In this case one can maximize it by testing real stationary points of a rational function and its limit, treating a constant function separately. In particular, for an orthogonal pair the asymptotic value of $M/m$ is
$1+|v_1^\dagger A v_2|^2/\det(V^\dagger D V)$.

This has a practical warning for truncating a dense spectrum. Omitting one line can change an exact cancellation in the column inner product. Apparent perfect transfer at arbitrarily large detuning in a truncated model merits no extrapolation outside the measured spectral region. Also $a,b$ tend to zero there, so the constructive rate of §4 becomes small. The finite-carrier, finite-duration certificate below requires neither an extrapolated optimum nor a complete frequency scan.

### 3.6 A specific risk in using the NaK₂ line list

Rows 6 and 7 of [Table I](https://arxiv.org/pdf/2307.15917) have the same dominant circular polarization and reported centers 189.4101 and 189.4122 THz, separated by 2.1 GHz. Suppose **as a diagnostic model only** that two eigenlines with this splitting are the entire manifold, with equal homogeneous amplitude half-width $d$ in angular units and coupling vectors proportional to $(1,1)$ and $(1,-1)$. In the port-aligned basis the inverse response before port rescaling is

$$
 Z^{-1}=\begin{pmatrix}d-i\omega&iJ\\iJ&d-i\omega\end{pmatrix},
 \qquad 2J=2\pi\, (2.1\ {\rm GHz}).
$$

Real diagonal port rescaling drops out of (6). For a complex symmetric 2 by 2 matrix, $|Z_{12}|^2/\det(\Re Z)$ is invariant under inversion, by taking the Hermitian part of the inverse. Hence at **all** carriers

$$
 \frac{M}{m}=1+\frac{|Z_{12}|^2}{\det(\Re Z)}
            =1+(J/d)^2=1+(\Delta\nu/\Gamma_{\rm hom})^2 ,
$$

where $\Gamma_{\rm hom}=2d/(2\pi)$ is a Lorentzian population-line FWHM in Hz. The 80% target requires $\Gamma_{\rm hom}\le234.788$ MHz at this nominal splitting. With parallel instead of orthogonal coupling vectors the same single-leg strengths give $m=0$ and supremum one. The experiment's fitted **Gaussian free-bound loss widths** do not measure the required common homogeneous width, nor does Table I determine the relative sign or even the existence of either bound-bound leg. No pair is ruled in or out here. This limiting doublet is related to the known lossy four-state chain discussed in §8.

## 4. Constructing a pulse and controlling the error at finite time

Fix a carrier and the vector $z$ from §3. Write $A_\omega=A-i\omega I$ in the carrier frame. Both optical envelopes acquire the same carrier factor on transforming back. Pick $0<\epsilon<1$, a rate $R>0$, and define a real progress variable $Q$ by

$$
 \dot Q=R(1-Q)(Q+\epsilon),\quad Q(0)=0,\quad Q(T)=1-\epsilon,
 \qquad T=\frac{2\log(1/\epsilon)}{R(1+\epsilon)}.
$$

Equivalently $(Q+\epsilon)/(1-Q)=\epsilon\exp[R(1+\epsilon)t]$. Prescribe

$$
 \phi=\sqrt{\dot Q/\ell},\quad P_1=1-Q,\quad
 P_2=\sigma(Q+\epsilon),\quad
 \dot\theta_j=-\frac{\Im[\bar z_j(Zz)_j]\phi^2}{P_j},\quad\theta_j(0)=0.
$$

The laboratory controls in the carrier frame are the precomputed functions

$$
 c_j(t)=\frac{z_j\phi(t)}{\sqrt{P_j(t)}\,e^{i\theta_j(t)}} .
 \tag{10}
$$

There is no measurement feedback. The pump rises and Stokes falls. End truncations are allowed here. Phase slew and smoothing errors must be budgeted in an implementation. Since $Q+\epsilon\le1$ and $1-Q\le1$,

$$
 |c_1|^2\le R/\ell,\qquad
 |c_2|^2\le |z_2|^2 R/(\sigma\ell).
$$

In the reciprocal case both are at most $R/[2\min(a,b)(1-\sqrt s)]$. Arbitrarily small $R$ is allowed in the stable-endpoint limit.

**Theorem 3.** From exactly $F=1,G=0,e=0$, the modulus of the target amplitude at $T$ in (3) is at least $\sqrt{\sigma}-\mathcal{E}$, where

$$
 \mathcal{E}^2=\sigma\epsilon+
 (1-\sigma)\left[\frac{R\epsilon}{2d}+
      \frac{R^2(1-\epsilon)^3}{48d^2}\right].                 \tag{11}
$$

In particular no seed preparation or assumption of adiabatic elimination is required.

**Proof.** Compare the true solution with

$$
 x_j^0=\sqrt{P_j}\,e^{i\theta_j},\qquad e^0=A_\omega^{-1}Vz\,\phi .
$$

The reference curve is a computational device. Its endpoint equations hold exactly because $\bar x_j^0\dot x_j^0=-\bar z_j(Zz)_j\phi^2$ by construction. Its excited equation has residual $\dot e^0$ because $-A_\omega e^0+Vz\phi=0$. Put $v=A_\omega^{-1}Vz$. Then

$$
 2d\|v\|^2\le2v^\dagger Dv=2\Re(z^\dagger Zz)=(1-\sigma)\ell.
$$

If $\Delta$ is true minus reference, the squared norm satisfies

$$
 \frac{d}{dt}\|\Delta\|^2
 \le-2d\|\Delta_e\|^2+2\|\Delta_e\|\,\|\dot e^0\|
 \le\|\dot e^0\|^2/(2d).
$$

Initially $\|\Delta(0)\|^2=\sigma\epsilon+\|v\|^2 R\epsilon/\ell$. Finally, writing $h_0=1-\epsilon$,

$$
 \ell\int_0^T\dot\phi^2dt
 =\frac{R^2}{4}\int_0^{h_0}(h_0-2Q)^2dQ
 =R^2 h_0^3/12 .
$$

Integration gives (11). The reference terminal modulus is $\sqrt{\sigma}$. For every strictly subthreshold $s$, letting $\epsilon,R\downarrow0$ proves achievability in the supremal sense claimed in §3. If the supremum is zero the upper bound already gives equality. This completes both proofs.

If at zero velocity the actual full generator differs by $\Delta A_{\rm full}(t)$ and both propagators are contractions, variation of constants increases the amplitude error by at most
$\int_0^T\|\Delta A_{\rm full}(t)\|dt$. This encompasses bounded deterministic endpoint sinks, calibration errors, extra detunings and waveform errors in compatible coordinates. Treating an unbounded random process by this bound without a pathwise budget is unjustified.

## 5. A finite-power design threshold

Here is a **sufficient set of inequalities for a future single-carrier measurement**, chosen to give nontrivial margins. No assertion that the nine reported features meet them is made.

| Input or choice | Value in the convention of (3) |
|:--|:--|
| Reciprocal response of the addressed $F,G$ pair | $M\ge81m$ |
| Peak-field single-leg amplitude responses | $a,b\ge5\times10^6\ \mathrm{s}^{-1}$ |
| Minimum excited amplitude damping | $D\ge2\times10^7 I\ \mathrm{s}^{-1}$ |
| Integrated generator error at rest | $\le (10^3\ \mathrm{s}^{-1}) T$ |
| Pulse parameters | $s=4/5,\ R=10^6\ \mathrm{s}^{-1},\ \epsilon=10^{-4}$ |

A lifetime-limited excited eigenline with this minimum damping has population lifetime at most 25 ns. A weak-state population sink of $2\times10^3\ \mathrm{s}^{-1}$ alone would use the full generator error allowance. Neither scale is taken from a free-bound loss trace. Linewidths of overlapping eigenfeatures do not by themselves lower-bound $D$ on all coherent combinations.

The conditions are internally consistent. For example take two degenerate excited states $D=2\times10^7 I\ \mathrm{s}^{-1}$, $H=0$, zero carrier offset, $v_1=10^7(1,0)^t$, $v_2=10^7(\sqrt{80}/9,1/9)^t$ in inverse seconds. Then $a=b=5\times10^6\ \mathrm{s}^{-1}$, $m=1/81$, $M=1$. This constructed example only demonstrates that the inequalities are compatible. The corresponding column norm in full-Rabi frequency units is $2\times10^7/(2\pi)$ Hz. The result applies to the whole response family meeting the table, including nondegenerate manifolds.

Equation (10) uses $T=18.418838\ldots\ \mu{\rm s}$, with each peak intensity fraction below 0.948. The square bracket of (11) is at most 0.000054568, less than $\epsilon$, hence $\mathcal{E}\le0.01$ uniformly in $\sigma$. At rest the true target modulus is at least

$$
 A_*=\sqrt{4/5}-0.01-10^3 T
$$

with $T$ in seconds. Section 6 allows for motion. The optical parameters and budgets are hypotheses to test on a prepared sample. A favorable ratio $M/m$ alone guarantees no specific short-pulse result.

## 6. Motion and a PSD bound that allows velocity selection

### 6.1 Assumptions and recoil

Consider homogeneous travelling plane waves propagating in the same direction. Use a dilute collisionless gas with a classical distribution of initial centers and velocities. During the pulse use the frozen spatial density approximation, uniform internal response, and a velocity distribution independent of position. Equivalently the spatial part can be treated exactly in a homogeneous periodic box with momentum-diagonal input. Assume a common trimer inertial mass $m_T$ in the three internal manifolds. The momentum block from momentum $p$ contains excited momentum $p+\hbar k_P$ and final momentum $p+\hbar(k_P-k_S)$. Here $k=2\pi/\lambda$ and components along the beams are understood. Include the constant recoil offsets when tuning at rest. Every surviving coherent target receives the same kick. The variance about its own mean has no additive recoil energy, although the mean velocity changes. Wavefront gradients, multiple recoil paths, collisions and spontaneous products are excluded.

For estimates use $m_T\ge1.708\times10^{-25}$ kg, a conservative rounded design mass from [Na isotope data](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=Na), [K isotope data](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=K) and [SI constants](https://physics.nist.gov/cuu/pdf/wall_2022.pdf). Use $h=6.62607015\times10^{-34}$ J s and $k_B=1.380649\times10^{-23}$ J/K. Using this lower mass bound, 1583 and 1212 nm give a differential recoil frequency $h(1/\lambda_S-1/\lambda_P)^2/(2m_T)$ of 72.53 Hz and a 100 nK rms two-photon Doppler shift of about 550 Hz. For the proof require only $\lambda_P\ge\lambda_S\ge1.19\,\mu{\rm m}$. These are design choices near one of the [calculated search regions](https://arxiv.org/pdf/2508.18010), without claiming spectroscopy at those wavelengths.

### 6.2 Second-order ensemble control

Let axial velocity $v$ be even in distribution about zero in the chosen frame, with variance $u^2=k_BT_0/m_T$. Each transverse component has zero conditional mean and conditional second moment $u^2$ given $v$. The optical evolution depends only on $v$. The velocity part of the angular generator is $-iv$ times a diagonal matrix whose entries are $0,k_P,k_P-k_S$. Subtract its midrange times the identity, a velocity-dependent global phase. The resulting Hermitian coefficient $W$ satisfies

$$
 \|W\|=k_S/2\le w_*=\pi/(1.19\,\mu{\rm m}).
$$

Include any generator error from §5 in the common zero-velocity generator. Assume all additional velocity dependence is the stated Hermitian term and all losses are velocity-independent sinks in this description. Let $U_v$ be the contraction propagator in this phase convention. Two applications of variation of constants, leaving the innermost propagator at the perturbed velocity, give

$$
 \|U_v(T,0)-U_0(T,0)-vU'_0(T,0)\|\le (w_*T v)^2/2.           \tag{12}
$$

The two insertion times occupy a triangle of area $T^2/2$. The bound holds without a velocity cutoff.

Define $p(v)$ as the coherent $G$ probability, $\bar p=\mathbb E p(v)$ and $d_v=(w_*T u)^2/2$. Odd amplitude terms cancel on averaging. Jensen's inequality for the squared modulus applied to the phase-adjusted amplitudes implies

$$
 \bar p\ge [A_*-d_v]_+^2 .                                    \tag{13}
$$

This is a mathematical inequality for an incoherent mixture. It requires no phase coherence between velocities.

For the variance estimate one can sharpen the usual bound from (12) by conserving probability in an enlarged output. Write the actual common generator as $K(t)$ and $B_{\rm loss}(t)=(-K-K^\dagger)^{1/2}$, positive by dissipativity. From time $r$ to $T$ append to the terminal vector the record $B_{\rm loss}(t)U_v(t,r)\psi$ on $[r,T]$ with its $L^2$ norm, zero elsewhere. The map from $\psi$ into this direct sum is an isometry by norm balance. Equation (12) also holds for this augmented output on a unit input. In the two-insertion remainder replace the outer propagator from the later insertion by the zero-velocity isometry starting then. This gives the record remainder at every time and has the same integrand norm bound by the triangle inequality. For either the orthogonal projection onto the terminal target or its entire complement, expand the squared norm around $v=0$, drop the nonnegative squared difference, and average over $v,-v$. Each projected probability can decrease by at most $(w_*Tv)^2$. Since they sum to one,

$$
 \left|\tfrac12[p(v)+p(-v)]-p(0)\right|\le(w_*Tv)^2.         \tag{14}
$$

### 6.3 Conditional kinetic PSD

Use the trace temperature $T_{\rm kin}=m_T\,{\rm tr\,Cov}(\mathbf v)/(3k_B)$ after subtracting the selected sample's center of mass. Define the kinetic PSD proxy for one addressed state by

$$
 {\cal D}_{\rm kin}= n_{\rm pk}
 \left(\frac{h}{\sqrt{2\pi m_T k_BT_{\rm kin}}}\right)^3 .
$$

For a thermal classical gas this is the familiar peak density times the cube of the thermal de Broglie wavelength. For a selected nonthermal gas it is a moment-based convention, with no claim of equilibrium, condensation or full distribution reconstruction. The reference input is the weak $F$ gas immediately before transfer. Under §6.1, $n_{{\rm pk},G}/n_{{\rm pk},F}=\bar p$. For $Z_v=v/u$,

$$
 \frac{T_{{\rm kin},G}}{T_0}
 \le 1+\frac{\mathbb E[(Z_v^2-1)p(v)]}{3\bar p}
 \le\frac{2+1/\bar p}{3}.                                      \tag{15}
$$

Subtracting the true selected mean can only lower the second moment. If also $\mathbb E Z_v^4\le3$, as for a Gaussian, replace $p(v)$ in the numerator by its even part minus $p(0)$. Equation (14) and Cauchy–Schwarz give

$$
 \mathbb E[(Z_v^2-1)p(v)]
 \le 2d_v \sqrt{\mathbb E Z_v^4\ \mathbb E(Z_v^2-1)^2}
 \le 2\sqrt{6}\,d_v<5d_v .                                   \tag{16}
$$

At $T_0=100$ nK the verifier obtains $d_v<0.00957$, $\bar p>0.733$, $T_{{\rm kin},G}/T_0<1.022$ using (16), and hence

$$
 \frac{{\cal D}_{{\rm kin},G}}{{\cal D}_{{\rm kin},F}}
   =\bar p\left(\frac{T_0}{T_{{\rm kin},G}}\right)^{3/2}>0.709 .
$$

Using (15) alone gives a ratio above 0.616. These are lower bounds on retained PSD for the specified family and spatial model. They do not multiply a published weak-state PSD into an experimental result. A trap with appreciable spatial redistribution or a position-dependent response needs measured density profiles.

## 7. What to measure after locating a candidate

### 7.1 Sharp yield bounds from filtered returns

The following procedure is independent of the predictions of §5. For a given initial phase-space cell, let $p\in[0,1]$ be its single-particle probability of reaching the chosen $G$ in one pass. It may vary within the cell. Suppose each reverse pass has the same probability for the matched recoil-shifted class, each forward pass restores the same conditions, and only the intended branch is retained after **every half pass**. Calibrate filter transmission, idle survival and readout, and assume the remaining hidden variables are repeatable across the passes. These are strong, testable requirements. Drifting velocities, molecule-dependent extra losses, coherent residual $F$ amplitudes and independent pulse-to-pulse fluctuations can all break the model.

One sufficient symmetry for equal probabilities is a realizable reverse generator $K_{\rm rev}(t)=K_{\rm fwd}(T-t)^{\mathsf T}$ in the same momentum block, up to constant diagonal rephasings. Transposing a time-sliced product reverses the order, so its $G\to F$ amplitude equals the forward $F\to G$ amplitude up to phase. For (3) with real $V$ and symmetric $A$ this uses $c_j^{\rm rev}(t)=-\bar c_j(T-t)$ in a common rotating frame, with diagonal detunings and losses reversed in order. The common minus can be absorbed into the excited vector. The transposed evolution still has loss. It does not undo loss. The required relation must be justified in the actual apparatus and checked against independent calibration.

Use separate identically prepared samples for one and two filtered round trips. Their corrected recovered fractions are $r=\mathbb E p^2$ and $t=\mathbb E p^4$. A single return only gives $r\le\mathbb E p\le\sqrt r$. With both, the **exact interval** is

$$
 \frac{r^{3/2}}{\sqrt t}\ \le\ \mathbb E p\ \le\
 \alpha+(1-\alpha)\sqrt z,\qquad
 z=\frac{r-t}{1-r},\quad \alpha=\frac{r-z}{1-z}.             \tag{17}
$$

Require $0<r<1$, $r^2\le t\le r$. For $r=0,1$ the probability is fixed. An incompatible pair calls for a check of systematic and sampling errors.

For the lower bound apply Hölder to $p^2=p^{2/3}(p^4)^{1/3}$. Equality uses $p^2=t/r$ with weight $r^2/t$, zero otherwise. For the upper bound set $s_0=\sqrt z>0$ and majorize $\sqrt x$ on $[0,1]$ by

$$
 Q(x)=s_0+\frac{x-s_0^2}{2s_0}
       -\frac{(x-s_0^2)^2}{2s_0(1+s_0)^2}.
$$

The difference $2s_0(1+s_0)^2[Q(p^2)-p]$ equals $(p-s_0)^2(1-p)(1+p+2s_0)$. The expectation of $Q$ uses only the measured moments and equality holds for $p^2=1,z$ with weights $\alpha,1-\alpha$. When $z=0$, $t=r$ forces $p=0,1$. Mixtures of extremizers fill the interval. For example hypothetical $r=1/2,t=3/8$ imply $1/\sqrt3\le\mathbb E p\le2/3$, excluding the naive $\sqrt{1/2}$. The bounds quantify heterogeneity even before resolving velocities.

For data with simultaneous error boxes optimize (17) over the feasible part of the boxes, including boundary cases. Alternatively, use the expectation of any fixed majorant $Q$ with interval inputs and the smallest allowed $r$ and largest $t$ for the lower bound. An absent fourth moment measurement should be reported as such.

### 7.2 From resolved data to density and motion

In the spatial model of §6, apply (17) in initial axial velocity bins with independently calibrated fractions $w_i$ and supports $I_i$. The recoil is removed on return, so matched, calibrated return velocities label the input bins. If the resulting bounds are $l_i,u_i$, put $P_-=\sum w_i l_i>0$. Then

$$
 n_{{\rm pk},G}\ge n_{{\rm pk},F}P_-,\qquad
 {\rm Var}_G(v_\parallel)\le
 \inf_c\frac{\sum_i w_i u_i\,\sup_{v\in I_i}(v-c)^2}{P_-}.   \tag{18}
$$

This follows by evaluating the selected second moment about any trial mean, including the common recoil in the mean shift. Use measured within-bin second moments about $c$ with the trivial bound $p\le1$ for unbounded tails. The transverse terms are unchanged under §6.2. These inequalities give an operational lower bound on kinetic PSD without assuming a Gaussian fit. They require a calibrated input peak density and representative velocity bins. Integrating recovery over the whole cloud cannot by itself determine PSD.

A direct alternative is state-selective reverse mapping with independently measured efficiency versus position and momentum, followed by calibrated weak-trimer dissociation imaging. Use a release-time series and near-zero-time profiles. In ballistic expansion the intrinsic variance in each direction is

$$
 {\rm Var}(x_\tau)={\rm Var}(x_0)+2\tau\,{\rm Cov}(x_0,v_0)
                       +\tau^2\,{\rm Var}(v_0).
$$

Use at least three times and additional times to test this model. Subtract calibrated imaging blur, dissociation recoil and mapping distortions. Determine three-dimensional peak density from calibrated volumetric profiles or a tested reconstruction, with uncertainty. A single projected column density is insufficient. If spatial and velocity selection are correlated, use resolved phase-space calibration or direct imaging in place of the factorization in (18).

### 7.3 Decision sequence and remaining experimental work

1. Prepare and independently count $F$ by dissociation. For a first spectral search the 189.35419 THz feature with dominant positive circular polarization in [Table I](https://arxiv.org/pdf/2307.15917) is a useful landmark. Relocate the **bound-bound** pump from $F$ at each field, accounting for binding, field dependence and recoil. Its strength and even detectability are unknown. Use a pump-suppressed reference and unassociated and association-reversed samples. Measure the two-colour center in the low-power limit. Apply §2 at a separately justified curvature and error budget.
2. Establish the final branch independently. Obtain consistent binding differences via distinct intermediate features, microwave or Raman rotational intervals with polarization and Zeeman dependence, and vibrational combination differences. Compare with a validated $^{40}$K potential and spin model, including exchange symmetry of the identical K nuclei, and a sufficiently tight absolute dissociation-energy and low-level ordering determination to exclude every lower rovibrational candidate. Rotational intervals alone do not exclude a vibrationally excited state. A missing darker line proves no ordering. The present work supplies no such absolute anchor.
3. With an assigned branch, measure the two-colour response, damping and loss budgets. Verify the stationary model and polarization assumptions, resolve competing endpoints, synthesize (10) if the bounds permit, and measure transfer versus pulse duration, detuning and power. Test for spontaneous feed, losses and differential light shifts. Require state-selective recovery after removal of residual reactants and $F$ and use detuned, blocked-leg and delayed-return controls. Then report measured yield, velocity distribution, peak density and PSD with calibration and uncertainty. Equation (17) is useful only if the required filters and repeatability are demonstrated.

## 8. Relation to prior work and verification scope

The proposed contributions are the all-ten-field ambiguity certificate, the weak-scan formula with its arbitrary-pulse converse and constructive finite-time error bound for a stationary manifold, and their use with velocity selection and filtered-return bounds in this trimer problem. Priority is a research assessment subject to expert review.

* [Multiple-intermediate adiabatic transfer](https://arxiv.org/abs/quant-ph/9903096) studies the common dark vector and transfer through multiple levels. [Dark resonances in molecular gases](https://arxiv.org/abs/0811.0695) and [interference in diatomic NaK transfer](https://arxiv.org/abs/1906.05974) motivate using measured complex response. Those are established ideas.
* [Control on relaxation-free subspaces](https://arxiv.org/abs/1004.4050) treats lossy chains including the four-level obstruction. [Optimal transfer at large intermediate dissipation](https://arxiv.org/abs/2112.13620) solves a reduced three-level control problem under a specified intensity constraint. The doublet formula in §3.6 is closely related to the chain result. Its main use here is to explain why two measured free-bound widths cannot fix a Raman yield.
* The fixed-frequency determinant optimization has a classical counterpart in [passive two-port power transfer](https://www.jstage.jst.go.jp/article/elex/15/3/15_15.20171196/_article/-char/en). The additional dynamical issues are that $u_j$ must equal an optical control times a depleting or initially empty endpoint, energy can remain in the manifold at shutoff, and spectroscopy measures a scalar response. Equations (4)–(11) connect these facts without eliminating the intermediate amplitudes in the pulse evolution.
* [Single and double passes in coherent systems](https://arxiv.org/abs/1802.00190) already discuss the limitations of inferring transfer from return. Equation (17) uses branch filtering and repeatable ensemble variation. Such filtering is essential to its moment interpretation.

The arguments use finite-dimensional linear evolution, Fourier Plancherel/Parseval for a stable causal convolution, elementary convexity, Hölder and Cauchy–Schwarz inequalities, and the usual rotating-wave, ballistic and classical kinetic assumptions explicitly indicated. No molecular electronic-structure theorem supplies the missing spectroscopic assignment.

The companion program checks the data-dependent envelope and witnesses, polynomial identities in the spectral and readout calculations, and rational enclosures in the finite-pulse and motion example. It uses exact fractions, integer square-root brackets, an alternating series for arctangent with Machin's formula for $\pi$, and a geometric tail bound for the inverse hyperbolic tangent series for $\log 10$. Polynomial grid checks are identities by the univariate root bound applied successively in each variable. Mutation tests require rejection at the indicated obligation. The verifier embeds the rounded table above and does not authenticate the workbook, validate the physics hypotheses, or formally check the analytic proofs. The derivations and source transcription remain subject to review.

