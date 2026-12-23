# PC-6525 — Can resolved CL photons steer a TEM electron?

**Partial result for submission #4454, revision 1.** I give a conditional design and a prospective test. A specified joint state gives a nominal squared-error product of **0.171436418**. A restricted local-hidden-state (LHS) model has floor **0.24**. With the trusted instrument and sampling assumptions below, a passing run would bound the product by **0.229962** with total false-claim probability below **0.01**. There are no such data in this submission. Establishing the instrument assumptions and observing a violation remain open.

[Ghost Imaging with Free Electron-Photon Pairs](https://arxiv.org/abs/2509.14950v3) supplies context for the 200 keV beam, 50 nm Si membrane, 2–3 eV loss filter and ±25 ns timing scale. Its grating fit gives a source-plane blur of $0.87\pm0.03$ µm rms. This is a ghost-image fit. It cannot supply both conditional variances. [The coherent CL theory](https://arxiv.org/abs/2605.23335v2) motivates a conserved transverse sum wavevector. [The comb measurement proposal](https://arxiv.org/abs/2608.10831v1) discusses inferred variances in a different system. All optical designs, state parameters, calibration ranges and sampling rates below are hypothetical. No width from a different run is multiplied into the witness.

## 1. What constitutes a trial

Work along one transverse axis at a common reference plane. Coordinates are numerical values in µm and wavevectors in µm $^{-1}$, with $[X,K]=i$ on the trusted electron. The photon arm predicts the electron. The following is a proposed protocol.

1. Fix $N=10^{11}$ independent, identically distributed clock slots, each with at most one incident electron. Include empty slots. Use separation at least 1 µs and sufficient additional time to switch and fully recover. Keep all slot IDs. Each slot gets one independent fair setting $j=X,K$, assigned independently of the source and all prior filters. A physical implementation needs delays and switching, or equivalent random routing that cannot influence preparation or heralding. The two arms measure the corresponding basis without exchanging outcomes. Exclude memory, setting leakage to preparation, and electron data reaching the photon report.
2. $H$ flags one transmitted electron after the same trusted energy selection, relay and two transmission masks in section 3 in either setting. Any additional trusted selection must precede these masks. $H$ must be available independently of both analyzer outcomes, for example by ideal nondestructive transmission heralding or by an equivalent complete accounting of every transmitted electron with unit downstream detection. An empty or lost upstream slot has $H=0$. A successful electron produces a reading even on a photon miss. No position, angle, coincidence-time, saturation or post-setting live-time cuts on electrons are allowed. If the trusted accounting fails, give no rejection.
3. Reference the gate to an external pulse tag $t_e$ independent of the measured electron coordinate. A time inferred from a position-dependent hit could leak the outcome into the gate. Freeze the arm delays, including $\tau_0$, from separate timing data. Use corrected photon time $`\Delta=t_\gamma-t_e-\tau_0`$ in ns. In each of three disjoint gates $|\Delta-d|\le25$ for $d=0,-200,+200$, return a mark only for **exactly one** resolved photon hit in that gate. Zero or multiple hits, unreadable marks and optical dropouts give no report in that gate. Count all hits before applying this rule. The prompt flag $C$ uses $d=0$ alone. A side hit cannot veto it. No hit can be reused across gates or slots. The centered mark includes its sign and coordinate. A lone accidental is a report.
4. Record slot counts $n_j$, heralds $h_j$, photon singles and multiplicities, prompt matches $m_j=\#(H,C,j)$ and both side counts, including dead or failed slots. Publish $`m_j/n_j`$ and $`m_j/h_j`$ with their denominators, calibration records, and unreported counts. Undefined denominators give no estimate. The denominator is $m_j$ for the prompt average in section 5. No stopping at a chosen number of clicks. No peeking or refitting on test data.

Independence here and below may be conditional on the frozen calibration. This design is demanding. At a 1 µs slot period the exposure alone is $10^5$ s. The source rate, switching and heralding requirements have not been demonstrated.

## 2. Null hypothesis, loss and a false positive

After $H$, before the setting, let $\lambda\sim\mu$ label an arbitrary ensemble of electron states $\rho_\lambda$. This common law can absorb an upstream selection depending on $\lambda$. For each setting the joint law given $\lambda,H$ factors into the trusted electron measurement on $\rho_\lambda$ and an arbitrary photon response kernel, including times, losses and false hits. Thus conditioned on $\lambda$ a photon report cannot select an electron fluctuation. The electron marginal must also equal the normalized output of the common filter, $`\int\rho_\lambda\,d\mu=F\rho F^\dagger/\Pr(H)`$, where $\rho$ is the subnormalized single-slot input of section 5. A setting-dependent electron sample or a gate tied to that fluctuation would invalidate this factorization.

Write $a(\lambda),b(\lambda)$ for the probabilities of a **raw prompt report** in $X,K$ respectively, including every optical failure and the unique-hit rule. Let $`A=\int a\,d\mu`$, $`D=\int b\,d\mu`$, both positive. The restricted null requires **for every hidden state** (up to null sets)

```math
\min(a,b)\ \ge r\max(a,b),\qquad r=2/3.
```

This is additional trust about reporting. One sufficient mechanism is a common setting-blind eligibility flag of probability $s(\lambda)$, followed by trusted independent erasure coins with efficiencies in $[2e/3,e]$ for some common $`0<e\le1`$, with a compulsory mark on survival. Then $`a=s e_X,\ b=s e_K`$. More generally the complete response probabilities must lie in this same relative interval for each input. For example, a prevalidated single-photon sector with common timing eligibility and uniform bounds on the two detection effects on **all** admitted modes can implement this restriction if the trusted loss mechanism also governs the hidden responses. Stray light, multiple hits, delays, edge losses and mode-dependent efficiencies must be covered by the mechanism. A marginal scan cannot establish the assumption against an unrestricted reporting device. In its absence this design makes **no** restricted inference.

### Derivation

Let $V_j$ be the raw matched mean squared error of any fixed photon predictor in true electron units, with trusted independent centered electron readout noise retained and any constant offset folded into the predictor. These errors upper-bound the mean conditional variances by least squares. For each $\lambda$ the conditional error is at least the intrinsic electron variance $v_j(\lambda)$, and $`v_X v_K\ge1/4`$. The same lower bound holds for the mean conditional variances themselves by conditioning further on $\lambda$. Thus Cauchy–Schwarz gives

```math
V_X V_K\ \ge\
\frac{\int a v_X\,d\mu\ \int b v_K\,d\mu}{AD}
\ \ge\ \frac{(\int\sqrt{ab}\,d\mu)^2}{4AD}.
```

Since $(1+r)^2ab-r(a+b)^2=(a-rb)(b-ra)\ge0$,

```math
V_X V_K\ \ge\ \frac{r}{(1+r)^2}\frac{(A+D)^2}{4AD}
\ \ge\ \frac{6}{25}.
```

The ratio-only constant is sharp before readout and instrument constraints. Mix equally two minimum-uncertainty Gaussians with variances $(\sqrt r/2,1/(2\sqrt r))$ and the reverse, use zero predictions, and report with $(a,b)=(1,r),(r,1)$ respectively. Both selected variances are $\sqrt r/(1+r)$. For setting-independent losses the usual floor is $1/4$. With arbitrary losses, $\sqrt{ab}\ge a+b-1$ gives the weaker bound $(A+D-1)_+^2/(4AD)$. No efficiency division repairs a violation of the reporting premise.

### Counterexample with the same fixed gate

Mix equally **after** $H$ the following centered Gaussian electron states. The photon always predicts zero when reporting.

| Hidden state | $v_X$ | $v_K$ | $X$ hit time (ns) | $K$ hit time (ns) | $(a,b)$ |
|---|---:|---:|---:|---:|---:|
| 1 | $1/3$ | $3/4$ | 0 | 50 | $(1,0)$ |
| 2 | $2$ | $1/8$ | 50 | 0 | $(0,1)$ |

Both have product $1/4$. For either output variance $y=v_K$ the input Gaussian just before the two nominal masks in section 3 can have wavevector variance $`yv^2/(v^2-y)-1/(4u^2)>0`$. Adjust upstream weights for their nonzero transmissions. The same ±25 ns rule gives $A=D=1/2$, perfect marginal balance, zero unrestricted floor and selected product $1/24$. Even including the nominal electron noise of section 4 the product is only $0.050956143$ (rounded). Thus a fixed gate and an efficiency ratio measured on totals can give a false violation. The verifier constructs these events and rejects applying the restricted bound.

## 3. A single joint state and a conditional preparation

### Output state

Use the unitary Fourier convention $\langle x|k\rangle=e^{ikx}/\sqrt{2\pi}$. Let $k,q$ be electron and photon transverse wavevectors at the reference planes. Set $B=2.25$, $p=0.46$. The clean model of a transmitted, collected pair is

```math
\Psi(k,q)=G_p(k+q)f_B(q),\qquad
G_p(t)=(2\pi p^2)^{-1/4}e^{-t^2/(4p^2)},\qquad
f_B(q)=\frac{1+\cos(\pi q/B)}{\sqrt{3B}}\,\mathbf1_{|q|\le B}.
```

The one-dimensional scalar, narrowband approximation assumes other modes factor out or give this same transverse state. The real, even pupil is an **amplitude**. Its squared norm is one since the integral of $(1+\cos\pi t)^2$ on $[-1,1]$ is 3. Changing variables to $k+q,q$ has unit Jacobian. Thus in diffraction $`S=K_e+K_\gamma`$ is independent of $q$, with variance $p^2$. Expanding the squared pupil and integrating $t^2\cos(j\pi t)$ gives $4(-1)^j/(j\pi)^2$ for $j\ge1$, hence

```math
J=\mathrm{Var}(q)=B^2\left(\frac13-\frac{5}{2\pi^2}\right)\simeq0.405153770.
```

In the image planes the wavefunction is $`\widehat G_p(x_e)\widehat f_B(x_\gamma-x_e)`$, using the inverse transforms. Thus $Z=X_e$ is centered Gaussian of variance $A_0=1/(4p^2)$ independent of $`U=X_\gamma-X_e`$. Both $f_B$ and $f_B'$ vanish at the edges. Parseval applied to its first and second weak derivatives gives

```math
D_0=\mathbb E U^2=\|f_B'\|^2=\frac{\pi^2}{3B^2},\qquad
\mathbb E U^4=\|f_B''\|^2=\frac{\pi^4}{3B^4}.
```

These are the two Born laws of one state. A flat hard pupil would not give these moments.

### Compatibility with the trusted filters

For the confidence proof the final common electron operation before basis choice is the trace-decreasing filter

```math
F=M_v(K)M_u(X),\qquad M_w(z)=e^{-z^2/(4w^2)},\qquad
u=1.50\ {\rm \mu m},\quad v=0.90\ {\rm \mu m}^{-1}.
```

The image mask acts first, then the Fourier-plane mask. Here is one ideal preparation that includes their back action. Suppose a coherent recoil branch has amplitude $`G_{p_0/\alpha}(k_0+q)f_{\rm in}(q)`$ before the electron relay, as for a transversely invariant source with incident Gaussian wavevector and a separable emission amplitude. Assume flat compensated phase, negligible other transverse kicks and a fixed **common** optical transfer. Set

```math
\alpha=\frac{v^2}{v^2-p^2},\quad p_1^2=\alpha p^2,\quad
p_0^2=p_1^2-\frac1{4u^2}>0,\quad
f_{\rm in}(q)=\frac{f_B(q)e^{q^2/[4(v^2-p^2)]}}{\sqrt{\mathcal Z}},
\quad \mathcal Z=\int |f_B(q)|^2 e^{q^2/[2(v^2-p^2)]}\,dq.
```

Require incident rms $p_0/\alpha\in(0.3093,0.3094)$ and a relay mapping $`k=\alpha k_0,\ x=x_0/\alpha`$ with $\alpha\simeq1.35361$. This preserves the commutator. Before the masks the electron wavepacket conditional on $q$ is $`G_{p_0}(k+\alpha q)`$. The image mask broadens the Gaussian wavevector variance to $p_1^2$ with transmitted probability $`p_0/p_1`$. Completing the square for the second mask gives

```math
\frac{(k+\alpha q)^2}{p_1^2}+\frac{k^2}{v^2}
=\frac{(k+q)^2}{p^2}+\frac{q^2}{v^2-p^2}.
```

This cancels the input compensation and yields exactly $\Psi$ after normalization. The joint mask transmission on this prepared branch is $`p_0 p/(p_1^2\mathcal Z)>0.10`$. Indeed the exponential at $q^2=B^2$ is below 70, so its chord gives $\mathcal Z\le1+69J/B^2$. This is conditional on a pair already in the input mode. It says nothing about the probability of creating or collecting one per slot.

For example, target a 0.500 µm vacuum wavelength within the loss band, one polarization and a separable off-axis strip $|q|\le B,\ 3.5\le q_y\le4$ in inverse µm. An objective of NA 0.37 covers this strip since $`\sqrt{B^2+4^2}<0.37(2\pi/0.500)`$. Require a coherent source amplitude on that strip allowing the prescribed separable output. If it is bounded away from zero, an attenuating complex mask proportional to desired amplitude divided by source amplitude suffices after reducing the common amplitude scale. The strip avoids relying on axial emission. Zeros, incoherence, bandwidth, material recoil and aberrations could prevent this preparation. The construction specifies transfer requirements. Material-specific performance remains unknown. All optical rejections still count as losses for section 2.

## 4. Resolved measurements, noise and gains

### One example of target scales

Use the same prepared ensemble, with the same upstream slit, masks and optical band in both configurations. The numbers specify ideal continuous position-sensitive sensors with independent centered Gaussian localization errors. For $j=X,K$ allocate rms $d_j/\sqrt2$ to **each** arm referred back to the reference planes, with $d_X=0.27$ and $d_K=0.16$. Independent errors give total unit-gain residual variance $d_j^2$. The optical diffraction due to $f_B$ is already in $D_0$. All additional blur must fit the allocation.

| Configuration | Electron detector coordinate | Resolved CL detector coordinate | Required detector rms, electron / photon |
|---|---|---|---|
| Image the two reference planes | $100 X_e$ | $20 X_\gamma$ | $19.09,\ 3.82$ µm |
| Diffraction and sine-condition Fourier planes | $`(L_e/k_e) K_e`$ with $`L_e/k_e=100`$ µm² | $`(f_\gamma/k_\gamma)K_\gamma`$ with $`f_\gamma/k_\gamma=1000`$ µm² | $11.31,\ 113.14$ µm |

Values in the last column are rounded targets. At design wavelength $\lambda_e=2.5079$ pm for the nominal 200 keV setting, $`k_e=2\pi/\lambda_e`$. The effective camera length is about **250.54 m**, requiring diffraction magnification, with electron angular rms about **45.16 nrad**. The photon relay has $k_\gamma=2\pi/(0.500\ {\rm \mu m})$, $f_\gamma\simeq12.566$ mm, and spans at least ±2.25 mm in the Fourier coordinate. Use timed spatial readout at both photon planes. Bucket counts alone do not give the predictors. The ideal trusted model allows no missing electron tails. A finite sensor would need validated overflow handling or a new bound. The Gaussian rms values are neither pixel pitches nor three-sigma widths.

### Residual gain calculation

Let $E$ be the electron coordinate plus noise and $Q$ the **signed** photon predictor plus noise, $+X_\gamma$ or $-K_\gamma$ before noise. At nominal centering the clean covariance table is

| Basis | $\mathrm{Var} E$ | $\mathrm{Var} Q$ | $\mathrm{Cov}(E,Q)$ |
|---|---:|---:|---:|
| $X$ | $`A_0+d_X^2/2`$ | $`A_0+D_0+d_X^2/2`$ | $A_0$ |
| $K$ | $p^2+J+d_K^2/2$ | $J+d_K^2/2$ | $J$ |

This follows from $`(X_e,X_\gamma)=(Z,Z+U)`$ and $`(K_e,-K_\gamma)=(S-q,-q)`$. In particular the photon marginal enters even with a nearly correct gain. At unit gains the **unclipped** clean MSEs and product are

```math
D_0+d_X^2\simeq0.722750496,\qquad p^2+d_K^2=0.2372,\qquad
(D_0+d_X^2)(p^2+d_K^2)\simeq0.171436418 .
```

For these fixed $`p,d_X,d_K`$ the critical nominal $B$ is $`\pi/\sqrt{3(0.24/(p^2+d_K^2)-d_X^2)}\in(1.8718,1.8719)`$. Strict violation requires larger $B$.

Let $g,h\in[0.99,1.01]$ be independent calibration **parameters** multiplying $E,Q$ respectively, allowed to differ between arms and settings. They are fixed for a run. For $R_0=E-Q$,

```math
\mathbb E(gE-hQ)^2
=g^2\mathrm{Var}R_0+(g-h)^2\mathrm{Var}Q
+2g(g-h)\big(\mathrm{Cov}(E,Q)-\mathrm{Var}Q\big).
```

This identity assumes centered data. A nonzero mean difference adds its square. Multiplying the nominal residual variance by $g^2$ alone fails for differential gain. For a predictor slope $\beta$ on the signed mark, replace $h$ by $\beta h$. We freeze $\beta=1$ and do no regression on test data.

Define $c_X=\sqrt{0.56}$ and $`c_K=1/c_X`$ in the stated numerical units. For clean power only, take zero offsets and $R=c_j(gE-hQ)$. Before scaling the residual is a centered Gaussian of variance $s_G^2$ plus an independent term $b_Z Z'$ with

| Basis | $s_G^2$ | $b_Z Z'$ |
|---|---|---|
| $X$ | $`(g-h)^2 A_0+(g^2+h^2)d_X^2/2`$ | $-hU$ |
| $K$ | $g^2 p^2+(g^2+h^2)d_K^2/2$ | $(h-g)q$ |

The fourth moment divided by $c_j^4$ is $`3s_G^4+6s_G^2 b_Z^2\mathbb E(Z')^2+b_Z^4\mathbb E(Z')^4`$. Use $\mathbb E q^4\le B^2 J$. For each fixed underlying outcome the second and fourth powers of a linear form are convex, so the four corners suffice to bound each expectation. The verifier gives

```math
\mathbb E R^2 < (0.412876,\ 0.432086),\qquad
\mathbb E R^4 < (0.512,\ 0.561)
```

componentwise in $X,K$. These clean-model bounds are used only for power.

## 5. A finite-sample rule with explicit coverage

### Calibration and observables

We assume the trusted **form** of the instrument in sections 1–3, ideal conjugate observables, and centered independent Gaussian electron readout noise added before gain. For the null the input electron state is arbitrary. Require the following simultaneous calibration box for the whole run.

* $1.49\le u\le1.51$, $0.89\le v\le0.91$ for the common amplitude masks.
* Electron rms readout noise at most $0.20$ in $X$ and $0.12$ in $K$, each $0.99\le g_j\le1.01$, and absolute residual electron offset $|o_j|\le0.01$ **after** gain and scaling by $c_j$.

A deterministic guarantee suffices. Alternatively precommit to one independent calibration and one campaign, with probability at most $0.004$ of authorizing a run outside the box. For example, under an exact instrument model with constant parameters, use independent reference experiments with validated confidence intervals of noncoverage at most $0.0005$ for each of the eight scalars ($u,v$, two rms values, two gains, two offsets). Authorize only if every interval lies wholly in range. A union bound suffices. A concrete statistical implementation, **if** each scalar has independent unbiased Gaussian reference readings with known upper rms $\sigma_i$ (including transfer uncertainty), uses the mean of $n_i$ readings and radius $`5\sigma_i/\sqrt{n_i}`$ since $`2e^{-25/2}<0.0005`$. Enlarge for any certified systematic error or drift compatible with the fixed-parameter model. The eight intervals do not certify the assumed instrument form. This guarantee is conditional on the model, response restriction and calibration procedure. No calibration data are supplied.

For each prompt match in basis $j$ define

```math
z=c_j g_j E+o_j,\qquad y=\text{scaled signed photon reading},\qquad
P_L(t)=\max(-L,\min(L,t)),\quad L=10 .
```

Here $z,y$ are the actual recorded coordinates in nominal units with the stated scaling, so processing needs no unknown gains. In the clean model $`y=c_j h_j^{\rm gain} Q`$. Under the null the photon reading and its calibration may be arbitrary. Define

```math
Y=(z-P_L(y))^2,\qquad W=(P_L(z)-P_L(y))^2,\qquad
T=W+tW^2,\qquad t=1/800 .
```

Averages are conditional on $H,C,j$. The **target** is $\mu_j=\mathbb E Y$, with the electron left unbounded. Thus $`V_j=\mu_j/(c_j g_j)^2`$ uses predictor $`(P_L(y)-o_j)/(c_jg_j)`$ and satisfies section 2. Joint clipping in $W$ alone would bias the target down. We bound the difference below. In particular we make **no null assumption** $\mathbb E[Y^2]\le1$. For instance use only state 2 of the counterexample, now with $a=b=1$, zero photon prediction, unit gain and zero offset. This admissible LHS has $`\mathbb E[Y^2]\ge3(0.56\cdot2)^2>1`$ in $X$.

### Estimating accidentals

For each basis separately form $C_d$ as the number of $H$ slots with one valid hit in gate $d$, and $S_d$ as their sum of $W$ using the same electron paired to the corresponding gate mark. The side-window diagnostic reports

```math
\widehat C_{\rm sig}=C_0-(C_{-200}+C_{200})/2,\qquad
\widehat W_{\rm sig}=
\frac{S_0-(S_{-200}+S_{200})/2}{\widehat C_{\rm sig}} .
```

Return “undefined” for nonpositive denominator. Report signed differences, even if negative. For a signal interpretation one needs additive prompt signal and accidental **marked counts** with background expectations identical to the equal-width side gates after all cuts, and no delayed signal. Subtraction then cancels background in expectation in numerator and denominator separately. The ratio need not be unbiased. Pileup under the unique-hit rule or changing side rates can invalidate additivity. The primary statistic uses **all raw prompt reports**, $`m_j=C_0`$, with no subtraction or inferred true-pair labels. No assumption on side-window stationarity or independence enters its coverage. Accidentals must still respect the null's reporting and independence premises.

### Why clipping is safe with these trusted filters

Let $\phi_s$ be the centered normal density of rms $s$. Before the last two masks the electron marginal per **clock slot** is a positive operator $\rho$ with trace at most one, so $\rho\le I$. Consequently $F\rho F^\dagger\le FF^\dagger$. With the subnormalized law that includes $H$, its diagonal densities satisfy

```math
p_{H,K}(k)\le uv\,\phi_v(k),\qquad
p_{H,X}(x)\le uv\,\phi_{\sqrt{u^2+1/(4v^2)}}(x).
```

Indeed the squared kernel from input position $x'$ to output momentum $k$ is $e^{-k^2/(2v^2)}e^{-x'^2/(2u^2)}/(2\pi)$. Integrate over $x'$. In position the kernel is $(v/\sqrt\pi)e^{-v^2(x-x')^2} e^{-x'^2/(4u^2)}$. Its squared integral is the indicated Gaussian convolution. This dominance is on the whole transmitted ensemble. It does not presume a common tail bound on individual hidden states after renormalizing rare transmissions.

After adding trusted noise, scaling and offset, $z$ is therefore dominated per slot by $`uv\,\phi_{s_j}(z-o_j)`$, with $`uv<1.4`$ and $s_j\le s=1.25$. For example the uniform variance bounds are

```math
s_X^2\le1.01^2(0.56)(1.51^2+1/(4\cdot0.89^2)+0.20^2),
\quad s_K^2\le1.01^2(0.91^2+0.12^2)/0.56 .
```

For $d=(|z|-L)_+$, $0\le Y-W\le4Ld+d^2\le2(z^2-L^2)_+$. Put $\delta=0.01$. For $l\ge L$, the two-sided Gaussian exponential bound gives $`\Pr(H,|z|>l\mid j)\le 2uv e^{-(l-\delta)^2/(2s^2)}`$. Dropping $C$ only enlarges this tail bound. Integrate $4l$ times this probability from $L$ to infinity, using $l/(l-\delta)\le L/(L-\delta)$, to obtain

```math
\mathbb E[\mathbf1_{H,C}(Y-W)\mid j]\le
8(1.4)s^2\frac{L}{L-\delta}e^{-(L-\delta)^2/(2s^2)}
<3\cdot10^{-13}.
```

Thus with $\pi_j=\Pr(H,C\mid j)$ the required correction **per match** is at most $3\cdot10^{-13}/\pi_j$. We explicitly certify a lower rate before using this correction.

### Test and proof

Require $`m_X,m_K\ge250000`$ and $`\overline T_X,\overline T_K\le0.45`$ on the full fixed run. Otherwise make no claim. The following bounds apply separately in each setting.

* **Rate.** If $`\pi_j<10^{-6}`$, then $m_j$ is binomial with slot probability $\pi_j/2$. Even using the looser bound $\pi_j$, $\mathbb E 2^{m_j}\le\exp(N10^{-6})$. Markov and $\log 2\ge1/2$ bound the chance of passing the count gate by $`e^{-25000}<10^{-4}`$. Except on this error event the tail correction on passing is at most $3\cdot10^{-7}$.
* **Mean.** Given just the two prompt counts, the marks within a setting are iid from its raw matched distribution by independent slot sampling. To see this, first condition on which slots are $X$ matches, $K$ matches or neither. The matched laws depend only on the labels, so averaging over slot assignments at fixed counts preserves the product law. For $0\le x=tW\le1/2$, $e^{-x-x^2}\le1-x$ by the series for $-\log(1-x)$. Hence $\mathbb E e^{-tT}\le e^{-t\mathbb E W}$. Applying Markov to the product over $m_j$ observations gives

```math
  \Pr\!\left(\mathbb E W>\overline T_j+\frac{6}{tm_j}\ \middle|\ m_X,m_K\right)\le e^{-6}<1/400 .
```

  This controls the lower deviation of the observed cost needed for an upper confidence bound. There is no appeal to a clean-state tail under the null.

On simultaneous success of these bounds a passing run has

```math
\mu_j\le\overline T_j+\frac{6}{tm_j}+3\cdot10^{-7}\le0.4692003<0.47,
\qquad
V_XV_K<\frac{0.47^2}{0.99^4}\simeq0.229961397<0.24 .
```

Here $`c_X c_K=1`$ and the two electron gains contribute a worst-case denominator $0.99^4$. The photon gain is inside the actual predictor. This division converts electron units and does not treat a differential gain as a common multiplier. The simultaneous false-claim probability under the restricted iid LHS null is at most $0.004+2/10000+2/400=0.0092$. This includes calibration noncoverage. The procedure gives a vacuous upper bound on failed count or calibration gates. The unrestricted overlap formula in section 2 would require separate confidence limits on $A,D$ for data analysis. It is not a fallback significance test here.

### Illustrative power, conditional on a calibrated instrument

Assume exact nominal preparation and noise, zero offsets, the individual gain box, $\pi_j\ge10^{-5}$ in each setting, and clean matched samples distributed as in section 3 without outcome-dependent thinning or accidentals. Then $\mathbb E m_j\ge500000$. The binomial lower-tail bound at half the mean gives failure probability at most $`e^{-62500}<10^{-6}`$ per setting (apply Markov to $2^{-m_j}$ and use $\log 2\le3/4$). Projection is a contraction, so $W\le R^2$ and $T\le1.5W$. With $`M_j,F_j`$ the two bounds on $\mathbb E R^2,\mathbb E R^4$ in section 4, $`\mathbb E T\le M_j+tF_j`$ and $\mathbb E T^2\le2.25 F_j$. Given passing counts, Chebyshev and a union bound give miss probability at most

```math
\sum_j\frac{2.25F_j}{250000(0.45-M_j-t F_j)^2}<0.020504 .
```

Including count failures gives power above **0.979** for that alternative. The rate is an input. No power guarantee is made for an existing apparatus or contaminated samples.

## 6. Ancillary cosine scores

These are optional **population** inequalities. They do not enter the test or its error budget. The earlier auxiliary KL and power claims are withdrawn.

Start with the same fair setting choice on the $H$ ensemble. On each prompt report use the **unclipped**, unscaled score

```math
s_j=\cos\big(t_j(z-y)/c_j\big),\qquad t_X=2/3,\quad t_K=1.18
```

in reciprocal coordinate units. The pooled click score is the population mean conditional on $H,C$ across the two settings. Under the pointwise restriction it is at most $B_R=0.83171$. A second score averages over **all heralded slots**, giving every no-report the constant $d=2B_E-1=0.6552$. Its bound $B_E=0.82760$ holds even for unrestricted photon reporting. Both need the common trusted sample and factorization of section 2.

### Reduction to an operator

At fixed $\lambda$, conditional on a report, the photon prediction, offset and independent electron noise contribute arbitrary random phases. Taking independent copies of the two phase laws for the two terms suffices by linearity. For fixed phases, translations of $X$ and $K$ by a Weyl displacement remove both phases. Thus the weighted sum of the expected report scores is bounded above by the spectral supremum of

```math
H_w=w\cos(\xi X)+(1-w)\cos(\kappa K),\qquad
\xi=t_Xg_X,\quad\kappa=t_Kg_K .
```

Fourier transformation and canonical rescaling exchange the two terms, giving the same supremum for $w$ and $1-w$. This supremum is convex in $w$ as a supremum of affine functions. For pooled reports each hidden state's weight is proportional to $a+b$ and its within-state $w=a/(a+b)$ lies in $[2/5,3/5]$ when $`a+b>0`$. Thus the bound for $w=2/5$ suffices. For the all-herald score, write $`u_X,u_K`$ for the conditional mean scores on reporting, arbitrary in $[-1,1]$ if the corresponding probability vanishes. For fixed conditional laws the expression

```math
\frac{a u_X+b u_K+(2-a-b)d}{2}
```

is affine in $a,b\in[0,1]$. With two reports use the $w=1/2$ spectral bound, with one use $(1+d)/2=B_E$, and with none use $d$. This proves the loss reductions without a sampling-tail claim.

### Verifiable spectral bound

Set $\theta=\xi\kappa$ and $c=\cos\theta$. The gain box gives $`0.690<c<0.724`$. For the respective weights the integer tables `RATIO` and `EQUAL` in `verify_all.py` give coefficients $a_j(c)$ by quadratic interpolation through their three rows at $c=0.690,0.707,0.724$. With $T_j$ the Chebyshev polynomials, set

```math
f(z,c)=\sum_j a_j(c)T_j(z),\qquad h(z,c)=\sum_j a_j(c)T_j(z)T_j(c).
```

The verifier proves on the entire rectangle $-1\le z\le1$, $0.690\le c\le0.724$ that

```math
f>0,\qquad (B_*-wz)f-(1-w)h>0
```

with $`B_*=B_R,B_E`$ respectively. Indeed it maps both coordinates affinely to $[0,1]$, expands in the Bernstein basis in the second variable, and proves positivity of each coefficient polynomial in the first variable via Bernstein coefficients and recursive midpoint subdivision. For degree $n$, the coefficient of index $i$ for a monomial $x^j$ is $\binom ij/\binom nj$ for $i\ge j$ and zero otherwise. The basis is nonnegative and sums to one. Midpoint de Casteljau subdivision just restricts the polynomial to two half intervals.

In position space take $`F_*(x)=f(\cos(\xi x),c)`$. The average of $`F_*(x\pm\kappa)`$ equals $h(\cos(\xi x),c)$ by the cosine addition law. This positive periodic function is bounded above and away from zero. For any normalized wavefunction, bound the translation cross term using

```math
2|\psi(x)\psi(x+\kappa)|\le
|\psi(x)|^2\frac{F_*(x+\kappa)}{F_*(x)}
+|\psi(x+\kappa)|^2\frac{F_*(x)}{F_*(x+\kappa)} .
```

Integrating gives $`\langle H_w\rangle\le\int|\psi(x)|^2[wz+(1-w)h/f]\,dx\le B_*`$ with $z=\cos(\xi x)$. Mixtures preserve the bound.

For a check in the opposite direction take disjoint identical narrow momentum packets centered at $j\xi$ with real symmetric coefficients $v_j$ of finite support. As their widths shrink, the shift term connects neighbors exactly and the diagonal term approaches $\cos(j\theta)=T_{|j|}(c)$. The limiting quotient is

```math
\frac{w\sum_j v_jv_{j+1}+(1-w)\sum_j v_j^2 T_{|j|}(c)}{\sum_j v_j^2}.
```

At $c=0.724$ the first vector in `spectral_checks` exceeds $0.83168$ for $w=2/5$. This rejects that tighter cap on the **enlarged rectangle**. It is no lower bound for the smaller calibrated interval.

## 7. Verification and limitations

Run `python3 -B -IS -W error verify_all.py`. The verifier uses exact rational comparisons, Machin's identity with alternating arctangent bounds for $\pi$, alternating cosine bounds, positive exponential series with a geometric remainder where needed, and the polynomial checks above. Decimal displays are rounded. Five negative controls must fail for their specified reasons. The code checks the numerical inequalities and synthetic examples. The state model, analytic arguments, independence, hardware trust, calibration coverage and pointwise loss premise require the separate reasoning above and, in a real experiment, independent validation.

**STATUS: PARTIAL.** The proposed observation remains to be made.
