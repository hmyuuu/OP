# What four Bi-2212 loss measurements exclude about diffusion onset

**Partial result for [PC-2502](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2502).** The experimental part is a reanalysis of the positive-loss side of Extended Data Fig. 1(f) of [Guo et al., arXiv:2411.11164v1](https://arxiv.org/abs/2411.11164v1). The sample is optimally doped Bi-2212 at 300 K. I obtain a joint exclusion in time, wave number and precision for the measured surface channel. I also give a protocol with an exact synthetic demonstration for measuring two operational scales. **Neither electronic many-body scale has been measured here.**

## 1. Result and interpretation

Consider the following concrete hypothesis about the measured equilibrium fluctuations. In both momentum bins, at every contributing momentum, the normalized *thermally regulated* density correlator stays within 1% relative error of a unit-amplitude exponential with one common diffusion coefficient, from about **10.005 fs to 1.185 ps**. Allow arbitrary positive spectral weight outside the four sampled energies and arbitrary dynamics outside that time window, subject to the equilibrium constraints below. Restrict the putative decay energies to $0\le g\le66$ meV. This covers decay times down to about 10 fs.

Under the measurement assumptions in §2 this hypothesis is **incompatible with the plot**, even with arbitrary positive momentum weights supported within $0.020$ Å $^{-1}$ of each nominal momentum. In fact the two bins would require

| Bin | Nominal in-plane momentum along (0,1) | Necessary decay energy somewhere in the bin | Necessary $\hbar D$ for $g=\hbar Dq^2$ |
|---|---:|---:|---:|
| A | 0.19 r.l.u. | $`>3.16`$ meV | $`>28.43`$ meV Å $^2$ |
| B | 0.36 r.l.u. | $`<9.35`$ meV | $`<28.41`$ meV Å $^2$ |

The small gap in the last column is after allowing the two momentum distributions to concentrate at opposite extremes. With sharp nominal momenta even **different** coefficients would have to satisfy $`D_B/D_A < 0.825`$. The inequalities are necessary conditions under an onset hypothesis. They give no point estimates of the rates. All statements concern the specified precision and finite window. There is no presumption that the large momenta should already be hydrodynamic.

In particular, define a finite-window scalar diffusion test that must pass for every $`0<q\le Q`$ from time $t_0$ through $1.8\hbar/\mathrm{meV}$. Under the same rate cap and assumptions, either $`t_0>0.0152\hbar/\mathrm{meV}`$ or $`Q<q_B+0.020`$ Å $^{-1}$, hence in the latter case $`1/Q>1.629`$ Å. This **excluded rectangle** leaves each individual scale undetermined. The length convention is inverse angular wave number, with wavelength $2\pi/Q$. A model with screening, several modes, a nonunit residue, or decay energies outside the tested range need not obey this conclusion.

### Precisions actually checked

Use energies in meV and write $u=t/\hbar$ in inverse meV. At each contributing momentum let $C(0)=1$. The test on $a\le u\le b=1.8$ is

```math
 |C(u)-e^{-gu}|\le \epsilon e^{-gu}+\delta.
 \tag{1}
```

Each row is separately excluded. The absolute allowance is in units of the zero-time correlator. The last row additionally assumes $C(u)\ge C(a)$ for $0\le u\le a$ in B only.

| $a$ | $\epsilon$ | $\delta$ | maximum $g$ (meV) | extra early assumption | lower margin A | lower margin B |
|---:|---:|---:|---:|:---|---:|---:|
| 0.0152 | .010 | 0 | 66 | none | .0001509 | .0004946 |
| 0.0152 | .008 | .0005 | 66 | none | .0001435 | .0002278 |
| 0.0152 | .005 | .001 | 40 | none | .0004124 | .0001137 |
| 0.0152 | 0 | .0015 | 40 | none | .0012339 | .0003050 |
| 0.0304 | .005 | 0 | 66 | B as above | .0002840 | .0016239 |

Margins are rounded down in units of the contrast integral in §3, before multiplying by the unknown positive normalization. They are not confidence levels. In particular the relative-only test becomes very stringent at late times. Cases with an absolute floor address this issue. A uniform, independently established error bound on a normalized contrast integral smaller than its margin could also be absorbed. The figure does not establish such a bound on unmodelled systematics.

### Relation to the proposed experiment and literature

[Hartnoll and Mackenzie, §2.1](https://doi.org/10.1103/RevModPhys.94.041002) discuss equilibration of a region, elastic processes and the need to separate electronic from lattice equilibration. [Delacrétaz, §§2.2 and 4.3](https://doi.org/10.1038/s41567-024-02774-9) proposes precision tests of hydrodynamics and momentum-resolved charge spectroscopy. [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) use a regulated correlator at zero spatial separation and its derivative for an asymptotic onset bound. Here the test uses the regulated correlator at individual finite momenta, no derivative test, and a finite horizon. It does not sharpen a universal Planckian inequality or the fluctuation bound.

Guo et al. fit a finite- $q$ relaxational model with width $`\gamma_0+D_{\rm fit} q^2`$ in energy units, and also find a conformal fit. They discuss long-range forces at 0.05 r.l.u. Their nonzero intercept and weak dispersion motivate testing pure diffusion. I use the unscaled spectra directly, without using their fitted parameters, the fitted lines or an absolute sum-rule normalization. The additional result here is a quantitative limit on **time-domain** agreement even when no early-time Lorentzian extrapolation is made. This addresses the EELS entry point. The central experimental requirements of PC-2502, including an independently verified pre-cooling interval, remain open.

## 2. Observations and assumptions

The data are from the [arXiv v1 PDF, p. 18, Extended Data Fig. 1(f)](https://arxiv.org/pdf/2411.11164v1#page=18). The extraction uses image object 245, a 4000 by 2100 RGB raster, with zero-based coordinates from the top left. The SHA-256 of the PDF used is `582323f5ee36c4276c2471d68aa4b455097ae05f9795ea7cd73eabdce237d97d`. In rows 1040 through 1379 I took the extrema of ink (39,108,158) for A and (50,152,69) for B in each listed column range. These strips cover the selected vertical bars including their caps or the visible parts where lines overlap. These are post-selected deterministic constraints on the figure. Uncertainty from obscured pixels is not statistically calibrated.

| Point | Columns inclusive | Ink rows inclusive | Allowed plotted energy $x$ in meV |
|---|---:|---:|---:|
| A low | 3053–3062 | 1292–1315 | 3.50–3.85 |
| A high | 3175–3184 | 1306–1320 | 11.50–11.85 |
| B low | 3065–3075 | 1206–1258 | 4.30–4.65 |
| B high | 3248–3257 | 1268–1284 | 16.30–16.65 |

The horizontal ticks at $-30,0,30$ meV have centers 2544.5, 3001.5, 3458.5. Use a common horizontal zero in [3001,3002], 15.21–15.27 pixels per meV and a bar center within 1.5 pixels of the strip midpoint. The energy boxes include these choices. The right-hand vertical zero tick occupies rows 1382–1393. Assume a common zero $Y$ in [1386,1389] and allow each ordinate to range over its entire ink interval expanded by two pixels at each end. With positive signal $F$ proportional to $Y-y$, direct endpoint arithmetic gives

```math
 F_{A,l}\le 1.5 F_{A,h},\qquad F_{B,l}\ge 1.048 F_{B,h}.
 \tag{2}
```

For instance the largest possible A ratio is $(1386-1290)/(1386-1322)$ and the smallest B ratio is $(1389-1260)/(1389-1266)$. No independence of errors is used. The boxes are hypotheses about the true processed intensities. Plot bars need not be hard error bounds. Testing (2) on raw repeated measurements with simultaneous errors would be preferable.

**Observation model.** [Guo et al., Methods, pp. 15–17](https://arxiv.org/pdf/2411.11164v1#page=15) describe the energy response, matrix-element correction, zero alignment, antisymmetrization, Bose division and averaging. I idealize this procedure as follows.

* At a given contributing momentum, $S(dy)$ is a finite nonnegative equilibrium loss measure with $S(-dy)=e^{-2cy}S(dy)$ for $`y>0`$, $c=1/(2k_BT)$ at 300 K. This uses reciprocity between opposite momenta. Any retained elastic component must be included consistently. Use the very same channel for $S$ and the test.
* The corrected signal is $`L=G_h*S`$ where $G_h$ is a centered Gaussian of **variance** $h\in[5.24,5.68]$ meV $^2$. This includes Gaussian FWHM 5.4–5.6 meV around the reported 5.5 meV. Up to a common positive scale,

```math
 F(x)=[L(x)-L(-x)]+(1-e^{-2cx})L(x),\qquad x>0.
 \tag{3}
```

  The factor $1/2$ in the average is absorbed in the scale. True and calibrated energy zero agree. A residual offset inside the Bose or gain correction, energy-dependent matrix elements after convolution, a non-Gaussian response, bin integration or background subtraction must either obey the boxes with this model or be treated separately.
* Integrate (3) with arbitrary nonnegative weights common to the two energies within each bin. The variance can vary with momentum but is shared by the two energies at a fixed momentum. The quoted $0.02$ Å $^{-1}$ momentum resolution is used as a **stress-test support radius**. A resolution width by itself does not guarantee compact support. The wave numbers are $q_i=(2\pi/3.81)$ times the indicated r.l.u. in Å $^{-1}$. Use scalar $q$ or an isotropic magnitude over each footprint. The argument also works with a mixture of components if each satisfies the stated rate and correlator conditions.
* The result is for the total signal satisfying (3). It cannot assign a measured feature to electrons alone. Masking a phonon region would still allow broadening from it. No identification of a surface spectrum with a proper bulk polarization is assumed.

## 3. A contrast in time obtained from the experimental processing

At each momentum define

```math
 P(dy)=e^{-cy}S(dy)/Z,\qquad Z=\int e^{-cy}S(dy),\qquad
 C(u)=\int\cos(yu)P(dy).
```

Ignore zero-weight contributions. Detailed balance makes $P$ an even probability measure. This is the spectrally regulated thermal two-point function divided by its equal-time value. In particular $|C|\le1$. Completing the square in $G_h(x-y)e^{cy}$ and using the Fourier representation of the Gaussian gives

```math
 L(\pm x)=\frac{Z e^{hc^2/2}}{\pi} e^{\pm cx}
 \int_0^\infty e^{-hu^2/2}\cos((x\pm ch)u)C(u)\,du.
```

The integrals converge absolutely after the Gaussian factor. Thus (3) measures, with the same positive multiplier, $`\int_0^\infty K_x C\,du`$ with

```math
 \begin{split}
 K_x(u)&=e^{-hu^2/2}\{(2e^{cx}-e^{-cx})\cos((x+ch)u)
                                  -e^{-cx}\cos((x-ch)u)\}\\
 &=e^{-hu^2/2}\{p_x\cos(xu)\cos(chu)-d_x\sin(xu)\sin(chu)\},\\
 p_x&=4\sinh(cx),\qquad d_x=2e^{cx}.
 \end{split} \tag{4}
```

This is why simply convolving an odd Lorentzian with a Gaussian would change the test.

For A put $`K=K_l-1.5K_h`$, and for B put $`K=1.048K_h-K_l`$, where subscripts $l,h$ on a kernel denote the lower and higher sampled energies. In either case (2) requires a **nonpositive** weighted integral of $`\int_0^\infty K C\,du`$. We will prove it is positive in A if all $g\in[0,3.16]$, and positive in B if all $g\in[9.35,g_{\max}]$. No fitting of the unknown $Z$ is needed.

For clarity, the last step once these signs hold is as follows. There must be weight in A with $`g>3.16`$ and in B with $`g<9.35`$. A common $g=\hbar Dq^2$ would therefore give

```math
 \frac{3.16}{(q_A+.020)^2}<\hbar D<
 \frac{9.35}{(q_B-.020)^2}.
```

The left endpoint exceeds the right one. The inverse-length statement follows by covering both bins. This reasoning also gives the sharp-momentum coefficient ratio in §1 by setting the padding to zero. The comparison only uses the sign, so the indicated sign margins need not be of comparable size across the two channels.

## 4. Proof of the signs

The following details specify a reproducible finite arithmetic proof. The integrals here are numerical values in the units fixed above. Set $h_0=5.24$, $W=e^{-h_0u^2/2}$ and $M=1.8+.66u$. Let $P_K$ denote the sum of the absolute values of the two weighted kernel terms (e.g. $`|K_l|+1.5|K_h|`$). By (4), $`ch<.11`$, the corresponding weighted sums of $`p_x,d_x`$ are bounded by 1.8 and 6, and

```math
 |K|\le P_K\le WM,\qquad \int_0^\infty WM\,du<1.12.
 \tag{5}
```

At zero, $`1.04<-K_A(0)<1.12`$ and $`.98<K_B(0)<1.05`$. The bounds

```math
 |K_A(u)-K_A(0)|\le115u^2,\qquad |K_B(u)-K_B(0)|\le210u^2
 \tag{6}
```

follow by summing $`p_x(x^2+.11^2+5.68)/2+.11d_x x`$ with absolute weights. Use $1-\cos v\le v^2/2$, $|\sin v|\le |v|$ and $1-e^{-v}\le v$ for $v\ge0$. The low-energy summand alone has coefficient below 7. On $[0,.0304]$ the high-energy kernel is at most its value at zero since the sine product is nonnegative. Consequently $-1.14\le K_A\le0$, $0\le K_B\le1.06$ there. On $[0,.0152]$ also $K_B\ge.92$.

### Controlling the unspecified early times

For any even probability measure as in §3 write $\overline C_0$ for the average on $[0,a]$ and $\overline C_1$ for the average on $[a,2.4a]$. Then

```math
 \overline C_0\ge \max\{1-1.5(1-\overline C_1),\ -.22+\overline C_1/4\}.
 \tag{7}
```

To prove this it suffices by integration to substitute $s(z)=\sin(z)/z$ and $j(z)=(\sin(2.4z)-\sin z)/(1.4z)$ for the two averages with $z=|y|a$. At zero take limits. On $[0,1]$ the cosine is decreasing on the relevant arguments, so $s\ge j$, and $s\ge 1-1/6$. For $z\ge7$, use $|s|\le1/7$ and $|j|\le10/49$. In between, the verifier checks both slacks at the centers of 24000 equal subintervals. Both derivatives have magnitude below 4 by the average-of-cosines representations, since $|s'|\le1/2$ and $|j'|\le1.7$. Each slack exceeds $4/8000+10^{-11}$ at the computed centers, sufficient for rounding and interpolation. This lemma uses spectral positivity and allows the real-time correlation to change sign or oscillate.

Fix a rate cell $[L,R]$, with $g$ anywhere in it. Start with

```math
 J(g)=\int_0^\infty [K-\epsilon P_K]e^{-gu}\,du .
 \tag{8}
```

Subtract $1.12\delta$ for the absolute error in the observed window. Beyond $b$, $|C|\le1$ and the Gaussian tail cost is at most

```math
 T=(1+e^{-Lb})\,e^{-h_0 b^2/2}(1.8/b+.66)/h_0.
```

This follows by replacing the constant 1.8 with $1.8u/b$ there. Subtracting the relative penalty even outside the window is harmless. The remaining cost to subtract from (8) bounds $`\int_0^a K(e^{-gu}-C)\,du`$.

* In A, $C\le1$ and the sign of $K$ give cost at most $1.14Ra^2/2$.
* In B, for the first four tests, Jensen's inequality and (1) give $\overline C_1\ge m=(1-\epsilon)e^{-1.7Ra}-\delta$. Thus the cost is at most

```math
 1.06a\min\{1.5(1-m),1.22-m/4\}
 -.92\left(a-\frac{1-e^{-La}}L\right).
 \tag{9}
```

  Indeed, split $e^{-gu}-C=(1-C)-(1-e^{-gu})$ and apply (7) and the early kernel bounds.
* In B, for the last test, $C\ge(1-\epsilon)e^{-ga}$ up to $a$ and $\delta=0$. The cost is at most

```math
 1.06\min\left\{a\epsilon+Ra^2/2,\
 \frac{1-e^{-La}}{L}-a(1-\epsilon)e^{-Ra}\right\}.
```

  The first estimate uses $e^{-gu}-e^{-ga}\le g(a-u)$ and the second integrates the exponential.

For the first two B tests in cells with $`L>50`$, use the following direct bound instead of (8)–(9). On $[0,a]$ use (6) and (7). On $`[a,\infty)`$ integrate the lower bound $(.98-210u^2-\epsilon M)e^{-gu}$ and allow the same tail cost and absolute error. This gives

```math
 \begin{split}
 \int_0^\infty KC\,du\ \ge\ &
 1.05 a(m/4-.22)-210a^3/3-T-1.12\delta\\
 &+\frac{e^{-Ra}}R
 \left[.98-210(a^2+2a/L+2/L^2)
 -\epsilon\{1.8+.66(a+1/L)\}\right].
 \end{split} \tag{10}
```

The bracket is positive and $`m/4-.22<0`$ in those cells, as checked. This avoids combining a worst-case small initial kernel in the signal with a worst-case large one in the subtraction.

### Certifying the continuum of (8)

All boxes in §2 are closed. The mesh widths are .07 in each energy, .11 in $h$, and .04 in $g$ for A. For B the rate mesh starts at 9.35, goes to 14.75 in steps of .2, to 25.75 in steps of .5, to 65.75 in steps of 1, then to 66. A cell intersecting a smaller cap is checked in full. The value of $c$ used is $.01934086$ with allowance $10^{-8}$, verified from the [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants). The verifier uses the same constants for $\hbar$, with $\pi$ bounded from $16\arctan(1/5)-4\arctan(1/239)$ by alternating series. The identity follows by the tangent addition formula.

Here are explicit error bounds so the check does not rely on mesh convergence as evidence. Use simultaneous moment upper bounds $I_j$ on $`\int_0^\infty u^j W e^{-gu}\,du`$, $0\le j\le5$. Take $.55,1/h_0$ for the first two Gaussian moments, then $`(j-1)I_{j-2}/h_0`$ by integration by parts, **before** taking the minimum with $j!/L^{j+1}$ if $`L>0`$. Write $`M_j=1.8I_j+.66I_{j+1}`$.

Interpolate each signed summand of $K e^{-gu}$ linearly in each variable. The sum of $L^1$ errors in the summands is bounded by

```math
 \begin{split}
 B_x&=M_2+.0004 M_0+.48 I_1,\\
 B_h&=M_4/4+.12 I_3+.0004 M_2,\qquad B_g=M_2,\\
 E&=(.07^2 B_x+.11^2 B_h+(R-L)^2 B_g)/8
       +10^{-8}(17\cdot12 I_0+6\cdot6 I_1).
 \end{split}
```

For the $x$ derivative use the first line of (4). The second derivatives of the cosine coefficients are $c^2$ times the same coefficients, giving $.0004 M_0$. Two phase derivatives give $M_2$. The sum of absolute first derivatives of the coefficients for one energy is $c(2e^{cx}+2e^{-cx})$. With weights its total is at most $12c$, since the sum for $2e^{cx}$ is bounded by 6 and the sum of the weights is at most 2.5. Thus the mixed term is at most $24cu\le.48u$ times the envelope. For $h$ differentiate the Gaussian and the phases, whose derivatives have factors $u^2/2$ and $cu$. The mixed term is bounded by $.12u^3$ using the sum of the two absolute cosine coefficients in the first line of (4), which is $d_x$. For $g$ one obtains $u^2$. For $c$, the sums of coefficient and phase derivatives are bounded by $17\cdot12+6\cdot6u$ times the envelope $W e^{-gu}$. The interpolation estimate is the ordinary second-derivative error times squared step divided by eight, summed by successive interpolation with nonnegative weights.

The functional $v\mapsto v-\epsilon|v|$ is concave and $(1+\epsilon)$-Lipschitz. Apply it to each signed summand, then integrate. Consequently a lower bound is the minimum vertex value minus $(1+\epsilon)E$. In particular this argument never differentiates through zeros of an absolute value. At fixed $g,h$ the minimization over the two energy grids separates.

At each vertex use composite Simpson quadrature on $[0,3]$ with step $1/N$, $N=512$. The ordinary signed integral has quadrature error at most

```math
 \frac{3\cdot6}{180N^4}\big[(R+36)^4+36(R+36)^2+108\big].
```

In fact each complex exponential has exponent $f=-gu-hu^2/2+ i(x\pm ch)u$ with $|f'|\le R+36$, $|f''|\le6$ and higher derivatives zero. The fourth derivative factor is $(f')^4+6(f')^2 f''+3(f'')^2$. The sum of absolute coefficients is at most 6.

For the absolute values the error, including $\epsilon$, is at most

```math
 (\epsilon/N)\{1.8+1.32 I_0+17 M_0\}.
```

On each two-step panel the difference between the cumulative uniform integral weight and cumulative Simpson weight is at most one step. Integration by parts bounds the error by that step times total variation. Taking an absolute value cannot increase variation. Differentiating (4), the decaying envelope contributes at most $1.8+.66 I_0$ by integration by parts. The phases $xu$ contribute at most $17M_0$ and the phases $chu$ at most $.66 I_0$, using the absolute cosine coefficients again.

The omitted tail from 3 is below $10^{-10}$ by (5) and the same Gaussian integral estimate. Computation uses integer fixed point with scale $10^{20}$ for elementary values and rational arithmetic for the other bounds. For an exponential or a complex unit phase with argument magnitude at most 256, divide the argument by 1024, sum through degree 18 and square ten times. Each Taylor term has scaled rounding error at most $4/3$ by the recurrence (next multiplier at most $1/4$). The remainder is bounded by $2(1/4)^{19}/19!$. The starting absolute error is below $4\cdot10^{-19}$. The true intermediate moduli before squaring are at most $`e^{1/2}<1.65`$ for a real positive input (at most 1 before reduction), and at most one otherwise. Hence an error $d$ propagates by at most $3.31d+2\cdot10^{-20}$ while $`d<10^{-13}`$. Ten iterations give error below $10^{-13}$. The signed vertex products use bounded factors (each below 3 in magnitude before linear combination), two cosine terms per energy and positive Simpson weights of total 3. Even allowing $10^{-10}$ error in each integrated sum suffices by the product rule for errors. The check deducts $10^{-9}$ jointly for this arithmetic and the omitted tail. Exponentials in separate penalties are rounded out by $10^{-13}$.

Subtracting these bounds and the early and late penalties yields the positive lower margins in §1. This completes the conditional exclusion.

### A compatible positive spectrum

The four boxes are consistent with positive equilibrium spectra under (3). At the nominal momenta let $P$ be a centered Gaussian with variance $v=42$ in A and $70$ in B, in meV $^2$, so $C=e^{-vu^2/2}$. Then $S\propto e^{cy}P$ satisfies detailed balance. With $h=5.45$, (3) is proportional to

```math
 (2-e^{-2cx})\,e^{-(x-cv)^2/[2(v+h)]}
 - e^{-(x+cv)^2/[2(v+h)]}.
```

Use the four energy midpoints and $Y=1387.5$. Scale the signals at the higher energy to 74 and 111 pixels above zero respectively. The verifier checks that both lower-energy predictions and the two reference heights fall strictly inside the unexpanded ink intervals. This control only demonstrates feasibility for the four selected points. It makes no claim about the rest of the spectrum.

## 5. Why the two electronic scales remain undetermined

**Screening.** With sign convention $`\delta n=\Pi\,\delta\mu_{\rm tot}`$, take a compressibility $`\chi>0`$, a scalar proper response $\Pi=\chi Dq^2/(Dq^2-i\omega)$ in frequency units, and $`\delta\mu_{\rm tot}=\delta\mu_{\rm ext}-V(q)\delta n`$. Solving gives

```math
 \chi_{\rm ext}=(\Pi^{-1}+V)^{-1}
 =\frac{\chi Dq^2}{Dq^2[1+\chi V(q)]-i\omega}.
```

Even with perfect proper diffusion, $V=v/q^2$ gives an apparent intercept $D\chi v$ while continuity still holds. This example explains why one cannot interpret a fitted intercept as a local equilibration rate. A layered surface involves an additional projection. Inverting a single projected scalar as if it were the bulk response can lose information. See also [Sung, arXiv:2607.21206](https://arxiv.org/abs/2607.21206) for the separate issue of the proper small- $q$ limit.

**Unobserved electronic degrees of freedom.** Here is an explicit identifiability obstruction even with a known charge kernel. Append to an unchanged charge sector two equally heat-capacitive electronic populations with linear temperature deviations $`\theta_1,\theta_2`$. Their thermoelectric coupling to charge vanishes. Let each diffuse with $`D_e>0`$ and exchange energy with the other through terms $`\mp\lambda(\theta_1-\theta_2)/2`$ in their respective equations. Total electronic energy diffuses, while the temperature difference has rate $\lambda+D_e q^2$. All eigenvalues of the decay matrix are nonnegative. This model conserves electronic energy and can satisfy equilibrium detailed balance by adding independent noise in the sum and difference modes with strength twice the respective rate times the equilibrium variance. There is no lattice sink.

A charge probe and even a probe only of the sum have identical responses for all $`\lambda>0`$. A unit uniform temperature imbalance reaches tolerance $\eta$ at $\log(1/\eta)/\lambda$. The length at which mixing and diffusive rates compete is $\sqrt{D_e/\lambda}$. These can grow without bound with no change in the measured sector, and $D_e$ can be varied too if only charge is measured. A charge-only inference of common electronic temperature would therefore require additional microscopic assumptions. This example establishes a limitation for linear transport models, without attributing an extra band to this particular crystal.

**Cooling and current decay.** The interval in §1 extends well into a range where energy transfer could matter. [Konstantinova et al., Science Advances 4, eaap7427](https://doi.org/10.1126/sciadv.aap7427) used electron diffraction and time-resolved photoemission in optimally doped Bi-2212 and found subpicosecond energy transfer to selected optical phonons under photoexcitation. Those pump conditions cannot establish a quantitative cooling rate in the present weak-response experiment. Neither equilibrium EELS nor the time-domain exclusion provides the required calorimetric gate. Also, in a sector with $`\partial_t j=-\Gamma_J j-v^2\nabla n`$ and $\partial_t n=-\nabla\cdot j$, the uniform current decays at $\Gamma_J$ and the slow charge mode has rate $v^2q^2/\Gamma_J+O(q^4)$. The electronic mixing rate in the preceding example is still arbitrary. A fitted transport or photoemission lifetime cannot substitute for the joint test.

## 6. A prospective measurement and its decision rule

The following is a proposal for a new run. Its ability to resolve a chosen window should be established on calibrations before fitting for onset. It is an operational definition for the observables, preparations and resolution specified, sensitive to nonthermal distributions independently of hydrodynamic closure.

1. **Prepare several weak gratings.** In the normal state vary the in-plane grating wave number, direction, delay and sign of the modulated component. Use weak patterned heating and an independent potential drive. Include $q=0$ controls and a pair of heating protocols with different initial orbital or momentum populations, tuned to equal deposited energy and charge profiles. Extrapolate to small amplitude, check superposition and harmonics, and calibrate the full spatial and temporal impulse responses and depth sensitivity. A time-resolved diffraction signal needs phase or sign information for linear amplitudes. Reject bins whose transfer functions or signal floors preclude the target precision. If a pump or probe cannot reach the boundary, report censoring.
2. **Verify the pre-cooling interval on the same preparation.** Compare electronic excess energy, phonon occupations from calibrated time-resolved diffuse scattering, and deposited energy, including escape through the illuminated volume. Bound the cumulative transfer in units of initial electronic energy, using a matched uniform pump to separate transport from loss. Also check the modulated components with a local energy balance, since the uniform lifetime alone does not bound a spatially varying sink. Include unobserved branches, pump absorption in the lattice, post-pulse work and boundary fluxes in the uncertainty budget. In the presence of backflow bound the integral of absolute exchange, since a small net transfer could hide it. End the safe window at the last delay $t_L$ for which the upper loss bound stays below a predeclared threshold such as 1% from excitation onward. An unbounded missing energy channel makes the gate inconclusive. If the gate closes before the instrument can resolve a thermal interval, that run gives no positive measurement.
3. **Test a common local electronic state.** On replicated preparations resolve the distribution using time- and position-sensitive photoemission or grating harmonics of occupied and independently calibrated spectral weight. Fit shifts in $T,\mu$ and any retained drift to one set of sectors. Predict held-out sectors, energy and particle density with equilibrium calibrations including spectral changes. Test equality of the two matched preparations after conditioning on the local conserved fields. A good Fermi-edge fit alone would miss a population imbalance. Add probes of any independently long-lived electronic variables. State which sectors are accessible.
4. **Test transport out of sample.** Determine the static response matrix $X$ and transport matrix $M$ from independent long-wavelength calibrations. In the purely diffusive case for density and electronic energy deviations $z$, the prediction after release is $`\dot z=-q^2 M[X^{-1}+V(q)e_n e_n^T]z`$ with $e_n$ selecting density. This follows by taking flux proportional to the negative gradient of the conjugate forces. Include thermoelectric mixing, boundaries and the measured detector projection in the forward calculation. Alternatively, use a validated screened geometry. If momentum or another current is slow, retain its dynamical equation and independently calibrated relaxation rate. Record the uniform current response separately. Do not declare electronic equilibration when current first vanishes. Estimate the initial conserved profiles or anchor at the proposed start and predict subsequent delays, cross responses and held-out wave numbers without fitting a new diffusivity in each bin. With a moving anchor require a minimum number of future delays and measurable evolution. Insufficient variation or a poorly identified matrix prevents a positive result.
5. **Return the range and its uncertainty.** Fix per-channel residual scales and tolerances in advance. Construct simultaneous error intervals for the signed deviations from the thermal, preparation-independence and transport predictions, including calibration and instrument uncertainties. A point passes if all intervals lie inside their tolerance bands, fails if one is disjoint, and is otherwise unresolved. For each candidate start $t_j$ test every available delay $`t_j\le t\le t_L`$ and every measured $q\le q_i$ for all prescribed directions and protocols. Record the largest certified $q_i$ and the largest one still possible. For a fixed required coverage read off the earliest passing delay. Invert the wave-number endpoints for lengths. Report the whole boundary when time and wave number trade off. A single pair is justified on the grid if there is a common earliest passing delay and largest passing cutoff achieved together, or after specifying one cutoff in advance.

For fixed predictions and rectangular independent admissible residual sets, the possible and certain windows of step 5 are sharp on the grid. A simultaneous choice inside all bands exists precisely when each interval intersects its band, by taking each coordinate in the intersection. All choices work precisely when each interval is contained. With shared nuisance parameters the outer test is only necessary and the inner one sufficient unless joint feasibility is checked. For off-grid coverage, a known Lipschitz bound $`L_t|\Delta t|+L_q|\Delta q|`$ on each residual permits inflating its uncertainty by that amount over its cell. Without such control, claim only the sampled range. A physical interpretation of these tests as *all* local electronic equilibration still depends on adequate mode coverage.

### Exact synthetic demonstration

This example uses **simulated data** to check the decision rule and its rejection behavior. Use delays $10n$ fs for $0\le n\le9$ and $q_i=.01i$ Å $^{-1}$ for $0\le i\le4$. Suppose the independent prediction for each of two diagonal conserved modes is $.99^{ni^2}$ times its initial amplitude. Measured charge and heat have extra factors $.9999^{ni^4}$ and $s^n$ respectively, where $s=.9988$. This represents a positive fourth-gradient decay correction and uniform cooling. Normalize each transport error to the leading prediction. Let a held-out population mismatch be $.30/2^n$ and a separately measured current transient be $10^{-n}$, both in fixed reference units. In this example the current transient is included as a conservative check on using the purely diffusive model.

Take simultaneous half-width .003 on each of the four residuals and tolerance .05. For the cooling gate use $1-s^n$ with half-width .0002 and threshold .01. The gate passes through $n=8$ and fails at $9$. The current transient already passes at $2$, when the population mismatch still fails. At $3$ it passes too. The largest fourth-gradient error through $8$ at $i=2$ is $1-.9999^{128}$, safely below tolerance. At $i=3$, $1-.9999^{648}$ fails even allowing error. Monotonicity in $i$ and the verifier's exhaustive rectangle check give the same certain and possible windows, exactly $3\le j\le8$ and $i=1,2$ for nonzero coverage. The grid estimates are **30 fs and 50 Å**, with last safe delay 80 fs. Replacing $s$ by .98 makes the gate close before any joint pass. The verifier deliberately attempts a positive claim for that trace and requires rejection.

## 7. Reproduction and scope

Run `python3 verify_all.py` with standard Python 3.8 or later. It uses only the standard library, no network and no random samples. The captured stdout is in `verification_output.txt`. The numerical certificate starts from the displayed ink extrema and tick calibration. To repeat their extraction, the optional single argument is a local copy of the [original arXiv PDF](https://arxiv.org/pdf/2411.11164v1) matching the stated hash. That mode also checks the raster dimensions, tick runs and all four extrema before doing the same proof. The hash check intentionally rejects repackaged PDFs. These checks do not validate the experimental assumptions, establish statistical coverage of the pixel intervals, or replace a new measurement.

The strongest experimental conclusion here is a conditional exclusion for the regulated surface fluctuations. The weak-drive, pre-cooling, multichannel demonstration in a real candidate metal and a positive determination of its electronic $\tau_{\rm eq}$ and $\ell_{\rm eq}$ are outstanding.
