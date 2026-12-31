# From angle-dependent magnetoresistance to a bound on Sondheimer oscillations

**PC-008355 (PC-8355) · Partial Result · 2026-12-30**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

There is a quantitative obstacle to using existing Hg1201 evidence to predict the proposed experiment. Within the four-pocket relaxation-time model below, the absolute scale of one published magnetoresistivity difference—together with the preprint-derived upper limits **$U\le 2.8$ and $K\le 1.2864$**—already forces the largest vertical mean free path below **0.36 layer spacings**. This conclusion allows an absolute discrepancy of 0.080 Ω cm on that reading. Transferring the same bound to a ten-spacing film forces the entire surface-return correction to longitudinal resistivity below **$8\times10^{-14}$** of bulk zero-field resistivity, at any normal field in the model. Even a 10 ppm target would require over 2.6 times the allowed hopping–lifetime product.

How well supported is that extrapolation? A separate interval certificate quantifies a **tension with the preprint-derived parameter ranges $K\in[1.0716,1.2864]$ and $U\in[2.4,2.8]$**: confined strictly to that rectangle, the best possible maximum absolute error on all 42 Figure 1e data values for the single-caliper model (Eq. 2) is **between 0.07529 and 0.07530 Ω cm**, and even arbitrary parallel mixtures confined to $K\in[1.0716,1.2864]$, $U\in[2.4,2.8]$ have error above **0.060 Ω cm**. These bounds hold **only** inside that constrained rectangle (with $K$ and $U$ left free, Eq. (2) fits all 42 readings to $\approx 0.020\,\Omega\,\text{cm}$ at $K\approx 1.795$, $U\approx 1.153$, $r\approx 0.371\,\Omega\,\text{cm}$, although that value of $K$ conflicts with the Yamaji-angle caliper). These are deterministic comparisons to tabulated central values, with no statistical rejection claim. They put a limit on the precision one can reasonably assign to the model within the preprint-derived caliper and mobility ranges.

Two further results do not use the absolute Hg1201 calibration.

* A nearly sharp bound for an observable three-cycle test on two thicknesses follows from a positive mixture over flight times. At the mobility ceiling specified in §6, the largest worst-case error margin is bracketed by **15.301 and 15.303 ppm** of normalized complex conductivity. The optimization admits slower components, arbitrarily many specular reflections and aliasing.
* For a different, optimistic parameter set drawn from the theory proposal, an analytic nonasymptotic lower bound guarantees alternating signs through three periods for 25 and 30 spacings. It gives **more than 15 ppm** in longitudinal resistivity relative to a precisely defined smooth background even after tensor inversion. This construction has a much longer vertical mean free path and higher mobility. Its simultaneous realization above $T_c$ is unknown.

The question of existence in a realizable underdoped film is open. No film data are generated here. Neither the conductivity fit nor coherent motion across a film follows from observing an angular peak.

## 2. Data and conventions

**Provenance.** The inputs come from [the published Hg1201 measurement, Fig. 1e, Methods and Table 1](https://www.nature.com/articles/s41567-025-03032-2), [the publisher's Figure 1 archive](https://static-content.springer.com/esm/art%3A10.1038%2Fs41567-025-03032-2/MediaObjects/41567_2025_3032_MOESM1_ESM.zip) and [the preprint, Methods, Eqs. (2)–(13) and Table I](https://arxiv.org/pdf/2411.10631). The verifier contains the numerical columns of `Chan_Fig1e_data.txt` with identical angle columns merged. The data are **bulk** $\Delta\rho_c(B,\theta)=\rho_c(B,\theta)-\rho_c(0)$ in Ω cm for 14 angles at each of 72, 50 and 25 T, azimuth zero, 85 K. The reported sample has $p=0.10$ and $T_c=74$ K. The values driving the bounds include

| Polar angle from $c$ | $\Delta\rho_c$ at 72 T, Ω cm |
|---:|---:|
| 31.0741° | 0.1343 |
| 32.2851° | 0.1405 |
| 43.6292° | 0.2353 |
| 60.7697° | 0.4017 |
| 90.4305° | 0.4866 |

Use $e>0$, period $c$ along the layer normal, hopping energy $t>0$, cyclotron mass $m$, relaxation time $\tau$, mobility $\mu=e\tau/m$, and $u=\mu B$. Write $U=72\,{\rm T}\,\mu$. The horizontal component of the orbit projected on the in-plane field direction has momentum-space half-width $k_{\rm cal}$, in inverse length. Put $K=c k_{\rm cal}$. At azimuth zero the four symmetry-related ellipses have the same caliper. The box used for the audit is

$$
 2.4\le U\le2.8,\qquad 1.0716\le K\le1.2864. \tag{1}
$$

It uses the indicated $2.6\pm0.2$ transport fit and $0.124\pm0.010$ Å$^{-1}$ caliper from the preprint, with a deliberately widened $9.4\le c/{\rm Å}\le9.6$ around the [reported Hg1201 scale of 9.549 Å](https://arxiv.org/pdf/1310.0148#page=3). These are modeling choices, with no assertion of joint coverage. In particular the caliper estimate uses a geometrical approximation. The fit below allows all of (1) independently of the absolute resistance scale. It tests the stated forward equation without imposing the fitted $t$ or assuming the numerical implementation or loss function used in the experimental paper.

**Model.** Take spin-degenerate parabolic in-plane pockets with vertical dispersion $-2t\cos(k_z c)$, a momentum-independent exponential relaxation law, and no other currents. Use leading weak warping in the tilted bulk calibration, so the in-plane orbit is unaffected by $v_z$, its uniform time angle advances by $u\cos\theta$ per lifetime and vertical resistivity is $1/\sigma_{zz}$. The latter neglects mixing with transverse conductivity. In the film take the field exactly normal, assume a uniform in-plane electric field, conserve the in-plane velocity at a specular reflection and erase its nonequilibrium first angular harmonic at a diffuse one. The normal-field calculation uses the full flight-time integral. There is no stationary-phase or large-$u$ approximation.

## 3. A falsifiable bulk calibration

### 3.1 Forward equation

For one caliper let $A=uK\sin\theta$, $b=u\cos\theta$, $s$ denote elapsed time in units of $\tau$, and $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. Use

$$
 F(K,u,\theta)=\frac{\sigma_{zz}(B,\theta)}{\sigma_{zz}(0)}
 =\int_0^\infty e^{-s} J_0\!\left(As\operatorname{sinc}(bs/2)\right)\,ds,
 \qquad M=F^{-1}-1. \tag{2}
$$

Indeed the projection along the in-plane field is a sinusoid $k_{\rm cal}\cos\phi$ in the uniform time angle, also for an ellipse. Conservation of momentum along the field gives a change of vertical phase of amplitude $2K\tan\theta\sin(bs/2)$. Averaging the product of the two vertical velocities first over the initial vertical phase gives a cosine of this change, then averaging over $\phi$ gives (2) by the defining angular integral of $J_0$. The limit at $b=0$ is continuous in this model. Integrating the exponential against the angular cosine at $b=0$ gives $F=(1+A^2)^{-1/2}$ by the tangent substitution. Taking this weak-warping limit near a parallel field is a substantive physical assumption. In-plane orbital feedback, including closed side orbits, can change it.

For $b\ne0$, write $F=1-R_1(1-R_2(1-\cdots))$ with
$$
 R_j=\frac{2j-1}{2j}\frac{A^2}{1+j^2 b^2}. \tag{3}
$$
To see this, the $J_0$ series follows by integrating the cosine series. Its argument here is bounded by $2|A/b|$, so termwise integration is valid. For $I_j=\int_0^\infty e^{-s}\sin^{2j}(bs/2)\,ds$, integrating the second derivative twice gives
$(1+j^2 b^2)I_j=j(2j-1)b^2 I_{j-1}/2$. With $I_0=1$ this yields (3). Once $j^2 b^2\ge1$, the ratio decreases with $j$ (differentiate the expression in (3)). When also $A^2<1+j^2 b^2$, the nested tail starting at that index lies in $[0,1]$ by the alternating series test. The implementation applies one more factor to such an enclosure.

For the near-parallel row use the more stable bound
$$
 \left|F-(1+A^2)^{-1/2}\right|\le |A|b^2/4. \tag{4}
$$
The angular integral gives $|J_0'|\le1$, averaging $1-\cos t$ gives $|1-\operatorname{sinc} v|\le v^2/6$, and $\int_0^\infty s^3e^{-s}ds=6$.

### 3.2 An absolute minimax error and a mixture obstruction

Let $y_i$ denote the 42 source values and use the tabulated angles and fields as exact inputs. Put $u_i=U B_i/(72\,{\rm T})$ and let $r>0$ be the zero-field $c$-axis resistivity in Ω cm. Then
$$
 0.07529 <
 \inf_{(K,U)\in(1),\,r>0}\max_i |r M_i-y_i|
 <0.07530. \tag{5}
$$
The parameter domain is the closed rectangle in Eq. (1).

**Upper bound.** Set $K=1.2864,\ U=2.4,\ r=0.211068$. `fit_example` checks every residual using (3) through index 69 with enclosed tail, or (4) for the last angle.

**Lower bound.** Label the first four rows printed in §2 by $a,b',c',d'$ in order. At 72 T, `cover` proves over the entire rectangle, with $E=0.07529$,
$$
 M_a(y_{d'}+E)<M_{d'}(y_a-E),\qquad
 F_{c'}-F_{d'}>1/4. \tag{6}
$$
All four $F$ lie strictly between zero and one. The first inequality makes the required upper and lower bounds on $r$ incompatible. The inequalities are uniform by compactness, so the infimum is strictly larger than $E$. The interval proof bisects both coordinates alternately, enclosing each factor through index 15 by its increasing dependence on $K,U$. It uses $U^2/(1+j^2U^2\cos^2\theta)$ as one monotone expression. Sibling boxes include their shared edge. The run covers the domain in 2,964 accepted cells, with maximum depth 31. Any undecided cell at the depth limit fails verification.

**Mixtures.** The second inequality in (6) survives averaging the normalized conductivities with any field- and angle-independent probability weights on (1). Write $f=\bar F_{c'}$, $g=\bar F_{d'}$. For $f-g>\delta=1/4$,
$$
 \frac{1/f-1}{1/g-1}=\frac{g(1-f)}{f(1-g)}
 <\left(\frac{1-\delta}{1+\delta}\right)^2=0.36.
$$
The right edge is obtained at $f=g+\delta,\ g=(1-\delta)/2$ by differentiation. But $0.2353-0.060>0.36(0.4017+0.060)$. Thus at least one residual exceeds **0.060 Ω cm** even for those mixtures. This comparison is independent of $r$. The support restriction matters for thermally broadened pockets.

### 3.3 Eliminate the unknown mass and hopping from the flight-length estimate

Define
$$
 v_m=2tc/\hbar,\quad L=v_m\tau/c=2t\tau/\hbar.
$$
For $g_p$ identical pockets the spin-inclusive two-dimensional density of states per pocket is $m/(\pi\hbar^2)$. A uniform vertical phase gives a zero-field velocity moment $v_m^2/2$. Allow a multiplicative occupation factor $\zeta\in[0.95,1]$ in that vertical moment, equal to one for a degenerate open cylinder. The lower limit is an assumption. In the constant-DOS band at finite temperature it suffices that the chemical potential exceeds the highest subband bottom by $k_BT\log 19$, by integrating the Fermi derivative from the band edge. The absolute normalization gives
$$
 \sigma_{zz}(0)=\frac{g_p e^2\tau m}{\pi\hbar^2 c}\frac{\zeta v_m^2}{2}
 = g_p\,\frac{e^2}{h_{\rm P}}\frac{e c}{\hbar \mu}\zeta L^2,
 \qquad
 L^2=\frac{100 (h_{\rm P}/e^2)(\hbar/e)\mu}{g_p\, c\,\zeta\, r}. \tag{7}
$$
Here $h_{\rm P}=2\pi\hbar$, $c$ is in metres and $100/r$ is in S/m. In particular a low-temperature mass from a reconstructed phase is unnecessary. We require $g_p=4$ for the numerical flight-length calibration. Here $Lc$ is the fastest carrier's **mean** projected path over one relaxation time. Exponential relaxation allows rarer flights much longer than this.

**Single caliper.** If all 42 errors are at most 0.080 Ω cm, then $L<0.30$. On each cell of `cover` either $(y_{b'}-0.080)/M_{b'}>(y_{d'}+0.080)/M_{d'}$, or the former lower bound on $r$ already gives $L^2<0.09$ in (7) with the cell's largest $U$, smallest allowed $c$ and smallest $\zeta$. Equation (5) supplies a nonempty example at this discrepancy budget.

**Near-parallel datum alone.** Permit a distribution of calipers with $\mathbb E K^2\le1.2864^2$ under the zero-field vertical conductivity weights, a common mobility in (1), and actual angle within $1^\circ$ of parallel. No lower caliper bound is needed. With $A_*=2.8(1.2864)$ and $b_*=2.8\pi/180$, (4), Cauchy–Schwarz and convexity of $(1+x)^{-1/2}$ give
$$
 \bar F\ge (1+A_*^2)^{-1/2}-A_* b_*^2/4>0.265.
$$
Allow an absolute discrepancy of 0.080 Ω cm on 0.4866 Ω cm. Thus $r\ge(0.4866-0.080)/(\bar F_{\min}^{-1}-1)>0.146$ Ω cm, using the displayed analytic floor for $\bar F_{\min}$. Equation (7) gives **$L<0.36$**, or $t\tau<0.119$ meV ps. For different tolerances simply replace 0.080 in this inequality. This second result makes no demand on the fit at other angles.

Both upper bounds use (7) as the absolute zero-field normalization. They can be stated as $t\tau/\hbar<0.15$ and $<0.18$, respectively. These ratios measure interlayer hopping relative to the relaxation energy. The relaxation time here is a transport time. Inferring a spectral linewidth would require a separate lifetime assumption.

The 0.080 allowance is a sensitivity choice just above (5), with no interpretation as a measurement error bar. There is no proof that the true error in (2) or in the normalization (7) falls within these assumptions. An extra conductivity channel, a different pocket multiplicity, vertex corrections, or a different lifetime for vertical transport can invalidate the inference. In particular a sub-spacing estimate is reason to question a coherent three-dimensional band description itself.

## 4. A flight-time representation that includes both surfaces

The film result is logically independent of (2). It uses the same $L$ only when a bulk-to-film transfer is explicitly made.

### 4.1 The measured tensor

For a normal field let $z=1-iu$, and choose the Hall sign so the bulk complex first-harmonic response is $1/z$. For one parabolic ellipse the velocities in its principal axes are proportional to $\cos\phi/\sqrt{m_x}$ and $\sin\phi/\sqrt{m_y}$. Their correlation after an angular advance has diagonal coefficients proportional to $1/m_i$ multiplying the cosine and antisymmetric coefficient $1/\sqrt{m_x m_y}$ multiplying the sine. This follows by averaging over the starting angle. Summing equal rotated pockets related by a quarter-turn replaces the two diagonal weights by their mean. Consequently, with zero-field *bulk* in-plane conductivity $\sigma_0$, the normalized physical conductivity and resistivity in complex notation are
$$
 s_{\rm phys}=\mathcal L_\beta(g),\qquad
 \rho/\rho_0=1/s_{\rm phys},\qquad
 \mathcal L_\beta(w)=\Re w+i\beta\Im w,\qquad
 \beta=\frac{2s_e}{1+s_e^2},\quad
 s_e=\sqrt{m_x/m_y},\qquad \rho_0=1/\sigma_0. \tag{8}
$$
Here the complex scalar represents a matrix with equal diagonal entries and opposite off-diagonal entries. The real part is longitudinal. In a film of known thickness use the corresponding sheet-to-volume conversion. From measured longitudinal and Hall resistivities one inverts the tensor, normalizes and undoes $\mathcal L_\beta$ to obtain $g$. We assume the pockets have identical scattering and normalized flight distributions under the rotation. For $s_e=2.6$, $\beta>2/3$. The signal normalization never uses the zero-field **film** conductivity as a substitute for $\sigma_0$.

### 4.2 Unfold the reflections

For a fixed nonzero vertical speed put $x=d/(|v_z|\tau)$, where $d$ is film thickness. Let the two probabilities of specular reflection be $p_1,p_2\in[0,1]$, and let $a_i=1-p_i$. Allow them to depend on the speed or energy, but keep them fixed along a specular trajectory and independent of field and in-plane phase. A first angular harmonic propagates by $\exp(-zs)$ for dimensionless time $s$, because the linear relaxation equation has decay rate one and rotates at rate $u$. Relative to the bulk particular solution, outgoing fractional deficits at the two faces solve
$$
 D_1=a_1+p_1 qD_2,\qquad D_2=a_2+p_2 qD_1,\qquad q=e^{-zx}.
$$
Averaging the exponential propagation over starting depth and both directions multiplies the mean deficit by $(1-q)/(zx)$. Solving gives
$$
 g_x=\frac1z-\frac{(1-q)(a_1+a_2+(p_1a_2+p_2a_1)q)}
 {2xz^2(1-p_1p_2q^2)}. \tag{9}
$$

Set $A_0=(a_1+a_2)/2$, $P=p_1p_2$. Multiplying the subtracted term in (9) by $xz^2$ gives $A_0-\sum_{n\ge1}c_n q^n$, where
$$
 c_{2j+1}=P^j a_1a_2,\qquad
 c_{2j+2}=P^j(p_1a_2^2+p_2a_1^2)/2,\qquad j\ge0.
$$
For $P<1$ the series is analytic around $q=1$. Evaluating and differentiating there gives $\sum c_n=A_0$ and **$\sum n c_n=1$**. In particular a perfectly reflecting face paired with a diffuse one can move weight to doubled paths. Ignoring these paths can give an incorrect visibility constraint.

Assign mass $n c_n$ to the dimensionless flight $X=nx$ and mix over velocities and energies with their nonnegative bulk transport weights. For $P=1$ or $v_z=0$ assign mass to infinity. This constructs a **probability** law $\nu_d$. For common mobility and $\beta$ one has
$$
 z^2 g_d=z-a+R(u),\qquad
 a=\int X^{-1}d\nu_d,\qquad R(u)=\int \frac{e^{-X}}{X}e^{iuX}\,d\nu_d. \tag{10}
$$
The infinite-flight terms vanish. Assume $a<\infty$, automatic for bounded vertical mean free paths and $d>0$. With unchanged surfaces and band, changing thickness by a factor $\lambda$ pushes the law forward by $X\mapsto\lambda X$. No assumption that all carriers have the same velocity is used. Each component has phase $\mu B X$ and inverse period $\mu X/(2\pi)$ proportional to thickness. An average generally has a field-dependent envelope and phase. A finite alternating trace alone cannot prove a unique period.

## 5. An upper bound in actual longitudinal resistance

Define the no-return background by $g_{\rm bg}=(z-a)/z^2$ in (8). This removes only $R$ in (10), retaining the surface loss and Hall mixing. Suppose $|v_z|\tau/c\le L$ and $d=Nc$. Then $X\ge x_0=N/L$ and $a\le1/x_0$, $|R|\le b_0=e^{-x_0}/x_0$. For $2/3\le\beta\le1$, the operator $\mathcal L_\beta$ has singular values $1,\beta$. The physical conductivity changes by at most $b_0/|z|^2$. The background modulus is at least $(\beta-1/x_0)/|z|$ by the triangle inequality. Subtract the two exact complex reciprocals to obtain, when the denominator factors are positive,
$$
 \frac{|\rho_{xx}-\rho_{xx,{\rm bg}}|}{\rho_0}
 \le \frac{b_0}{(\beta-1/x_0)(\beta-1/x_0-b_0)}. \tag{11}
$$
This controls the whole return term, including its nonoscillatory portion and every multiple flight, without linearizing resistivity. The bound decreases with $x_0$ on this domain.

If the bulk near-parallel bound $L<0.36$ applies in the film, (11) is below $1.9\times10^{-7}$ for $N\ge5$ and below $8\times10^{-14}$ for $N\ge10$. The transfer requires the bound on the **largest** vertical mean free path of all relevant film carriers. A small bulk average in a general multiband metal is inadequate.

Conversely a 10 ppm excursion ($10^{-5}\rho_0$) requires $x_0<10.4$. At ten spacings that requires $t\tau>0.316$ meV ps, or $\tau>0.93$ ps if $t=0.34$ meV, the central hopping in the [preprint fit](https://arxiv.org/pdf/2411.10631#page=20). For **three cycles of the fastest one-way component** from zero field through $B_{\rm end}$, one also needs $\mu B_{\rm end}x_0\ge6\pi$, hence $\mu B_{\rm end}>1.81$ if that speed is attained and defines $L$. This last condition is specific to that component. Slower flights can complete more cycles. Section 6 treats their possible confusion with the target.

## 6. How much can a mixture mimic on a finite field window?

### 6.1 A specified test with no fitted smooth background

Take thicknesses $d$ and $6d/5$ and fields $B_j=jB_*/6$ and $5 B_j/6$, respectively, $j=0,\ldots,6$. Assume $\mu B_*\le2.8$, as in a 72 T window with (1). Let $h$ be the dimensionless field step of the film under test. At each reading form
$$
 Y_j=\Re[(1-ijh)^2g_j].
$$
It has constant background $1-a$. For one film define the signed margin
$$
 D_h=\min_{0\le j<6}\frac{(-1)^j(Y_j-Y_{j+1})}
 {C_j(h)},\qquad C_j(h)=2+[j^2+(j+1)^2]h^2. \tag{12}
$$
Take the smaller of the two margins. If it is positive it is the exact distance, in maximum complex error $|\delta g_j|$ per reading, to losing a strict alternation. Indeed the coefficient norm at reading $j$ is $1+j^2h^2$, and antiparallel worst errors on the endpoints of any one swing realize the summed cost. Thus ppm here refers to the reconstructed $g$ in units of $\sigma_0$. It includes the effect of the $z^2$ multiplication. In particular, an absolute error bound on $s_{\rm phys}$ must be divided by $\beta$ for a safe bound on $g$. Calibration errors in $\mu,\beta,\sigma_0$ and field-dependent backgrounds need separate control.

**Theorem.** Over the entire class of probability laws in (10) obeying thickness scaling, and $0<\mu B_*\le2.8$, the supremum of the paired margin lies in
$$
 (15.301,\ 15.303)\times10^{-6}. \tag{13}
$$
This is a threshold for the specified equal-step test with first reading at zero and fixed sign. It does not limit every possible estimator, offset or phase convention. A broad spectrum could pass the test. More field samples and independent checks of frequency are essential in an experiment.

### 6.2 A sharp certificate without any delay cutoff

For a single flight set $v=hX$. Its $j$th numerator in (12) is
$e^{-v/h}(h/v)(-1)^j[\cos(jv)-\cos((j+1)v)]$.
Use the following nonnegative weights, in order from $j=0$,
$$
 w=(0,35981289661,16236218342,43905800617,18714578460,38230675897).
$$
Let $P_w(v)$ be the sum of the signed cosine differences with these weights and $C(h)=\sum_j w_j C_j(h)$. A minimum is bounded by the weighted sum of numerators divided by $C(h)$. It suffices to bound this ratio for each flight on the thicker film, whose step satisfies $h\le H=7/18$.

Where $P_w\le0$ the upper bound is automatic. For $v\ge H$ the logarithmic derivative of $h e^{-v/h}/C(h)$ with respect to $\log h$ is $1+v/h-hC'(h)/C(h)>0$ since $hC'/C<2$. Thus it suffices to prove $P_w\le0$ up to $H$ and then, for $\eta=15.303\times10^{-6}$,
$$
 P_w(v)-\eta C(H)(v/H)\exp(v/H)<0. \tag{14}
$$
`dual` checks the following bounds over continuous intervals.

1. Up to $1/5$ the degree-three cosine Taylor bound gives $P_w(v)\le c_2 v^2+c_4 v^4$ with $c_2=\sum_j(-1)^j w_j(2j+1)/2$ and $c_4=\sum_j w_j[j^4+(j+1)^4]/24$. It checks $c_2+c_4/25<0$.
2. On $[1/5,3.14]$ bisect cells, testing $P_w$ itself whenever the left endpoint is below $H$, and the left-hand side of (14) otherwise. Either function $f$ has $f''\le M_2=\sum_j w_j[j^2+(j+1)^2]$ by convexity of the subtracted term. On a cell with midpoint $m_0$ and radius $r_0$ the upper bound is $f(m_0)+|f'(m_0)|r_0+M_2 r_0^2/2$. There are 90 accepted cells.
3. For $v\ge3.14$ use $P_w\le2\sum w_j$ and the decreasing factor $e^{-v/H}H/v$.

This proves the upper bound with uniform slack, including all aliases. For the lower bound choose the largest steps $7/15$ and $7/18$. For each film put the following masses at $X=v/h$. The same $v$ on the two films implements the required thickness ratio exactly.

| $v$ | Probability |
|---:|---:|
| 0.917066 | 0.001293247 |
| 1.846855 | 0.029290915 |
| 2.969329 | 0.969415838 |

`primal` checks all twelve inequalities strictly at $15.301\times10^{-6}$. This law can be regarded as three ideal diffuse flight populations. It is an extremal test of the general representation, with no claim that the source crystal has these populations. A discretized linear optimization suggested the weights and masses. Only the displayed witnesses and the continuous inequalities enter the proof.

## 7. A constructive bound for a sinusoidally warped band

### 7.1 Conditional experiment and thermal factors

Adopt $m=1.66m_e$, $t=3$ meV, $\tau=0.55$ ps and chemical potential $E_F=50$ meV measured from the mean band bottom. These are scales used in [the SO proposal, discussion on p. 9 and Appendix A](https://arxiv.org/pdf/2602.11252#page=9). Use $T=85$ K and $2/3\le\beta\le1$. Here $L=2t\tau/\hbar$ is about 5.01. Take both specular fractions constant in $[0,0.10]$, independently, with all other conditions of §4. The choices $N=25,30$ put three cycles within the field window on both films. The normal field does not change $k_z$. Thus at fixed $k_z$ the in-plane dynamics of this separable band are exact within the classical relaxation law even with thermal averaging.

Write $x=N/L$, $v=ux$ and sample around $v=j\pi$ for $j=0,\ldots,6$ with the first reading at zero and $|v-j\pi|\le0.05$ radians. At the nominal settings
$$
 \Delta B_N=\frac{2\pi}{\mu x}=\frac{4\pi m t}{e\hbar N},
 \qquad B_j=j\Delta B_N/2. \tag{15}
$$
The endpoint is in $(64.86,64.88)$ T at 25 spacings and $(54.05,54.07)$ T at 30. Thus the underlying one-way phase has exactly the required inverse-period scaling, and the broadened signal below has alternating signs in preassigned neighborhoods throughout three phase cycles. This does not require evenly spaced extrema of a damped signal. The thicker film samples $5/6$ of each nominal field. The thin-film endpoint has $\mu B_* \simeq 3.78$, above the ceiling of 2.8 in §6.

Use the conventional first-harmonic Lifshitz–Kosevich temperature factor $X_T/\sinh X_T$, where $X_T=2\pi^2 k_BT m/(\hbar e B)$. This assumes a conventional single cyclotron mass. It follows by averaging a phase linear in energy with slope $2\pi/(\hbar\omega_c)$ against the negative Fermi derivative. Equivalently, with $y=\exp[(E-E_F)/(k_BT)]$, the integral is $\int_0^\infty y^{i X_T/\pi}(1+y)^{-2}dy=X_T/\sinh X_T$ by the beta integral and gamma reflection formula. All fields including detunings are below 66 T, giving $X_T>31$ and a factor below $2\times10^{-12}$ (use the limiting value zero at zero field). This is a thermal reduction factor, without a bound on arbitrary other sources of magnetoresistance.

For the in-plane response the velocity squared averaged at fixed $k_z$ is proportional to in-plane kinetic energy and the density of states is constant. Integrating that energy against the negative Fermi derivative from the band edge gives the weight
$$
 W(\psi)=k_BT\log\!\left[1+\exp((E_F+2t\cos\psi)/k_BT)\right],\qquad \psi=k_zc .
$$
At fixed $|\sin\psi|$, pair the states with opposite cosines. The paired mean lies between $E_F$ and $E_F(1+\epsilon)$ where
$$
 \epsilon=\frac{k_BT}{E_F}\exp[-(E_F-2t)/k_BT]<0.0004.
$$
This follows by splitting off the linear term and using $\log(1+s)\le s$. After normalization the paired density relative to uniform differs from one by at most $\epsilon$. This treatment avoids imposing $k_BT\ll t$. It relies on flat $t,m,\tau$ over the occupied energy range and on specularity independent of energy and vertical phase.

### 7.2 A positive integral in place of stationary phase

The one-way return for uniform phase, with its factor $c_1/x$ stripped off, is
$$
 H(w)=\frac2\pi\int_0^{\pi/2}\cos\theta\,e^{-w\sec\theta}\,d\theta,\qquad w=x-iv .
$$
Here $\cos\theta$ parametrizes $|v_z|/v_m$ and the integration angle is unrelated to the tilt used earlier. Substitute $y=\sec\theta-1$. The transformed density in the integral is
$\sqrt 2\,y^{-1/2}(1+y)^{-2}(1+y/2)^{-1/2}/\pi$.
Let $G$ be the sum of independent unit-rate gamma variables of shapes $2$ and $1/2$, with the latter divided by two. Its Laplace transform supplies the two parenthesized factors and $\mathbb E G=9/4$. Absolute convergence for $\Re w>0$ and the gamma integral give the identity
$$
 H(x-iv)= e^{-x+iv} Q(x,v),\qquad
 Q(x,v)=\sqrt{2/\pi}\,\mathbb E (x+G-iv)^{-1/2}. \tag{16}
$$
Use the principal root. For $v\ge0$ each integrand of $Q$ is in the sector $[0,\pi/4]$, so $0\le\Im Q\le\Re Q$. Also
$$
 |Q|\le\sqrt{2/(\pi x)},\qquad
 \Re Q\ge \frac1{\sqrt{\pi(x+9/4+v)}}.
$$
For the lower bound use the sector cosine, $|x+G-iv|\le x+G+v$ and Jensen's inequality. All bounds hold down to finite fields.

Put $\delta=v-j\pi$, $b_x=e^{-x}/x$. In the path expansion underlying (10) the first coefficient is $c_1=(1-p_1)(1-p_2)\ge0.81$ and $\sum_{n\ge2}c_n\le1-c_1$. The paired thermal error in the first term is at most $c_1\epsilon b_x$ since $\cos\theta\le1$. For all later terms the entire normalized thermal average is bounded by its maximum at unit vertical speed. It follows that
$$
 (-1)^j R=b_x(c_1 e^{i\delta}Q+E_j),\qquad
 |E_j|\le c_1\epsilon+(1-c_1)e^{-x}. \tag{17}
$$
Since $|e^{i\delta}-1|\le0.05$, the signed real return is at least
$$
 b_x\left[0.81\left(\frac1{\sqrt{\pi(x+9/4+6\pi+0.05)}}-
 0.05\sqrt{\frac2{\pi x}}-\epsilon\right)-0.19 e^{-x}\right]. \tag{18}
$$
The bracket multiplying 0.81 is positive. Dividing (18) by $1+[(6\pi+0.05)/x]^2$ gives more than $6\times10^{-6}$ for 25 spacings and $2\times10^{-6}$ for 30. This proves those error margins for (12), because each signed swing adds two positive excursions. For detuned fields the correct multiplication is by the actual $z^2$ and the corresponding cost is $2+u_j^2+u_{j+1}^2$. No precision of that order is asserted for existing pulses.

### 7.3 Longitudinal resistance after full Hall inversion

One can also prove a lower bound in the longitudinal channel itself. Put
$$
 V=1+u^2,\qquad P_z=(1+iu)^2/V,\quad
 C=\mathcal L_\beta(1+iu-aP_z),\qquad
 D=C+\mathcal L_\beta(P_z R).
$$
By (8)–(10), $C/V$ and $D/V$ are the background and total normalized conductivities. Taking the real part of the exact difference of reciprocals gives
$$
 \frac{\rho_{xx}-\rho_{xx,{\rm bg}}}{\rho_0}=-\Re(A_z R),\qquad
 A_z=\frac{V P_z\,\mathcal L_\beta(\overline C\,\overline D)}{|C|^2|D|^2}. \tag{19}
$$
This uses $\Re[\mathcal L_\beta(w)y]=\Re[w\mathcal L_\beta(y)]$. In particular the coefficient depends on the actual return.

For $Q=Q_r+iQ_i$, the integrand in (16) has argument at most $\tfrac12\arctan(v/x)$, giving $0\le Q_i\le l Q_r$ where $l=u/(1+\sqrt{1+u^2})$. Also $a\le2(1+\epsilon)/(\pi x)$ by $\sum c_n\le1$, the paired weight bound and the uniform mean $2/\pi$ of $|\sin\psi|$.

`inversion` proves the following uniform enclosure for $A'=A_z e^{i\delta}$. Put $\kappa_2=0.40$ and $\kappa_j=0.50$ otherwise. Then
$$
 |A_z|<3,\qquad \Re A'>\kappa_j,\qquad \Re A'-l\Im A'>\kappa_j. \tag{20}
$$
For each nonzero setting the verifier covers $u$ by four equal subintervals up to grid rounding, then bisects $0\le a\le2.0008/(\pi x)$ and $2/3\le\beta\le1$. It checks zero field separately. Both Cartesian coordinates of $D-C$ are allowed independently in $[-0.0014,0.0014]$ since $|R|\le b_x<0.0014$. It checks positive denominators, uses $\cos\delta\in[1-0.05^2/2,1]$, $|\sin\delta|\le0.05$, and tests the two edges of the sector. The minus sign in the second projection is essential since $\Re(A' Q)=Q_r\Re A'-Q_i\Im A'$. The result is at least $\kappa_j Q_r$ by linearity in $Q_i/Q_r$.

Combining (17)–(20) gives at every allowed reading
$$
 (-1)^{j+1}\frac{\rho_{xx}-\rho_{xx,{\rm bg}}}{\rho_0}
 \ge b_x\left[\frac{0.81\kappa_j}{\sqrt{\pi(x+9/4+j\pi+0.05)}}-
 3(\epsilon+0.19e^{-x})\right]>15\times10^{-6}. \tag{21}
$$
The bound concerns a residual against the specified physical background. The total unprocessed trace may have a much larger smooth slope. In particular, observing (21) directly requires a background uncertainty below the stated scale. The transformed test in (12) avoids fitting $a$ when the other calibrations are known.

## 8. Use, limitations and verification

**Comparison with earlier work.** The [cuprate proposal](https://arxiv.org/abs/2602.11252) develops field-angle frequencies and the high-field amplitude, uses diffuse faces and gives optimistic signal estimates. The [bulk Yamaji work](https://doi.org/10.1038/s41567-025-03032-2) supplies independent numbers for a specific high-temperature material. [Other pseudogap models](https://arxiv.org/abs/2510.13943) have different orbital structure. [WP2 staircase experiments](https://www.nature.com/articles/s41467-021-25037-0) establish the thickness test in another material. [Beyond-semiclassical theory](https://arxiv.org/abs/2509.14315) is a reason to specify the transport regime. The classical size effect, boundary condition, temperature factor, and inverse-period scaling are prior ingredients.

The proposed contributions are the numerical incompatibility bounds (5)–(6) on the source data, the conversion of an absolute tilted-field reading to a mass-independent bound on the vertical mean free path with controlled angular error, the all-path minimax certificate (13) and the finite-field lower bound (21). The literature checks were targeted. No claim of exhaustive priority or peer review is made.

**How to use the thresholds.** Measure normal-state longitudinal and Hall resistances for two matched thicknesses and a thick reference. Check density, $T_c<T<T^*$, field independence of the assumed parameters, and the mobility and Hall conversion before selecting the field grid. Convert resistances to conductivities before forming (12). Acquire intermediate fields as well. Inspect whether the inverse periods scale with thickness at fixed orientation and whether the Hall and longitudinal response are jointly consistent with (10). Check repeat pulses, field reversal, heating, density gradients, contact mixing, actual active thickness and surface changes. Calibrate a noise budget for the complete transformation. A nonzero alternating statistic lacks specificity in the presence of unconstrained backgrounds.

What matters experimentally is simultaneous access to adequate $L$, $\mu B$, diffuse scattering, thickness control and precision. The example in §7 uses a hopping–lifetime product much larger than the Hg1201 calibration allows. It gives targets for an experiment, without demonstrating that this band, lifetime, mobility, roughness and thickness coexist at any one doping. Conversely, the obstruction in §5 cannot exclude other cuprates, sparse fast carriers, other band structures, quantum size effects, or a breakdown of the tilted-field inference. The continuum transport description itself may fail in a few-layer film. The spacing count $d/c$ uses the active separation of the two scattering surfaces. Surface termination may shift that separation.

**Numerical proof boundary.** `verify_all.py` uses Python integers, rational numbers and closed intervals on a $10^{-44}$ grid with outward endpoint rounding. Square roots use integer square roots. It encloses $\pi$ by the alternating series in Machin's identity, trigonometric functions by Taylor expansion after division by four followed by two doublings, and exponentials by Taylor expansion after division by 64 followed by powering. Reduced arguments have modulus at most one and the omitted terms are bounded by $1/40!$ for sine and cosine and $3/40!$ for the exponential. The constants use SI definitions and a widened electron-mass interval $[9.10938370,9.10938373]10^{-31}$ kg around the [CODATA value](https://pml.nist.gov/cgi-bin/cuu/Value?me=). They are evaluated in scaled units.

The verifier checks analytical inequalities at the places requiring arithmetic, including the continuum covers, all data residuals of the witness, finite-series tails, conversions, both minimax witnesses, thermal factors and tensor projection. It checks eight mutations by requiring rejection at designated inequalities. A negative control that violates a sufficient certificate need not make the physical effect impossible. Continuous identities, classical transport assumptions, the gamma and beta integrals, data provenance and experimental applicability require human review. The verifier uses no network, data files, optimization or numerical libraries. Reproduction instructions and status are in `README.md`.
