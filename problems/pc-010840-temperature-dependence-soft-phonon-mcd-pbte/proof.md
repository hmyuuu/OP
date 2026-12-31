# Spectral tests of the 9 T soft-mode dichroism in PbTe

**PC-10840 · Partial Result**

## What the data can distinguish

The question is why the area contrast of the circular TO peaks changes with temperature. A large change in peak height could come from the lifetime alone. Even the area of a finite part of a line can change when weight moves across its endpoints. The following results use two observables from the same experiment, the reported contrast and the frequency-resolved conductivities. They give different tests.

* For a single optically active response with arbitrary scalar dressing and a constant gyroscopic term, I derive a sharp full-area bound and a local bound using just two weighted integrals on a finite interval. The latter allows unlimited unseen spectral weight and needs no extrapolation to zero frequency.
* A reciprocal kinetic coupling to a cyclotron band gives a simple approximate fit to the ten contrasts through its **local approximation (10)**. I derive a minimum change in carrier density for a density-only version of (10). I then evaluate the **exact response (9)**. With an area rule local to the line it reproduces the contrasts about as well as (10). With the full positive-frequency area it does not.
* **The drawn-curve tests used here do not exclude the exact model (9).** On one slice of parameters, $ar$ and $\gamma(T)$ are fixed by (10)–(11) and only the mixing $a$ varies. On that slice no $a$ fits both the contrasts and the drawn 25 K off-line conductivity. This incompatibility holds **only on that slice**. When $a$, $ar$ and $\gamma(T)$ are adjusted jointly, exact (9) fits both. Two realizations supplied by the reviewer give RMS errors 0.012076 and 0.013177 over the ten contrasts. Their 25 K off-line ratios are within a factor 2.1 of the drawn ratios, and the off-line levels differ from the drawn curves by at most 0.76 pt. I certify these numbers in exact interval arithmetic. The joint fits still need an area rule local to the line, and (10) at the same parameters does not reproduce them.
* I also prove a sign constraint on the exact total conductivity (9) on the low-frequency side of the 250 K line. The plotted curves have the opposite sign there. The difference is 0.835 pt in the figure, below the 1.5 pt stroke width, and the source gives no uncertainty. The paper's own vertex picture with equal widths predicts the same sign as (9). So this test does not discriminate the carrier model. It is a tension with the plotted curves.

These are conditional exclusions and a set of tests that a carrier fit must pass. No unique microscopic origin is inferred. Sections 2 and 3 allow no helicity-dependent optical vertex. Sections 4 to 6 put one back through the induced carrier current.

## 1. Inputs, conventions and extraction

Write $\nu$ for ordinary frequency in THz, $s=+1$ for R and $s=-1$ for L, with time dependence $\exp(-2\pi i\nu t)$. $P_s=\operatorname{Re}\sigma_s$ is in kS/cm. The paper plots L at negative abscissas. Reflect these to positive frequency. Define

$$
D=\frac{S_R-S_L}{S_R+S_L},\qquad S_s=\text{area attributed to the phonon in channel }s .
$$

The source is [the PRL article](https://doi.org/10.1103/PhysRevLett.128.075901), specifically [the public v2 PDF](https://arxiv.org/pdf/2107.07616v2), pp. 2–4, Figs. 2(d), 3(a–c) and Eqs. (4)–(6). The [accepted manuscript](https://www.osti.gov/pages/servlets/purl/1874190) has the same plotted line paths. Its page 4 contains the six 9 T paths of Fig. 3(a) with identical vertices and transforms. The film is about 1.6 μm thick on (111) BaF₂. The points at 9 T use the area convention. The paper states only: "We used the area under the phonon peak for σR,L." The frequency $f$ below is the zero-field fitted TO frequency. The splitting plot is at **50 K**, a temperature absent from the contrast plot. The v2 PDF and the accepted manuscript contain no Supplemental Material. The publisher's supplement page returned HTTP 401 to my request, so I did not read it.

### Reconstructing the numerical input

The v2 PDF used here has SHA-256 `40c7f1255aaa60c6b64c05aa4fea50180873ea89ebbd02658c56c2530e558278`. The embedded numbers are coordinates of the published artwork. No time traces or unpublished measurements enter the calculation.

To audit them independently, trace pages 2 and 3 with `mutool draw -F trace`, numbering `stroke_path` elements from zero separately on each page. Apply their affine transforms in points from the upper left. The following calibrations are specified to the precision used, including rounding of tick spacings.

* `MARKS` contains the midpoint of each vertical bar in Fig. 3(b), strokes 49–58, and its counterpart in the upper half of Fig. 2(d), strokes 133, 134, 136–143. Stroke 135 is at 50 K. Map the two $x$ coordinates to $250(x_3-349.234)/73.8103$ and $75+175(x_2-381.6058)/54.2901$ kelvin. Each pair matches the listed integer temperature to within 0.002 K in plot coordinates. Convert $D=(336.174-y_3)/307.338$ and $f=0.5+(252.7458-y_2)/105.59075$. The plotted half-bars are about 0.010 and 0.001 THz respectively. No coverage probability or independence is assigned.
* `LINES` uses Fig. 3(a) strokes 31, 33, 35 for R and 12, 14, 16 for L, ordered by increasing temperature. Each list stores the starting ordinate $y_0$ and integer offsets $(u,v)$ in thousandths of a point from the initial vertex, outward and upward. The first abscissas are 465.5361 and 440.6719. The 0.5 THz ticks are 467.0028 and 439.2052. Thus $\nu=0.5+0.3(u/1000-1.4667)/37.5485$ and $P=(201.34761-y_0+v/1000)/16.03614$. Keep vertices through the first past 1.24 THz. Use the straight drawn segments, including the small negative portion of L at 25 K. There is no clipping of negative ordinates, baseline fit or frequency extrapolation.
* In Fig. 3(c) the two bar centers at 9 T have $x=509.4242$ and $y=330.4424,305.8738$ (strokes 101 and 105). A 0.04 THz span is 61.8548 points. Thus the plotted R frequency is lower by about 0.01589 THz. I test a gyroscopic coefficient up to 0.020 THz, a round scale above this reference. A coefficient bound at other temperatures is an assumption. With general dressing even the relation between coefficient and frequency splitting needs a model.
* `WIDTHS` uses the error bars of $\Gamma_{\rm TO}$ in the lower half of Fig. 2(d), page 2 strokes 194–202. Each stroke starts at the lower end of a bar and rises by the listed length. Map $x$ to $10+240(x-355.5361)/82.475$ kelvin, from the ticks at 10 and 250 K. The 75 and 150 K ticks agree. Each bar matches its integer temperature to within 0.002 K. Convert the bar midpoint $y$ to $\Gamma_{\rm TO}=(313.674-y)/214.223$ THz, from the ticks at 0, 0.1 and 0.2 THz. The panel has no 225 K point. I use the mean of the 200 and 250 K values. The paper obtains these widths from Fano fits at 0 T.
* `ZERO_FIELD_250` stores the dashed 0 T paths at 250 K, strokes 34 (R panel) and 15 (L panel), in the `LINES` format. All six 9 T paths have a 1.5 pt stroke. The dashed paths have a 1 pt stroke.

For a segment clipped to $[l,h]$ with interpolated endpoints $A,B$, its integrals against $1,\nu$ are $(h-l)(A+B)/2$ and $(h-l)((2l+h)A+(l+2h)B)/6$ by direct integration. For illustration, integrating each whole displayed trace on the common subinterval $[0.50,1.24]$ gives the following results.

| K | R area | L area | Window contrast | Fig. 3(b) |
|---:|---:|---:|---:|---:|
|25|0.452214|0.258186|0.273125|0.276875|
|125|0.435560|0.354231|0.102975|0.118703|
|250|0.249701|0.240971|0.017791|0.054811|

The area units are THz kS/cm. The difference at 250 K exceeds 0.036. The paper's description of peak area does not specify enough about the limits, background or fitted continuation to equate the two columns. At 25 K the graph already starts well up the low-frequency flank. All comparisons below distinguish the two procedures.

## 2. Sharp bound on all positive-frequency weight

### Assumptions

Fix temperature and magnetic field. Let the helicity-even part of the bright mode be described by a normalized Cauchy transform

$$
m_0(z)=\int_{\mathbb R}\frac{d\mu_0(x)}{z-x},\qquad
m_s(z)=\frac{m_0(z)}{1-sg m_0(z)},\qquad
\sigma_s(z)=iF m_s(z).
\tag{1}
$$

Here $F>0$ is the same for both helicities, $g$ is real in THz, and $\mu_0$ is an even probability measure. It can change freely with temperature and field, including a common diamagnetic shift. Equation (1) adds a constant in the inverse velocity response. For example $m_0=1/(z-f^2/z+i\Gamma)$ gives the damped oscillator with a velocity force orthogonal to the velocity. With $\Gamma=0$ the positive roots satisfy $\nu_R-\nu_L=g$. The coefficient $g$ here is distinct from a dimensionless magnetic $g$ factor. The restriction to (1) matters. A field-odd self-energy with memory, an independently driven second mode or a change of optical vertex need not satisfy it.

For clarity, each $m_s$ is also a Cauchy transform of a probability measure $\mu_s$. One proof uses the self-adjoint spectral theorem and bounded self-adjoint perturbation theorem. On $L^2(\mu_0)$ let $X$ multiply by $x$, $e=1$ and $X_s=X+sg|e\rangle\langle e|$. Take the matrix element at $e$ of the resolvent equation $(z-X_s)^{-1}=(z-X)^{-1}+(z-X)^{-1}sg|e\rangle\langle e|(z-X_s)^{-1}$. It gives (1), and the spectral measure at the unit vector $e$ has mass one. This is the standard rank-one resolvent formula, as in [rank-one perturbation theory](https://arxiv.org/abs/0810.2750). Reflection $x\mapsto-x$ takes $X_s$ to $-X_{-s}$ and fixes $e$. Hence the measures reflect into each other. The boundary absorption measure is $\pi F\,d\mu_s$ since $-\operatorname{Im}(z-x)^{-1}$ at $z=t+i\eta$ is $\eta/((t-x)^2+\eta^2)$, a kernel of mass $\pi$ converging weakly to $\pi\delta_x$.

### Theorem 1

Assume $f_H^{-2}=\int x^{-2}\,d\mu_0(x)<\infty$. Let $D_\infty$ use all the positive-frequency area of (1). Then

$$
\operatorname{sign}D_\infty=\operatorname{sign} g,\qquad
|D_\infty|\le\frac{|g|}{\sqrt{4 f_H^2+g^2}} .
\tag{2}
$$

For nonzero $g$ equality is attained precisely by equal masses at $\pm f_H$ before the gyroscopic perturbation.

**Proof.** For $u>0$, put $J(u)=\int (x^2+u^2)^{-1}d\mu_0$. Then $m_0(iu)=-iuJ(u)$ and

$$
\operatorname{Re}m_+(iu)=-\frac{g u^2 J(u)^2}{1+g^2 u^2 J(u)^2}.
$$

Since $J\le f_H^{-2}$, $m_s(iu)=O(u)$ at zero. In particular there is no atom at zero, by taking the limit of $-u\operatorname{Im}m_s(iu)$. Reflection makes the denominator of the normalized contrast one and $D_\infty=\int\operatorname{sign}(x)d\mu_+(x)$. Integrate the real part of the resolvent along the imaginary axis, using $\int_0^\infty |x|/(x^2+u^2)\,du=\pi/2$ for $x\ne0$. This justifies interchange by absolute integrability and gives

$$
D_\infty=\frac{2g}{\pi}\int_0^\infty
\frac{u^2 J(u)^2}{1+g^2u^2J(u)^2}\,du .
$$

The integrand increases in $J$. Jensen's inequality for the strictly concave function $q\mapsto q/(1+u^2q)$ with $q=x^{-2}$ gives $J\le (f_H^2+u^2)^{-1}$. The remaining integral is
$\int_0^\infty [(u-f_H^2/u)^2+4f_H^2+g^2]^{-1}\,du$. Average it with its transform under $u\mapsto f_H^2/u$, then substitute $v=u-f_H^2/u$. This gives half the integral of $(v^2+4f_H^2+g^2)^{-1}$ over the real line. Strict concavity gives the equality condition. This proves (2).

At $|g|\le0.020$ and $f_H\ge0.40$ THz, (2) gives $|D_\infty|<0.025$. Every contrast marker exceeds 0.043 even after subtracting 0.011. A fitted resonance above 0.50 THz alone does **not** prove the static bound on $f_H$. A small amount of low-frequency weight could matter. Also $D_\infty$ need not equal a peak contrast. The next result dispenses with both identifications.

## 3. A test using only a finite interval

### Theorem 2

Let $I=[a,b]$ with $0<a<b$, $L=b-a$, and set $w_\uparrow(x)=x-a$ and $w_\downarrow(x)=b-x$ on $I$, both zero elsewhere. Let $P_s$ be the absorption from (1) plus any common nonnegative background. Assume locally integrable densities in a neighborhood of $I$. No inverse moment condition is needed. Put $I_s=\int_I P_s$ and let $U,V$ be integrals of $P_R-P_L$ against the rising and falling weights respectively. For any $h>0$ define

$$
q(x)=1-2a/h+ax/h^2,\qquad B_s=\int_I q(x)P_s(x)\,dx.
$$

If $|g|\le G$ then

$$
\begin{aligned}
g\ge0 &\ \Longrightarrow\ U\le 2G M_+,\quad M_+=\max(I_R+B_L,I_L+B_R),\\
g\le0 &\ \Longrightarrow\ V\le 2G M_-,\quad M_-=\max(I_R,I_L).
\end{aligned}
\tag{3}
$$

A weaker version with $M_+=M_-=I_R+I_L$ holds for positive mixtures of sectors with the same sign of $g$, each with $|g|\le G$. This version even allows translation of each pair of spectra by the same amount in both channels, hence convolution with a common, nonnegative resolution kernel.

**Proof.** Equation (1) implies $m_+-m_-=2g m_+m_-$. For any smooth compactly supported real $w$ it follows that

$$
\int w\,d(\mu_+-\mu_-)=2g\iint
\frac{w(x)-w(y)}{x-y}\,d\mu_+(x)d\mu_-(y),
\tag{4}
$$

where the diagonal uses $w'(x)$. Indeed for $w(x)=(z-x)^{-1}$ the divided difference is the product of the two resolvents. Take negative imaginary parts at $z=t+i\eta$, multiply by $w(t)/\pi$ and integrate in $t$. For fixed $\eta>0$ everything is bounded on the integration support. This proves (4) for the Poisson smoothing of $w$. Both the smoothing and its derivative converge uniformly to $w,w'$ since each kernel has mass one and its mass outside any fixed neighborhood of zero tends to zero. The divided differences converge uniformly by the mean value estimate.

For the rising ramp use smooth approximations supported inside $I$ with upper derivative bound one. For example begin at $a+\delta$, rise with slope one to $b-2\delta$, descend linearly to zero at $b-\delta$ and smooth with a positive unit-mass kernel supported within $\delta/2$. Positive divided differences are at most one. A positive divided difference requires both arguments in $I$, or one in $I$ and the other to its left. Put $r=\mu_+(I)$ and $l=\mu_-(I)$. The product mass of these possibilities is at most

$$
rl+r\mu_-((-\infty,a))+l\mu_+((-\infty,a)).
$$

By bounding each outside probability by one minus the respective inside probability this is at most $r+l-rl$. The falling ramp follows by reflection of the interval and use of the negative divided differences, with the outside masses now on the right. Thus the weaker version follows from (4) after multiplying by $\pi F$. Take the limit on the left of (4) by bounded convergence. This procedure only bounds the right side from above and does not integrate a singular kernel across a discontinuity in the limit. Addition of sectors preserves the weaker bound, since it is linear and the required ramp is common. Translation preserves (4).

For the stronger bounds take $g\ne0$. There is no atom at zero even without the moment bound, since $m_0(iu)$ is purely imaginary and $|m_s(iu)|\le1/|g|$. Write $p_R,p_L$ for the total positive masses of the two probability measures. Reflection gives $p_R+p_L=1$. Write $e_R=p_R-r,\ e_L=p_L-l$, so $r+l+e_R+e_L=1$.

For the falling ramp the relevant product mass is at most $rl+r e_L+l e_R\le\max(r,l)$. For the rising ramp, the positive frequencies below the band cost at most $r e_L+l e_R$ in addition to $rl$ inside. Negative frequencies also contribute. For $x\in I$ and $y<0$, the smoothed rising weight is at most $x-a$, so its divided difference is at most

$$
(x-a)/x\le q(x),\qquad q(x)-(x-a)/x=a(x-h)^2/(xh^2).
$$

Let $\beta_R,\beta_L$ integrate $q$ on $I$ against the corresponding normalized measures. The extra terms are at most $\beta_R p_R+\beta_L p_L$, since the negative mass of L equals the positive mass of R and conversely. Thus the upper bound for the integrated divided difference is

$$
rl+\beta_R r+\beta_L l+(l+\beta_R)e_R+(r+\beta_L)e_L
\ \le\ \max(l+\beta_R,r+\beta_L).
$$

Indeed multiplication of the maximum by $r+l$ covers even $2rl+\beta_R r+\beta_L l$. Rescale by $\pi F$. Adding the common nonnegative background leaves $U,V$ unchanged and only increases the budgets because $q\ge0$ on $I$. This proves (3), including the trivial case $g=0$.

### Quantitative test on the plotted traces

Use hats for functionals of the plotted polylines. If a model differs by at most $\epsilon$ in each channel uniformly on $I$, then $|\widehat U-U|,|\widehat V-V|\le \epsilon L^2$. The budgets can increase over the observed budgets by at most $\epsilon L k_\pm$, with $k_+=1+q((a+b)/2)$ and $k_-=1$, or both 2 in the weaker version. This uses linearity of $q$ and nonnegativity of the weights. Thus with $\widehat W_+=\widehat U,\widehat W_-=\widehat V$ the necessary error for each sign is

$$
\epsilon\ \ge\ E_\pm=
\frac{\widehat W_\pm-2G\widehat M_\pm}{L^2+2G L k_\pm}.
\tag{5}
$$

With unknown sign take the smaller. Here are the results for $h=0.80$ THz and $G=0.020$ THz. Windows were selected after inspecting the data. The numbers below are rounded for display.

| K | Band (THz) | Version | $\widehat U$ | $\widehat V$ | $E_+$ | $E_-$ |
|---:|:---|:---|---:|---:|---:|---:|
|25|0.60–0.90|single|0.006236|0.007104|0.040771|0.050197|
|25|0.60–0.90|mixture|0.006236|0.007104|0.035488|0.043109|
|25|0.49–1.24|single|0.033248|0.117321|0.018770|0.164719|
|125|0.49–1.24|single|0.028154|0.032973|0.009244|0.026147|

The first band tests the high-frequency flank. It forces an error above 0.0407 kS/cm for a single sector and above 0.0354 for the common-sign mixture. Even the small negative L ordinates in the figure are allowed for by (5). The wider band includes the peak. These numbers are lower bounds on discrepancy from the **drawn curves**. They are not statistical rejections. A helicity-odd background, a change of optical charge, or nonlinear processing of a windowed transmission can all evade the model. The field-dependent coupling in Eq. (4) of the PRL is outside (1) when it affects the weights.

The same size caveat as in Section 6 applies here. In Fig. 3(a) one kS/cm is 16.03614 pt. The single-sector bound 0.04077 kS/cm is 0.654 pt, less than the 1.5 pt stroke width of the 9 T paths. The source gives no uncertainty for these paths. Inside this band the drawn 25 K L path falls to $-0.026933$ kS/cm at 0.7568 THz, which no passive response can produce. So the flank bound is a discrepancy from the drawn coordinates of the same order as a demonstrated error of the drawn curves. It is not a demonstrated discrepancy from the measured conductivity.

## 4. Two ways to reproduce a large part of the temperature trend

First use the paper's effective amplitudes as an on-shell parametrization, absorbing the 9 T field into $u=h_{\rm eff}H/Z^*$. If all other area factors are common and $u$ is real,

$$
D_{\rm amp}=\frac{2u}{1+u^2},\qquad
u=\frac{D_{\rm amp}}{1+\sqrt{1-D_{\rm amp}^2}}\quad (|u|\le1).
\tag{6}
$$

**Conditional size of the vertex change.** Allow an additional intrinsic area contrast $D_0$ from (1), multiplying its two areas by $(1\pm u)^2$ as a phenomenological rule for the positive-frequency weights. Write $C_u=2u/(1+u^2)$. Then $D=(D_0+C_u)/(1+D_0 C_u)$ by expansion. If the areas in the question exhaust that sector, $|g|\le0.020$ and $f_H\ge0.40$ THz, Theorem 1 gives $|D_0|<0.025$. Even allowing each marker to move by 0.011 gives

$$
u_{25}>0.123,\qquad 0<u_{250}<0.0455,\qquad u_{25}/u_{250}>2.70
$$

on the small-amplitude branch. Indeed $(D-D_0)/(1-DD_0)$ increases in $D$ and decreases in $D_0$. Use the smallest allowed cold contrast with $D_0=0.025$ and the largest allowed hot contrast with $D_0=-0.025$. Compare the resulting values with (6) at 0.123 and 0.0455 respectively. The smallest hot contrast is still above 0.025. This constrains the ratio of induced to ordinary amplitude, with no separation of their individual temperature dependences. It does not require treating a real helicity-dependent constant as a frequency-independent microscopic coupling.

Simply inverting this at every temperature cannot identify the cause. A one-parameter hypothesis takes the field-induced ratio proportional to the static susceptibility of a single pole of fixed strength, $u=C/f^2$. This is a softening proxy. It does not derive a magnetic vertex from a quartic force constant. The choice $C=0.035085$ THz² gives root mean square error 0.014251 or less. **Every** $C$ on the branch $0\le C/f^2\le1$ at all points incurs a maximum error above 0.026. Indeed (6) increases on this branch. At $C=0.0353$, the prediction undershoots the 25 K marker and overshoots the 250 K marker, both by more than 0.026. Moving $C$ either way preserves one of the two errors.

### A microscopic candidate with a dynamical optical vertex

For context see [the PbTe cyclotron study, v2](https://arxiv.org/pdf/2612.19807v2), especially Supplement S2–S4, Eqs. (S10)–(S21), and S6D. It studies a **different film** at 1.6 K up to 7 T, includes time-window effects, and relates charge dressing and self-energy for a uniform force. It reports limitations of such a description for asymmetry. The following calculation specializes that type of reciprocal coupling to kinetic mixing, extends the test to an elliptically polarized cyclotron band and compares with the 9 T temperature series. The temperature law below is a hypothesis for the older data.

Use mass-normalized coordinates for the TO motion and one effective carrier response. With $\nu>0$ define

$$
D_p=\nu-f_b^2/\nu+i\kappa,\qquad z=\nu+i\gamma,\qquad
C_s=\frac{1+s d}{2(z-c)}+\frac{1-s d}{2(z+c)}
=\frac{z+s d c}{z^2-c^2}.
\tag{7}
$$

Here $f_b$ is a bare phonon frequency with any common shift absorbed into it, $\kappa,\gamma\ge0$ are damping parameters, $c>0$ is the cyclotron frequency, and $0<d\le1$ assigns the larger positive-frequency cyclotron residue to R. This assignment is an explicit hypothesis about the sign of the carriers and the experimental convention. For a circular orbit $d=1$. The two terms at $d<1$ represent co- and counter-rotating projections of a single band, with its negative-frequency partner included for reality.

For one circular channel let $u,v$ denote the phonon and projected carrier amplitudes in the velocity response, scaled to unit electric drive. Take

$$
D_p u+a\nu v=1,\qquad v=C_s(r-a\nu u),\qquad
\sigma_s=iF(u+r v).
\tag{8}
$$

Here $0<a<1$ is the kinetic mixing and $r>0$ is the carrier to phonon ratio of mass-normalized optical charges. We choose the relative sign so $ar>0$. These equations follow by dividing the inertial displacement equations by $-\nu$ with a common rescaling of the drive. The mass matrix has unit diagonals and symmetric off-diagonal $a$, as from the cross term $a\dot Q\dot X$ in the kinetic energy. A circular magnetic force shifts the carrier inverse velocity response by $\mp c$. More explicitly one may introduce two carrier amplitudes with denominators $z\mp c$ and projection vector $w=(\sqrt{(1+sd)/2},\sqrt{(1-sd)/2})$. Drive and couple them along $w$, with $v$ their projection, to obtain (8). The resulting mass matrix has eigenvalues $1,1\pm a$. On the real frequency axis, writing the expanded system as $K y=b$ with real $b=(1,rw)$, one gets $\operatorname{Re}(i b^\dagger y)=y^\dagger(\operatorname{Im}K)y\ge0$, where the imaginary part is the Hermitian damping matrix. This checks passivity. In the upper half-plane $\operatorname{Im}K$ is positive definite from the mass matrix and the term $-f_b^2/\nu$, ensuring analyticity.

Solving (8) gives an exact total response

$$
\frac{\sigma_s}{iF}=r^2 C_s+\frac{(1-ar\nu C_s)^2}{D_p-a^2\nu^2 C_s}.
\tag{9}
$$

The same vertex appears in the drive and current. Its **square** carries a phase. The real part of that square controls the even part of a local resonance, while its imaginary part contributes a dispersive line shape.

### Explicit approximation for the area test

Subtract the first term of (9), freeze the vertex at $f$ and linearize the denominator as $2(\nu-f_s)+i\Gamma_s$ with a common slope and $\Gamma_s>0$. This neglects self-energy derivatives and the effect of channel shifts on the vertex. For numerator $A+iB$, the real part of $i(A+iB)/(2t+i\Gamma_s)$ is $(A\Gamma_s-2Bt)/(4t^2+\Gamma_s^2)$. Symmetric integration in detuning $t$ out to infinity gives $\pi A/2$. Hence the reduced prediction is

$$
x=f/c,\quad y=\gamma/c,\quad p=ar f/c,\quad H=[1-(x+iy)^2]^{-1},
\qquad S_s\propto\operatorname{Re}\!\left([1+p(x+iy+s d)H]^2\right).
\tag{10}
$$

Here and below the real part is taken **after** squaring. The symmetric integral is a definition in the local approximation, with no assertion of convergence of the odd piece on a half-line. The direct background, finite bandwidth and derivative effects can matter experimentally. For $x\ll1$ and weak dressing the leading contrast is $2pd/(1+y^2)$, so increasing scattering can outweigh the increase of $f$ with temperature.

For a reproducible comparison take $c=3.75$ THz and $d=0.72$ as illustrative scales, motivated by extrapolating the other film's light cyclotron mass and its approximate 0.86/0.14 projected weights. Its Supplement S2 B gives $m_c=(0.067\pm0.003)m_e$, which gives 3.76 THz at 9 T, and Sec. S3 gives $f_+=0.859$, $f_-=0.141$. Choose

$$
ar d/c=0.35\ {\rm THz}^{-1},\qquad
\gamma/c=(T+30\ {\rm K})/(90\ {\rm K}).
\tag{11}
$$

These three adjustable numbers were selected by an exploratory search on these same ten points. In particular, a grid for the amplitude coefficient from 0.25 to 0.55 by 0.01, the scattering offset from 0 to 90 K by 5 K and its divisor from 60 to 130 K by 5 K gave (11) using maximum absolute error. The certificate evaluates this specific choice without assuming optimality. They are not measured scattering parameters. The product $ar=0.35c/d$ in THz units exceeds one, which is possible because $r$ need not be small. The separate $a,r$ are unconstrained by (10) at fixed product. In particular, the fit does not establish that the required Drude background or splitting is reasonable. The exact evaluation below shows that at these scales, with $ar$ and $\gamma(T)$ held at (11), the required carrier background is far above the drawn spectra. The last subsection of this section shows that this does not hold once $a$, $ar$ and $\gamma(T)$ are adjusted together.

| K | $f$ (THz) | Fig. 3(b) | $C/f^2$ in (6) | (10)–(11) | $\Gamma_{\rm TO}$ (THz) | (9), chord rule |
|---:|---:|---:|---:|---:|---:|---:|
|12|0.502929|0.265928|0.272183|0.279426|0.039197|0.274599|
|25|0.527343|0.276875|0.248374|0.260338|0.046320|0.256262|
|75|0.634765|0.168246|0.172841|0.183845|0.081079|0.183137|
|100|0.683593|0.157653|0.149319|0.152013|0.094517|0.151918|
|125|0.747070|0.118703|0.125232|0.129552|0.111752|0.129903|
|150|0.781249|0.104614|0.114588|0.107762|0.129912|0.108375|
|175|0.820312|0.104838|0.103995|0.091599|0.150711|0.092361|
|200|0.859374|0.078060|0.094800|0.078969|0.186993|0.080049|
|225|0.898437|0.084923|0.086767|0.068949|0.211621|0.070005|
|250|0.932616|0.054811|0.080545|0.060567|0.236250|0.061557|

Root mean square errors, with equal weights and divisor 10, are 0.072629 for the best constant (the mean), 0.014250 for the susceptibility proxy and 0.011501 for (10)–(11). The last maximum error is about 0.01653646, larger than a plotted half-bar. These are descriptive in-sample errors for models with different numbers of parameters.

**This fit is a fit of the local approximation (10).** Equation (10) uses only the product $ar$, the ratio $\gamma/c$ and a vertex frozen at $f$. It fixes neither $a$, $r$, $f_b$ nor $\kappa$. It also assumes that the reported area is the symmetric Lorentzian area of the phonon pole. The next three subsections test what the exact response (9) does with stated values of these quantities. The last column of the table anticipates the first test.

### Does the exact response (9) give the same contrasts?

**Parameters.** Keep $c=3.75$ THz, $d=0.72$, $\gamma=c(T+30\ {\rm K})/(90\ {\rm K})$ and $ar=0.35c/d=175/96$ from (11). Take $a=1/5$, so $r=875/96\approx9.114583$. Take $f_b=f$, the 0 T frequency from Fig. 2(d). Take $\kappa=\Gamma_{\rm TO}$, the 0 T Fano width from Fig. 2(d), as tabulated above. For the damped oscillator $1/D_p$ the full width at half maximum of $\operatorname{Re}\sigma$ is exactly $\kappa$. The value $a=1/5$ is the best of $a=0.1,0.2,\dots,0.9$ under the chord rule below. It was selected on these same ten contrasts.

**Evaluation.** Multiply (9) by its denominators. With $z=\nu+i\gamma$ and $E=\nu^2-f_b^2+i\kappa\nu$,

$$
\frac{\sigma_s}{iF}=\frac{N_s}{Q_s},\qquad
Q_s=E(z^2-c^2)-a^2\nu^3(z+sdc),\qquad
N_s=\nu(z^2-c^2)+\big(r^2E-2ar\nu^2\big)(z+sdc).
\tag{9a}
$$

After multiplying numerator and denominator by $\nu$, this is the Schur-complement identity that the verifier expands as integer polynomials. $Q_s$ is a quartic in $\nu$ with leading coefficient $1-a^2$, and $N_s$ is a cubic. For every case below all four roots of $Q_s$ lie in the lower half-plane. Partial fractions $N_s/Q_s=\sum_k\rho_k/(\nu-\nu_k)$ give every integral of $P_s=-F\operatorname{Im}(N_s/Q_s)$ on a real interval in closed form with principal complex logarithms. Each $\nu-\nu_k$ keeps a constant nonzero imaginary part along the interval, so the branch is continuous. For the half-line, $\sum_k\rho_k=(1+r^2-2ar)/(1-a^2)$ is real. So the logarithm of the cutoff drops out of the imaginary part and $\int_0^\infty P_s\,d\nu=F\operatorname{Im}\sum_k\rho_k\operatorname{Log}(-\nu_k)$. The verifier does this in double precision. At 25 and 250 K it also compares $N_s/Q_s$ with (9) as written and the window integrals with 64-panel, 40-point Gauss–Legendre quadrature. Both agree to better than $10^{-10}$. These are numerical diagnostics, not certificates.

**Area rules.** Three rules act on the exact $P_s$:

* *Chord rule.* $S_s=\int_{f-2\kappa}^{f+2\kappa}P_s\,d\nu$ minus the area under the straight line that joins $P_s(f\pm2\kappa)$. Here $P_s$ is the exact total, including the carrier term. This mimics a peak area above a local linear baseline.
* *Exact-pole rule.* $S_s=\pi\operatorname{Re}\rho_s$ at the root of $Q_s$ nearest $f-i\kappa/2$. This is the symmetric Lorentzian area of the exact pole. Equation (10) is its limit with the vertex frozen at $f$ and the common slope 2.
* *Full rule.* $S_s=\int_0^\infty(P_s-\operatorname{Re}\,iFr^2C_s)\,d\nu$, all positive-frequency weight of (9) minus its first term.

| K | (10) | (9) chord | (9) exact pole | (9) full |
|---:|---:|---:|---:|---:|
|12|0.279426|0.274599|0.276531|0.073534|
|25|0.260338|0.256262|0.258338|0.067301|
|75|0.183845|0.183137|0.183899|0.042921|
|100|0.152013|0.151918|0.152251|0.032263|
|125|0.129552|0.129903|0.129896|0.026066|
|150|0.107762|0.108375|0.107999|0.019043|
|175|0.091599|0.092361|0.091735|0.014380|
|200|0.078969|0.080049|0.078985|0.011616|
|225|0.068949|0.070005|0.068844|0.009043|
|250|0.060567|0.061557|0.060340|0.006883|

The RMS errors against Fig. 3(b) are 0.011498 (chord, maximum 0.020612), 0.011527 (exact pole, maximum 0.018537) and 0.122034 (full, maximum 0.209574). With chord windows $f\pm\kappa$, $f\pm3\kappa$ and $f\pm5\kappa$ they are 0.011728, 0.011523 and 0.014693.

So the exact response reproduces the ten contrasts about as well as (10) when the area is local to the line. It fails by a factor of ten in RMS error when the area includes the broad interference with the carrier band. The paper does not say which area it used beyond "the area under the phonon peak". The agreement is therefore conditional on a local area rule.

**Theorem 4 hypotheses.** At 250 K this realization has $0<a=1/5<1$, $r=9.114583\ge1$, $0<d=0.72\le1$ with the larger cyclotron residue in R, $c=3.75\ge2.50$, $f_b=0.932616\ge0.89$, $\kappa=0.236250\ge0$ and $\gamma=11.666667\ge0$, all in THz where dimensional. The verifier checks these as exact rationals. All hypotheses hold, so (14) applies. As a consistency check, $P_R-P_L$ on a 0.001 THz grid on $[0.60,0.70]$ has minimum $0.316639F$, which is positive.

### The same exact realization and the plotted spectra

The chord rule removes a local linear baseline, so it is largely blind to how much carrier conductivity lies under the line. Figure 3(a) is not. At 25 K define the off-line ratio as the mean of $P_s$ on $[1.10,1.24]$ THz divided by the highest $P_s$ near the line. For the drawn curves, with the highest vertex, it is 0.013829 (R) and 0.004437 (L). For (9) the highest value is taken on a 401-point grid on $f\pm2\kappa$. The scan over $a$, at the fixed product $ar$ of (11), gives:

| $a$ | $r$ | RMSE, chord rule | 25 K ratio R | 25 K ratio L |
|---:|---:|---:|---:|---:|
|0.1|18.229167|0.011919|0.7743|0.6035|
|0.2|9.114583|0.011498|0.3512|0.3013|
|0.3|6.076389|0.012588|0.1772|0.1618|
|0.4|4.557292|0.016014|0.0995|0.0960|
|0.5|3.645833|0.021677|0.0597|0.0611|
|0.6|3.038194|0.028867|0.0370|0.0406|
|0.7|2.604167|0.036838|0.0233|0.0274|
|0.8|2.278646|0.044861|0.0147|0.0186|
|0.9|2.025463|0.052176|0.0093|0.0125|

The RMS error is at most 0.0126 only for $a\le0.3$. There the off-line ratio is at least 12 times the drawn value in R and 36 times in L. The R ratio comes within 10% of the drawn value only for $a\ge0.8$, where the RMS error is at least 0.0448. The cause is simple. The first term of (9), $r^2C_s$, has $r^2$ times the spectral weight of the bare phonon response $1/D_p$. In the scan a good contrast fit needs $a\le0.3$, hence $r\ge6.076$ and $r^2\ge36.9$. Figure 2(b) shows a similarly small off-line conductivity at 0 T.

**Consequence, restricted to this slice.** No value of $a$ in this scan reproduces both the ten contrasts and the off-line level of the drawn 25 K curves **while $ar=175/96$ and $\gamma=c(T+30\,{\rm K})/(90\,{\rm K})$ stay fixed at the values selected for (10)**. This is a statement about the one-parameter slice. It is not a statement about model (9). The next subsection shows that (9) with jointly adjusted $a$, $ar$ and $\gamma(T)$ fits both. This comparison assumes that Fig. 3(a) shows the total film conductivity with no subtracted background. It is conditional on $c$, $d$, $\gamma(T)$ and $ar$ from (11), $f_b=f$ and $\kappa=\Gamma_{\rm TO}$. It is a floating-point scan on a grid of $a$, not a proof for every $a$. On this slice the mismatch is large in the figure: at $a=0.2$ the predicted 25 K off-line level in R, scaled to the drawn R maximum of 6.6185 kS/cm, is 2.324 kS/cm against a drawn 0.0915 kS/cm. The difference is about 36 pt.

### Jointly adjusted realizations of (9)

The slice above varies only $a$. It holds $ar$ and $\gamma(T)$ at the values that the exploratory search chose for (10). The reviewer gave two realizations of exact (9) in which these quantities are adjusted together. Both use the same chord rule on $f\pm2\kappa$, $f_b=f$ and $\kappa=\Gamma_{\rm TO}$ as above.

| Set | $c$ (THz) | $d$ | $a$ | $ar$ (THz) | $r$ | $\gamma$ |
|:---|---:|---:|---:|---:|---:|:---|
| 1 | 4.63 | 0.93 | 0.784 | 1.72 | 2.193878 | $c(T+1.1\,{\rm K})/(89.3\,{\rm K})$ |
| 2 | 3.75 | 0.72 | 0.861 | 1.833 | 2.128920 | $cT/(93.8\,{\rm K})$ |

**Certificate.** For these two sets the verifier does not rely on floating point. It proceeds as follows.

1. It forms $N_s$ and $Q_s$ of (9a) with exact Gaussian-rational coefficients. All inputs are decimal rationals.
2. It takes floating-point approximations $z_j$ of the four roots of $Q_s$. It computes the exact error polynomial $e=Q_s-(1-a^2)\prod_j(\nu-z_j)$. On each circle $|\nu-z_i|=\rho$ with $\rho=10^{-13}$, it checks in rational arithmetic that $\sum_k|e_k|(|z_i|+\rho)^k<(1-a^2)\rho\prod_{j\ne i}(|z_i-z_j|-\rho)$. It also checks $|z_i-z_j|>2\rho$. By Rouché's theorem each disk then holds exactly one root, and the four roots are simple. Each disk lies below $\operatorname{Im}\nu=-2\rho$.
3. It encloses each residue $N_s/Q_s'$ in a disk. It bounds $N_s$ and $Q_s'$ on the root disk with their exact Taylor coefficients at $z_i$.
4. It encloses each integral $\int_l^h P_s$ through $-\operatorname{Im}\sum_k\rho_k[\operatorname{Log}(h-\nu_k)-\operatorname{Log}(l-\nu_k)]$. With $w=X+iY$ and $Y>0$, $\ln|w|=\tfrac12\ln(X^2+Y^2)$ and $\arg w=\pi/2-\arctan(X/Y)$. The logarithm uses $\ln x=e\ln2+2\operatorname{artanh}t$ with $|t|\le1/5$. The arctangent uses its alternating series after reduction to $|x|\le2/5$. Each series carries an explicit tail bound. The constant $\pi$ comes from $(5+i)^4(239-i)=114244(1+i)$, so $\pi=16\arctan\tfrac15-4\arctan\tfrac1{239}$. A root error $|\delta|\le\rho$ changes $\ln|w|$ and $\arg w$ by at most $2\rho/Y$.
5. It evaluates $P_s$ exactly at the chord endpoints and on the 401-point peak grid. It combines all intervals into contrast intervals of width below $10^{-9}$. It then bounds the RMS error with integer square roots.

The float evaluator of this section agrees with every certified contrast to $10^{-9}$.

**Certified result.** For the embedded coordinates, exact (9) with the chord rule gives:

| Set | RMS error, ten contrasts | 25 K off-line ratio R | 25 K off-line ratio L | model/drawn R | model/drawn L |
|:---|:---|:---|:---|---:|---:|
| 1 | [0.01207647, 0.01207648] | [0.0071325, 0.0071326] | [0.0086157, 0.0086158] | 0.516 | 1.942 |
| 2 | [0.01317743, 0.01317744] | [0.0067000, 0.0067001] | [0.0091523, 0.0091524] | 0.484 | 2.063 |

The drawn ratios are 0.013829 (R) and 0.004437 (L). Each model is scaled to the drawn 25 K maximum of its channel. Then the model off-line level minus the drawn level is −0.0443 kS/cm (−0.711 pt) in R and +0.0169 kS/cm (+0.271 pt) in L for set 1. For set 2 it is −0.0472 kS/cm (−0.757 pt) in R and +0.0191 kS/cm (+0.306 pt) in L. All four are below the 1.5 pt stroke width. On the fixed slice, every $a$ with RMS at most 0.0126 had at least 12 times (R) and 36 times (L) the drawn ratio. The reviewer's quoted values, RMS 0.0121 and 0.0132 and ratios 0.0071, 0.0086, 0.0067, 0.0092, are the certified values rounded to four decimals.

**Why the slice missed these fits.** Set 2 keeps $c$ and $d$ of (11). Its $ar=1.833$ is close to $175/96=1.822917$. Move set 2 back to the slice one ingredient at a time (float diagnostics):

| Change to set 2 | Chord RMSE |
|:---|---:|
| none | 0.013177 |
| $ar=175/96$ of (11) | 0.013431 |
| $\gamma=c(T+30\,{\rm K})/(90\,{\rm K})$ of (11) | 0.048774 |
| both, i.e. the slice at $a=0.861$ | 0.049458 |

So the scattering law decides it. At large mixing the contrasts need a scattering rate with almost no offset at low temperature. The law of (11) was selected for (10) at small effective vertex dispersion. Holding it fixed excluded the region where (9) fits both observables.

**What the joint fits do and do not show.**

* **Model (9) is compatible with both observables that were tested.** These are the ten 9 T contrasts under the chord rule and the 25 K off-line level on 1.10–1.24 THz. The off-line test therefore does not exclude the carrier mechanism of (9).
* **The agreement still depends on a local area rule.** At the same parameters the exact-pole rule gives RMS 0.018328 (set 1) and 0.020508 (set 2). The full positive-frequency rule gives 0.072161 and 0.161364. These are float diagnostics.
* **These are fits of (9), not of (10).** The local approximation (10) at the same parameters gives RMS 0.04309953 (set 1) and 0.05354044 (set 2), in exact rationals. At mixing near 0.8 the frozen vertex and the linearized denominator of (10) do not track the chord area of (9). So (10) is not a reliable guide to (9) in this region.
* **Other spectral features were not fitted.** At 125 K the off-line ratio of the model is 0.0398 (R) and 0.0459 (L) for set 1, and 0.0402 and 0.0485 for set 2. The drawn values are 0.0584 and 0.0445. These are float diagnostics, given for context only. No full line-shape fit was made.
* **The parameters are fitted, not measured.** The reviewer chose them on the same ten contrasts and the drawn 25 K curves, so the agreement is in-sample. Set 1 has $c=4.63$ THz. At 9 T this corresponds to $m_c\approx0.067\times3.76/4.63\,m_e\approx0.0544\,m_e$, below the $(0.067\pm0.003)\,m_e$ of the other film. Set 2 keeps the scales motivated by that film. Both scattering laws are hypotheses.
* **The 250 K low-side result is unchanged.** Both sets meet every hypothesis of Theorem 4 at 250 K, checked as exact rationals: $r=2.193878$ and $2.128920$, $f_b=0.932616$, $\gamma=13.018959$ and $9.994670$ THz. So both predict $P_R\ge P_L$ on 0.60–0.70 THz. Scaled to the drawn R maximum, the mean $R-L$ there is +0.01977 and +0.02602 kS/cm. The drawn value is −0.05208 kS/cm. Section 6 treats this as a sub-stroke tension that does not discriminate the carrier model, and that remains the status.

## 5. How much could density alone do?

### Theorem 3

Keep $c=3.75$ THz, $d=0.72$ and the same $y\ge0$ at 25 and 250 K in (10). Assume $ar$ is proportional to the carrier density $n$ with the same positive proportionality constant at both temperatures and $0<p\le1/2$. This is the case if the carrier current and cross kinetic energy per volume before mass normalization are both proportional to $n$, and all other masses and couplings are fixed. Dividing each carrier coordinate by the square root of its mass density then gives $r,a\propto\sqrt n$. Allow the observed change of $f$.

If (10) gives $D_{25}\ge0.266$ and $0<D_{250}\le0.065$ at the tabulated frequencies, then

$$
n_{25}/n_{250}>3.044 .
\tag{12}
$$

The endpoint bounds include displacement of the markers by 0.010 each in the direction that weakens the test. This is a necessary change under the hypotheses, with no use of a measured carrier density for this sample.

**Proof.** Let $\zeta=x+iy$, $k=1-x^2$, $h=\operatorname{Re}H$, $t=\operatorname{Im}H/h=2xy/(k+y^2)$. At either endpoint $0<x\le 1/4$. Direct expansion of (10) gives

$$
D=2pdh\,J,\qquad
J=\frac{1+p\operatorname{Re}(\zeta H^2)/h}
{1+2p\operatorname{Re}(\zeta H)+p^2[(1+d^2)\operatorname{Re}H^2-h]} .
\tag{13}
$$

Here $\operatorname{Re}H^2$ denotes $\operatorname{Re}(H^2)$, and $\zeta^2 H^2=H^2-H$. Put $b=x/k$. Then $t^2\le x^2/k$ by $(k+y^2)^2\ge4ky^2$, and $h=1/[(k+y^2)(1+t^2)]$. Consequently

$$
|\operatorname{Re}(\zeta H)|\le b,\qquad
|\operatorname{Re}(\zeta H^2)/h|\le b.
$$

For the first inequality use $x(k-y^2)/[(k+y^2)^2+4x^2y^2]$. For the second the expression is $x(1-t^2)h-2yth$. Each of the two subtracted nonnegative quantities lies in $[0,b]$ since $2yth\le4xy^2/(k+y^2)^2\le x/k$.

The quadratic term in the denominator obeys

$$
-B\le (1+d^2)(1-t^2)h^2-h\le W,\quad
B=\frac{1}{4(1+d^2)(1-x^2/k)},\quad W=\frac{d^2+x^2}{k^2}.
$$

The lower bound follows by completing the square and the upper by maximizing $(1+d^2)h^2-h$ on $[0,1/k]$ at an endpoint. All $b,B,W$ increase with $x$. For $P=1/2$ use

$$
L(x)=\frac{1-Pb}{1+2Pb+P^2 W}\le J\le
\frac{1+Pb}{1-2Pb-P^2 B}=U(x).
$$

Both denominators are positive up to $x=1/4$. At fixed $y$, $k_{250}\le k_{25}$ gives $h_{250}/h_{25}\ge 1/(1+t_{250}^2)\ge15/16$. Since $p\propto nf$, use $x_{25}<0.15$, $x_{250}<0.25$ in (13) to obtain

$$
\frac{n_{25}}{n_{250}}\ge
\frac{266}{65}\frac{93}{53}\frac{15}{16}\frac{L(0.25)}{U(0.15)}
>3.044 .
$$

Here $f_{250}>0.93$ and $f_{25}<0.53$. This proves the result uniformly over scattering rates. A carrier density that is constant or grows on warming cannot supply the fall on these assumptions. Varying $y$, the band mass, the phonon charge or the mixing per carrier changes the test. Theorem 3 is a statement about the reduced model (10). Section 4 shows that (10) does not track the exact (9) at the large mixing of the jointly adjusted fits. So Theorem 3 does not by itself constrain the carrier density of the film.

## 6. Exact sign obstruction on the 250 K low-frequency flank

The fit of Section 4 used a local approximation to the phonon contribution. The next result is on (9) itself, **including** the carrier background. No small-splitting, narrow-line or frozen-vertex approximation is used. Section 4 gives three realizations of (9) that reproduce the contrasts under a local area rule and meet every hypothesis below at 250 K. Two of them also match the drawn 25 K off-line level.

### Theorem 4

Consider the response (7)–(9) with $0<a<1$, $r>0$, $0<d\le1$ and the larger cyclotron residue in R. Take $\nu\in[0.60,0.70]$, $c\ge2.50$, $f_b\ge0.89$, all in THz. Put $k=f_b^2/\nu-\nu$. Suppose $\gamma,\kappa\ge0$ and either $r\ge1$ or $\kappa\le k$. Then

$$
P_R(\nu)-P_L(\nu)\ \ge\ 0 .
\tag{14}
$$

Common additive backgrounds cancel. The result applies to any positive mixture of responses individually meeting these conditions. It need not hold for a single phonon coupled coherently to several different bands. Every realization of the product in (11) with $0<a<1$ has $r>1$. The bound on $f_b$ is motivated by $f=0.932616$ THz at 250 K, but is an extra assumption about the bare phonon.

**Proof.** Use $z=\nu+i\gamma$, $D_p=-k+i\kappa$, and put

$$
b=\frac{a^2\nu^2}{D_p}=-X-iY,\qquad M=r-\frac{a\nu}{D_p}=P+iQ .
$$

Here $X,Y,Q\ge0$, $P>0$. Eliminate the phonon first in (8) to write $\sigma_s/(iF)=1/D_p+M^2 C_s/(1-bC_s)$. Subtraction and (7) give

$$
\frac{\sigma_R-\sigma_L}{iF}=\frac{2dc M^2}{\mathcal D},\qquad
\mathcal D=(z-b)^2-c^2+\frac{(1-d^2)b^2 c^2}{z^2-c^2}.
\tag{15}
$$

For example, the denominator before cancellation is
$(z^2-c^2-b(z+dc))(z^2-c^2-b(z-dc))=(z^2-c^2)\mathcal D$. The last term in (15) is important when the cyclotron motion is elliptical.

First, $P\ge Q$. If $\kappa\le k$, this follows from $P-r=a\nu k/(k^2+\kappa^2)$ and $Q=a\nu\kappa/(k^2+\kappa^2)$. Otherwise use $Q\le\nu/(2k)<1\le r$. Thus both parts of $M^2$ are nonnegative.

It remains to locate $\mathcal D$ in the closed upper left quadrant, away from zero. Define

$$
K=0.89^2/0.70-0.70,\quad X_* =0.70^2/K,\quad
U=c^2+\gamma^2-\nu^2,\quad U_*=2.50^2-0.70^2,\quad
\lambda=2.50^2/U_* .
$$

Throughout the specified range $k\ge K>0$, $X^2+Y^2\le X_*^2$, $U\ge U_*$, $c^2/U\le\lambda$. The last inequality follows by first dropping $\gamma^2$ and then using $\nu/c\le0.70/2.50$. The real part satisfies

$$
\operatorname{Re}\mathcal D\le(0.70+X_*)^2-2.50^2+\lambda X_*^2<-1.48
$$

in THz². For the imaginary part use $z^2-c^2=-U+2i\nu\gamma$ and $b^2=X^2-Y^2+2iXY$. The last term in (15) contributes at least

$$
-\lambda\left(2XY+\frac{2\nu\gamma X^2}{U}\right)
$$

by expanding the numerator over $U^2+4\nu^2\gamma^2$ and discarding a nonnegative part. Hence

$$
\frac{\operatorname{Im}\mathcal D}{2}
\ge Y[\nu-(\lambda-1)X]+\gamma[\nu(1-\lambda X^2/U)+X]\ge0,
$$

because $(\lambda-1)X_*<0.60$ and $\lambda X_*^2<U_*$. Thus $\operatorname{Im}(M^2/\mathcal D)\le0$. Multiplication by $iF\,2dc$ proves (14).

### What the 250 K low-side sign can and cannot show

The exact segment integral from Section 1 gives

$$
\frac{1}{0.10}\int_{0.60}^{0.70}
(\widehat P_R-\widehat P_L)\,d\nu
\simeq -0.05208231\ {\rm kS/cm}
$$

at 250 K. Consequently any response satisfying (14) differs from the drawn curves by a **mean absolute error averaged over channels above 0.026 kS/cm** there. Indeed the integral of the sum of the absolute errors is at least the negative of the displayed difference integral. This also bounds the maximum error from below. A change in scattering alone cannot change the sign of (9) in this parameter range. The comparison assumes that Fig. 3(a) represents the total conductivity in (9) up to a common background.

This is a statement about the drawn curves. Four facts limit what it shows about the film.

1. **Size.** In Fig. 3(a) one kS/cm is 16.03614 pt. The mean difference is 0.835 pt. The error bound 0.026 kS/cm is 0.418 pt. Both are less than the 1.5 pt stroke width of the six 9 T paths.
2. **No uncertainty.** The PRL main text, the v2 PDF and the accepted manuscript give no uncertainty for the curves of Fig. 3(a). The dashed 0 T curves cannot serve as a null test. At 250 K the R and L panels contain the same 23 vertices, so they are one curve drawn twice. The paper converts $T_{R,L}=T_{xx}\pm iT_{xy}$. An error in $T_{xy}$ enters the two channels with opposite signs, so $R-L$ is the quantity most exposed to it.
3. **A drawn error of this size exists.** The drawn 25 K L path reaches $-0.026933$ kS/cm at 0.7568 THz. A passive response has $P_s\ge0$ at every frequency in each circular channel; for (9) this is the passivity identity of Section 4. So the drawn curves differ from every passive response by more than 0.0269 kS/cm somewhere, which exceeds the 0.026 kS/cm bound. This does not measure the error at 250 K. It does mean that I cannot show the curves are accurate to better than 0.026 kS/cm per channel.
4. **The sign is not specific to the carrier model.** The paper's own vertex picture predicts the same sign.

**Lemma 5 (equal-width vertex picture).** Let

$$
P_s(\nu)=A_s\,\frac{\kappa\nu^2}{(f_s^2-\nu^2)^2+\kappa^2\nu^2}+B(\nu)
\tag{16}
$$

with a common $\kappa>0$, a common background $B$, $A_R\ge A_L\ge0$ and $f_R\le f_L$. Then $P_R(\nu)\ge P_L(\nu)$ for $0<\nu\le f_R$.

**Proof.** For $0<\nu\le f_R\le f_L$ we have $0\le f_R^2-\nu^2\le f_L^2-\nu^2$. So the R denominator in (16) is not larger than the L denominator, and the R profile is not smaller. Multiply by $A_R\ge A_L$. The background cancels. ∎

The same argument holds for Lorentzians in $\nu$ and for any common profile that decreases with $|\nu-f_s|$. Equation (4) of the PRL couples one phonon to the two circular fields with amplitudes $Z^*\pm hH_z$. If both circular phonons share one damping, this is (16) with equal widths. Figure 3(b) gives R the larger area at 250 K ($D=0.054811$). Figure 3(c) gives R lower by 0.015888 THz at 50 K. The splitting at 250 K is not reported. The highest drawn vertices at 250 K are at 0.932619 THz (R) and 0.937501 THz (L), one vertex spacing apart, so the drawn peaks do not contradict $f_R\le f_L$. Under these readings Lemma 5 gives $P_R\ge P_L$ on $[0.60,0.70]$, the same sign as (14). For context, at 25 K the highest drawn R vertex lies 0.024 THz above the highest L vertex, opposite in sign to Fig. 3(c) at 50 K. The drawn curves therefore do not fix the sign of the splitting at every temperature.

Rough sizes follow. Scale each model so that its R maximum on $f\pm2\kappa$ equals the drawn R maximum, 0.772 kS/cm. Then compute the mean of $P_R-P_L$ on $[0.60,0.70]$ in floating point:

| Picture at 250 K | Mean $R-L$ (kS/cm) |
|:---|---:|
| exact (9), fixed slice of Section 4 at $a=1/5$ | +0.02538 |
| exact (9), jointly adjusted set 1 of Section 4 | +0.01977 |
| exact (9), jointly adjusted set 2 of Section 4 | +0.02602 |
| equal-width oscillators (16), $A_R/A_L=(1+D)/(1-D)$, $\kappa=\Gamma_{\rm TO}$, no splitting | +0.00873 |
| the same with $f_L-f_R=0.015888$ THz | +0.01835 |
| drawn curves | −0.05208 |

All these pictures miss the drawn value by 0.061 to 0.079 kS/cm, about 1.0 to 1.3 pt.

**Conclusion.** The 250 K low-side sign is a tension between the drawn curves and two different pictures: the exact carrier response (9) under Theorem 4, and every equal-shape pair of lines with R stronger and R not higher in frequency (Lemma 5). The second class includes the paper's vertex picture with one damping. So the sign is not evidence against the carrier mechanism in particular. It would discriminate only if the curves had uncertainties well below 0.026 kS/cm per channel, which the source does not give. Theorem 4 remains a mathematical prediction of (9). With measured uncertainties, a negative low-side difference at 250 K would exclude (9) under its hypotheses, together with the equal-width vertex picture.

## 7. Scope, external dependencies and remaining problem

The analytic arguments use the spectral theorem for a self-adjoint operator with its vector probability measure, self-adjointness under bounded symmetric perturbations, Fubini's theorem, dominated convergence, Jensen's inequality and elementary calculus. The resolvent and integration identities needed here were derived explicitly. The two physical response families are hypotheses. The input from literature consists of the experiment and the dynamical model context cited above. No microscopic values of carrier density, $f_H$, $f_b$, or $g$ away from the reference are inferred from those sources. The coefficient and static-frequency bounds in Theorem 1’s application are illustrative, as are the bare-frequency and cyclotron-frequency cutoffs in Theorem 4. The empirical coefficients were chosen using the same data being summarized. The numerical comparisons are conditional on the specified plot coordinates, apart from the explicit perturbation margins. Six or more displayed decimals describe arithmetic on the artwork, not experimental precision.

The offline verifier decodes markers, spectral paths and linewidth bars, clips and integrates each segment exactly, compares squared errors as rationals, bounds square roots by adjacent multiples of $10^{-8}$, checks the rational inequalities in the four tests and expands the polynomial identities behind (9), (9a) and (15). It checks the stroke-size facts of Section 6 and the hypotheses of Theorem 4 for all three Section 4 realizations in exact rationals. For the fixed slice it evaluates (9) in IEEE double precision from the partial fractions of (9a), with the cross-checks stated in Section 4. Those output lines are marked `float` and are numerical diagnostics, not certificates. For the two jointly adjusted realizations it encloses the ten chord-rule contrasts, their RMS error and the 25 K off-line ratios in exact rational intervals, as described in Section 4. The analytic reductions above justify the continuum bounds. The program does not prove the physical hypotheses or independently authenticate the transcribed PDF. Its 26 negative controls each require a particular check to fail. Eight of them target the new certificate: the scattering law of (11) in set 2, a wider chord, an inflated drawn off-line level, swapped quoted ratios, a lower bare frequency, a Rouché radius too small to enclose the roots, a perturbed float evaluator and a wrong Machin identity.

The results constrain one proposed mechanism, the constant gyroscopic term of (1). They do not exclude the carrier mechanism of (9), and they leave open the **origin of the required helicity dependence**. For the carrier model neither drawn-curve test discriminates. The 25 K off-line level excludes only the slice with $ar$ and $\gamma(T)$ fixed by (11). Jointly adjusted realizations of (9) fit the ten contrasts and the 25 K off-line level, with sub-stroke off-line differences. The 250 K low-side sign is a sub-stroke tension that the paper's vertex picture shares. What does remain conditional is the area rule: the joint fits need an area local to the line, as the slice did. The sign test is also conditional on the active carrier handedness and sign of mixing. Other bands, an interband contribution to the vertex, a helicity-dependent self-energy, or a window effect on transmission could be relevant. The cyclotron study cited above discusses a heavier carrier group as well as time truncation. Its parameters cannot be assumed to apply unchanged here.

A discriminating next measurement would combine the complex transmissions at both field signs with a broad enough frequency range to determine the carrier response on the same film at each temperature. In a direct test of (9), first constrain $c,\gamma,d,r^2 F$ away from the phonon and the bare oscillator from the even spectrum. The mixing $a$ then changes the shift, damping, asymmetry and strength together. Propagate the model through the actual time gate and peak-area procedure and predict both the low-side integral and the reported contrast at held-out temperatures. The low-side integral needs a stated uncertainty well below 0.026 kS/cm per channel to discriminate. Since both the slice and the jointly adjusted realizations fit the contrasts in-sample, the contrasts alone cannot fix $a$, $ar$ and $\gamma(T)$. Without this information or a separately validated microscopic calculation, neither the small residual of (10) nor the joint fits of (9) can establish a solution of the card.
