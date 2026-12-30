# A delayed-choice test of ballistic shadows and a separation-resolved test of coherence loss

**PC-7961 (PC-007961) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A near-field pattern can survive in the ray limit. Even an excellent fit to a particular force model leaves open what other classical gratings can reproduce. Here a choice of six positive readout delays after a common pulse tests **all positive joint laws of outgoing position and velocity** subject to specified transport and observation conditions. Five points in a plane are chosen so every pairwise difference is accessible at a refocused harmonic. A second timing design measures integrals of the localization rate over intervals of spatial separation by removing two unknown response functions. A third timing row can distinguish changes before and after the pulse.

At a nominal 24 million u, the first test has an ideal quantum score near $-0.533$ against a lower bound of zero. Even after a conservative correction for post-pulse noise, its predicted mean is below $-0.21$ under both linear quantum mechanics and a specified mass-proportional continuous spontaneous localization (CSL) model. In the second test the two predicted means lie on opposite sides of zero with margins above $0.038$. These are conditional, finite-sample design results. No particle was measured.

## 1. Question and scope

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007961/) asks for measured interference and calibrated attenuation in $10^6$–$10^9$ u. The [2026 cluster experiment, especially Fig. 3](https://www.nature.com/articles/s41586-025-09917-9) distinguishes quantum interference around 170 kDa from high-mass fringes compatible with a classical shadow. The two observables below address those two different evidentiary problems.

The geometry is a single released particle, a short standing-wave phase pulse, then a position measurement. Different releases supply the statistics. The physical background includes [single-pulse nanoparticle interferometry](https://www.nature.com/articles/ncomms5788), [Talbot–Lau decoherence theory](https://doi.org/10.1103/PhysRevA.70.053608), [CSL in matter-wave interferometry](https://arxiv.org/abs/1103.1236) and [finite-size, thermal and inference calculations](https://arxiv.org/abs/2310.05763). Finite positive-definiteness tests of characteristic functions are established, for example in [Directly estimating non-classicality](https://arxiv.org/abs/1005.1665). Here the design constraint is that **every difference** used by such a test must occur at positive time, at the correct harmonic for the same illumination and the same preparation time. Sections 3–6 give the specific construction, nuisance elimination, error bounds and decision rules. The new claims here concern the constrained timing construction and the guarantees for these observables.

## 2. Readout and separation

Let $m_0=M\,{\rm u}$, $m=\mu m_0$, $K=2\pi/d$, $\tau=m_0d^2/h$. Use times $t_1$ from release to pulse and $t_2$ from pulse to readout. Set

$$
 T=t_1+t_2,\qquad r=t_2/T,\qquad
 s=\frac{n t_1t_2}{T\tau},\qquad n=1,2,\ldots .
$$

Translate the grating by an independently chosen uniform phase $\theta$ in $[0,2\pi)$. In a freely falling transverse coordinate, record final position $x_f$ and form the bounded single-particle statistic

$$
 X_{n,r}=\cos\!\left(n[(1-r)K x_f-\theta]\right).
 \tag{1}
$$

Subtract known deterministic displacements in defining $x_f$. Retain the signed quadrature relative to the recorded command. Its complex version replaces cosine by $\exp(i\,\cdot)$. The demodulation period for the fundamental is $d/(1-r)$. Specifically the wrapped phase density has Fourier moments given by these complex expectations. A single cosine component has amplitude $2|\mathbb E\exp(i\,\cdot)|$ relative to the mean. With higher orders present this need not equal peak-to-trough visibility. Taking absolute values before combining measurements would destroy the first test.

### 2.1 Exact refocusing identity

Use a thin grating $t(z)=\exp[i\phi(1+\cos z)/2]$, $z=Kx-\theta$. Define

$$
 C(k,\Delta)=\int e^{ikx}\rho(x+\Delta/2,x-\Delta/2)\,dx .
$$

Free flight for time $t$ evaluates the input $C$ at $(k,\Delta+\hbar kt/m)$, by the free Schrödinger equation or the momentum representation. Suppose a flight also has a translation-invariant, symmetric position-localizing term $-\Gamma_t(|x-x'|)\rho(x,x')$ in the master equation. Along that characteristic it multiplies $C$ by $\exp[-\int\Gamma_t(|\Delta(t)|)\,dt]$. This follows by integrating the scalar first-order equation along its characteristics. It includes symmetric independent random momentum impulses and Gaussian momentum diffusion. Arbitrary friction or a systematic lens would require a different transport law.

Starting at $(n(1-r)K,0)$ at readout, the separation at the pulse is

$$
 L=\hbar n(1-r)Kt_2/m=sd/\mu .
$$

The pulse multiplies the density kernel by $\exp[-i\phi\sin z\sin(\pi s/\mu)]$. Averaging it with $e^{-in\theta}$ gives

$$
 e^{-inKx}B_n,\qquad
 B_n=\frac{1}{2\pi}\int_0^{2\pi}
 e^{inz-i\phi\sin z\sin(\pi s/\mu)}\,dz
 =J_n(\phi\sin(\pi s/\mu)).
 \tag{2}
$$

The remaining wave number is $-nrK$. Thus $L-\hbar nrKt_1/m=0$ at release. The two interfering amplitudes have separation

$$
 \ell(t)=
 \begin{cases}
 L t/t_1&0\le t\le t_1,\\
 L(T-t)/t_2&t_1\le t\le T .
 \end{cases}
 \tag{3}
$$

The sign convention follows from using $x+\Delta/2$ first. The off-diagonal density elements are sampled at a real spatial separation, then return to the diagonal at readout. Equivalently the grating mixes diffraction orders differing by $n$ recoil units. This is a family of interfering path pairs selected by a Fourier measurement. It requires neither two isolated wave packets nor a far-field approximation.

More generally, a periodic, instantaneous channel multiplying the density kernel by $G(z,L)$ gives $B_n=(2\pi)^{-1}\int e^{inz}G(z,L)\,dz$. For a specified mass it depends on $s$ at fixed $n$ if the pulse response is reproducible. With independent additive readout error and grating translation error, the complex moment is exactly

$$
 A_n(r) B_n(s)\exp[-\int_0^T\Gamma_t(\ell(t))\,dt].
 \tag{4}
$$

Here $A_n$ is the product of the characteristic functions of initial position at $-nrK$, readout error at $n(1-r)K$, and actual minus commanded grating displacement at $nK$. The last sign follows by translating the variable of integration in (2). No assumption on the initial momentum law or its independence from position is needed. This removal of the momentum dependence uses phase randomization and full sampling of final position. It may fail for a narrow detection window or strongly position-dependent illumination. With mixing over parameters, average (4) **after** forming each product.

## 3. A classical inequality with six forward delays

### 3.1 Null and construction

Hold $t_1=a\tau$ with $a=12/7$. Only **after** the pulse, independently select a pair $0\le i<j\le4$, uniformly among ten. Use

$$
 p=(0,2,9,21,23),\quad c=(1,-1,-1,1,-1),\quad
 n=j-i,\quad s=(p_j-p_i)/14,\quad
 r=s/(an),\quad t_2=\frac{r}{1-r}t_1 .
 \tag{5}
$$

Only six distinct $r$ are needed. Duplicate pairs retain their listed weight. The final column will be used for the noise correction.

| Pair | $n$ | $s$ | $r$ | $c_i c_j$ | $k_{ij}$ |
|---|---:|---:|---:|---:|---:|
| 01 | 1 | 1/7 | 1/12 | −1 | .001 |
| 02 | 2 | 9/14 | 3/16 | −1 | .004 |
| 03 | 3 | 3/2 | 7/24 | +1 | .016 |
| 04 | 4 | 23/14 | 23/96 | −1 | .014 |
| 12 | 1 | 1/2 | 7/24 | +1 | .005 |
| 13 | 2 | 19/14 | 19/48 | −1 | .024 |
| 14 | 3 | 3/2 | 7/24 | +1 | .016 |
| 23 | 1 | 6/7 | 1/2 | −1 | .023 |
| 24 | 2 | 1 | 7/24 | +1 | .011 |
| 34 | 1 | 1/7 | 1/12 | −1 | .001 |

Allow *any* positive joint law of outgoing position $x$, velocity $v$, recorded $\theta$ and additional variables, shared by the choices. A common additive readout offset with any distribution may be included in $x$. Even phase-dependent filtering or stochastic deflection by the grating can be absorbed in this law if eligibility for a trial is fixed before the choice. A classical ballistic readout is $x+t_2 v$. Define

$$
 Z=Kx-\theta,\qquad Y=K(t_1v-x)/(14a),\qquad
 y_{ij}=c_i c_j\cos((j-i)Z+(p_j-p_i)Y).
$$

Substituting (5) in (1) gives precisely $y_{ij}$ after multiplying by the pair sign. Pointwise,

$$
 W=1+\frac25\sum_{i<j} y_{ij}
 =\frac15\left|\sum_{j=0}^4 c_j e^{i(jZ+p_jY)}\right|^2\ge0 .
 \tag{6}
$$

The delayed choice makes the average of $1+4c_i c_j X_{n,r}$ equal to $\mathbb E W$ in this null. No field-strength fit, velocity selection or assumed grating force law enters (6). In fact any increasing list $p_j$ with successive gaps below $14a$ gives accessible slopes in this construction. The displayed list was selected by looking for a negative signed quadratic form using (2) and matching a delay to the attenuation scan. Its verification requires no search or optimality assumption.

The common-preparation condition has real content. For any two distinct readout delays, couple any two desired position laws conditionally on the recorded phase. If the coupled positions are $u_1,u_2$ at delays $b_1,b_2$, the ray with $v=(u_2-u_1)/(b_2-b_1)$ and $x=u_1-b_1v$ realizes both. Thus even full position histograms at two times cannot reject this unrestricted outgoing-ray null. The six delays suffice here. This argument gives no minimality claim for six delays.

### 3.2 Robust correction for random post-pulse transport

Let $D_{ij}$ be a conditional real characteristic factor for post-pulse displacement at wave number $n(1-r)K$, with $e^{-H_{ij}}\le D_{ij}\le1$. It may depend on the outgoing hidden variables. Require the observed mean of $c_i c_j X_{n,r}$ at each choice to differ from $\mathbb E[D_{ij}y_{ij}]$ by at most $\epsilon=0.004$. This permits bounded nonidealities in addition to the common readout offset. Section 5 checks $H_{ij}/2\le k_{ij}$ for the proposed envelope. Random kicks up to the strength of the benchmark can be included even in the classical null.

For $-1\le y\le1$, $D\in[e^{-H},1]$ and $k\ge H/2$,

$$
 y\le (1+k)Dy+k.
$$

The endpoint $y=-1$ follows from $D\le1$. At $+1$ one needs $k\ge(1-D)/(1+D)$, which follows from $\tanh(H/2)\le H/2$. Interpolation proves the claim. A **single-shot corrected statistic** is therefore

$$
 S=1+4\{(1+k_{ij})(c_i c_j X_{n,r}+\epsilon)+k_{ij}\}.
 \tag{7}
$$

Every allowed classical model has $\mathbb E S\ge0$. The affine correction avoids dividing by a guessed transfer factor. The same inequality holds conditional on earlier trials if the common-law and error conditions hold given their history. Arbitrary future-dependent postselection, strongly curved trajectories, uncontrolled feedback of the choice into the preparation or an arbitrary force after the pulse are outside the null.

## 4. Separation intervals from crossed timings

### 4.1 What the timings identify

Fix $n=1$ and first consider a homogeneous run, $\mu=1$. Pick rows $r$ and columns $s$ independently. Program

$$
 t_1=\tau s/r,\qquad t_2=\tau s/(1-r).
 \tag{8}
$$

For a given column, the pulse sees the same separation across rows. For a given row the measured spatial frequency and the initial-position factor stay fixed across columns. Suppose the localization functions are time-independent on each side of the pulse, with potentially different functions $\Gamma_1,\Gamma_2$. Put $F_j(s)=d^{-1}\int_0^{ds}\Gamma_j(x)\,dx$. By (3)–(4) the log magnitude of the nonzero complex moment obeys

$$
 L(r,s)=\alpha(r)+\beta(s)-\tau\,v(r)\cdot F(s),
 \qquad v(r)=(1/r,1/(1-r)).
 \tag{9}
$$

The functions $\alpha,\beta$ can be unknown. Let $s_l<s_h$ and subtract columns and then rows,

$$
 R_{ba}=-[L(b,s_h)-L(b,s_l)-L(a,s_h)+L(a,s_l)]
 =\tau[v(b)-v(a)]\cdot [F(s_h)-F(s_l)] .
 \tag{10}
$$

Here $a,b$ denote row labels locally. Every separation below $ds_l$ cancels, including the poorly resolved turn-on of a short-range gas kernel. With $\Gamma_1=\Gamma_2=\Gamma$, divide by $\tau[q(b)-q(a)]$, $q(r)=1/[r(1-r)]$, to obtain $d^{-1}\int_{d s_l}^{d s_h}\Gamma(x)\,dx$. Multiplying by $d$ converts this to the integral in metres. The method measures the **total** localization rate. Ordinary contributions on this interval still need independent bounds.

More generally, on a complete grid the differences of $F$ between columns are identifiable in the additive model (9) exactly in the span of the row differences of $v$. Sufficiency follows from (10). For necessity, add a vector in the orthogonal complement times an arbitrary column function to $F$, absorbing its common projection in $\beta$. This leaves all the measurements unchanged. Small smooth perturbations also work in the interior of a class of strictly positive rates with arbitrary response magnitudes. This is a rank statement for (9), without imposing a parametric spectrum. A common vector offset of $F$ on the sampled columns is absorbed by $\alpha$.

Take $a=1/2$, $b=1/12$. Then $q(b)-q(a)=100/11$. With the additional row $1-b$, the two differences of $v$ are $(10,-10/11)$ and $(-10/11,10)$, of determinant $12000/121$. Thus **six cells** separate the before-pulse and after-pulse interval integrals. Mirror rows alone are blind to a common kernel. The extra row is a diagnostic for, e.g., pulse heating and is not counted in the four-cell power calculation. For a fixed known $\mu\ne1$, replace $F_j(s)$ by $(\mu/d)\int_0^{sd/\mu}\Gamma_j(x)\,dx$. In general, taking the log of a mass mixture invalidates (9).

### 4.2 A finite test that tolerates mixtures

Use $s_l=1/7$, $s_h=13/7$, and rows $a,b$ above. The two separations at the nominal mass are 38 and 494 nm. The same phase depth works for both tests since $\sin(\pi/7)=-\sin(13\pi/7)$ and $4.30\sin(\pi/7)$ is near the first maximum of $J_1$. Cell $(b,l)$ exactly repeats the pulse and measurement of edges 01 and 34, with a fresh sample. Sign-align (1) by $+1$ for $s_l$ and $-1$ for $s_h$ as motivated by (2). Denote the aligned observations in order $(a,l),(b,l),(a,h),(b,h)$ by $X_1,\ldots,X_4$, each in $[-1,1]$. In a block use four separate, conditionally independent releases, one per cell. Randomize order and require the following model within the block, conditional on its starting state and schedule.

* The mean in each cell is within $\epsilon$ of $\mathbb E[A B e^{-E}]$, with $A\in[.98,1]$, $B\in[.55,.61]$. The mean of $A$ depends only on row, the mean of $B$ only on column. The real response convention assumes a centered symmetric row factor, with $B$ the aligned real pulse coefficient. Any residual quadrature mixing must fit the error allowance.
* Correlation of $A,B,E$ within a release is allowed. $E$ is the full loss exponent. Under ordinary evolution it lies in $[0,e_i]$. Under the benchmark it lies in $[l_i,u_i+e_i]$. The bounds in Section 5 are uniform in the accepted mass window. They allow different ordinary rates on different flights.

Let $\alpha_r=\mathbb E A$, $\beta_s=\mathbb E B$ within this block. The covariance inequality from Cauchy–Schwarz and the variance bound for an interval gives $|\mathbb E[AB]-\alpha_r\beta_s|\le.02\cdot.06/4=.00030$. Positivity allows us to pull out the weighted attenuation $\mathbb E[ABe^{-E}]/\mathbb E[AB]$ between the exponential endpoints, regardless of dependence. Thus each mean is an attenuated $\alpha_r\beta_s$ with absolute error at most $\eta=.00430$.

Use the bounded product difference

$$
 P=X_1 X_4-\theta_* X_2 X_3,\qquad \theta_*=.733 .
 \tag{11}
$$

It avoids a ratio of noisy visibilities or a log of a near-zero observation. Let $p_*=(.98\cdot.55)^2$ and $b_*=(1+\theta_*)(2\cdot.61\eta+\eta^2)$. Independence across releases gives the product of means. The two products share the factor $\alpha_a\alpha_b\beta_l\beta_h\ge p_*$. Bounding the two product errors by expansion gives, when the parenthesized gaps are positive,

$$
 \begin{aligned}
 \mathbb E_{\rm linear} P
 &\ge p_*(e^{-(e_1+e_4)}-\theta_*)-b_* ,\\
 -\mathbb E_{\rm CSL} P
 &\ge p_*(\theta_*e^{-(u_2+u_3+e_2+e_3)}-e^{-(l_1+l_4)})-b_* .
 \end{aligned}
 \tag{12}
$$

The interval test needs neither a parametric gas lineshape nor a common temperature history. Its balancing assumptions are essential. A cell-specific extra loss in the long, high-separation exposure can fake the effect. Exact response cancellation in (10) and robust separation in (12) are distinct claims.

### 4.3 Optional eight-cell diagnostic for the shape of the rate

A short-range gas contribution can saturate while long-wavelength recoil or white force noise gives nearly quadratic loss. There is a timing contrast that kills both leading shapes **without knowing either amplitude**. It requires the homogeneous common-kernel conditions of (9)–(10). Keep the same two rows and insert two columns. Use

$$
 (s_0,s_1,s_2,s_3)=(1,6,8,13)/7,\qquad
 w=(9,-44,40,-5),\qquad D_j=L(a,s_j)-L(b,s_j).
$$

All four ideal first-order amplitudes have the same magnitude, by (2). Define

$$
 \mathcal C=\frac{\sum_j w_j D_j}{10\tau[q(b)-q(a)]}
 =\overline\Gamma_{12}-\frac9{14}\overline\Gamma_{01}
                           -\frac5{14}\overline\Gamma_{23},
 \tag{13}
$$

where the bar denotes the uniform distance average from $ds_i$ to $ds_j$. To see this, $\sum w_j=0$ removes row offsets, and collecting consecutive differences gives $-9,35,-5$ before multiplying by the interval lengths in units of $d$ and dividing by ten. The intervals in nm are $[38,228]$, $[228,304]$, $[304,494]$. The column at $6/7$ with row $1/2$ also occurs in edge 23.

The sums $\sum w_js_j$ and $\sum w_js_j^3$ vanish. Thus (13) is zero for *any* $\Gamma(x)=g+Dx^2$ throughout these intervals, irrespective of the rate below 38 nm. Moreover, if $\Gamma(x)=f(x^2)$ with $f$ concave on the sampled squared distances, then $\mathcal C\ge0$. Subtract the affine secant of $f$ between the two middle endpoints. The remainder is nonnegative on the middle interval and nonpositive on both outer intervals. Strict concavity gives strict inequality. This includes positive mixtures of point-particle Gaussian localization kernels at arbitrary correlation lengths.

For the finite sphere below, a direct bound independent of any concavity assumption gives

$$
 .0039970 < \mathcal C_{\rm CSL} < .0043480\quad {\rm s}^{-1}.
$$

If the ordinary kernel deviates uniformly from some $g+Dx^2$ by at most $\delta$ on the sampled range, its contamination is at most $2\delta$. If each measured log magnitude has error at most $\xi$, add at most $196\xi/(10\tau[q(b)-q(a)])<.507\xi$ per second. For example, $\delta=0.0002\,{\rm s}^{-1}$ and $\xi=.002$ would give disjoint intervals about zero and the benchmark. These are **additional** requirements. The absolute errors and sample counts for the primary scan do not ensure this log accuracy. The shape test diagnoses curvature and has no unique interpretation as collapse.

## 5. Physical assumptions and numerical certificate

### 5.1 Parameters

Use the following as acceptance conditions for a future experiment. Neither their simultaneous attainability nor any of the bounds on systematic errors has been measured here.

| Quantity | Requirement or choice |
|---|---|
| Nominal mass | $M=24\,000\,000$ in atomic mass units, $0.995\le\mu\le1.005$ |
| Object | rigid homogeneous sphere, density at least $2100\,{\rm kg\,m^{-3}}$, hence $R\le17$ nm |
| Grating | $d=266$ nm, standing-wave wavelength 532 nm, $\phi=4.30\pm.03$ radians |
| Nominal Talbot time | $\tau\in[4.2556432,4.2556945]$ s |
| Initial position, readout, grating translation | centered independent Gaussian offsets, rms at most 5, 8, 2 nm respectively |
| Pulse correction | absolute error at most .020 in the real coefficient in (2), including incoherent pulse effects |
| Remaining error | at most .004 in each signed mean, including selection, timing, phase bias, drift and departures from the response model |
| Ordinary localization | $0\le\Gamma_t(x)\le g+D x^2$, $g=.0006\,{\rm s^{-1}}$, $D=5\cdot10^9\,{\rm m^{-2}s^{-1}}$ |
| Benchmark | mass-proportional Markovian CSL, $r_C=100$ nm, $\lambda=3\cdot10^{-17}\,{\rm s^{-1}}$ with reference mass one u |

The position and jitter requirements are sufficient through the following response bound, conditional on fixed nuisance parameters,

$$
 1\ge A_n(r)\ge A_{\min}=
 \exp\left[-\tfrac12(2\pi n/266)^2\{(5r)^2+[8(1-r)]^2+2^2\}\right].
 \tag{14}
$$

Here the three rms widths are expressed in nm. One may instead calibrate a response directly within this interval. For the classical test the common readout law in Section 3 is required, or any deviations must fit its transport and error allowances. Merely bounding its rms separately at every delay need not imply a common offset law. The two tests share a phase depth but have different nuisance assumptions.

The benchmark gives $\lambda/r_C^2=3.0\cdot10^{-3}\,{\rm s^{-1}m^{-2}}$. This is deliberately near the [XENONnT radiation bound, Fig. 2 and conclusion](https://arxiv.org/pdf/2506.05507), which quotes $3.0\cdot10^{-3}$ at 90% and $3.7\cdot10^{-3}$ at 95% confidence for the Markovian analysis. This choice quantifies sensitivity to a direct spatial-coherence effect. The comparison is for scale, with small convention differences possible in the choice of reference nucleon mass. We claim no unexplored parameter region or experimental limit. Noise with frequency dependence may require different predictions for both tests.

### 5.2 A finite-size bound with no oscillatory quadrature

Take the rigid-body CSL rate in Fourier convention

$$
 \Gamma_{\rm CSL}(x)=\lambda(\mu M)^2
 \mathbb E_{\mathbf k}\left[(1-\cos(k_x x))|\widehat f(\mathbf k)|^2\right],
 \qquad p(\mathbf k)=(r_C/\sqrt\pi)^3 e^{-r_C^2|\mathbf k|^2}.
 \tag{15}
$$

Here $f$ is the normalized uniform mass density and $\widehat f$ its characteristic function, so the point kernel in brackets after integration is $P(x)=1-e^{-x^2/(4r_C^2)}$. Equation (15) is the model input, the mass-density form of CSL as in [the interferometry treatment](https://arxiv.org/abs/1103.1236) and [the finite-size analysis, Appendix B](https://arxiv.org/pdf/2310.05763).

For independent points $U,V$ of the sphere, $|\widehat f|^2=\mathbb E\cos(\mathbf k\cdot(U-V))$. By $\cos y\ge1-y^2/2$ and $\mathbb E U_i^2=R^2/5$,

$$
 1-|\mathbf k|^2R^2/5\le|\widehat f|^2\le1 .
$$

Write $z=x^2/(4r_C^2)$. Gaussian differentiation gives
$\mathbb E[|\mathbf k|^2(1-\cos(k_x x))]=[3(1-e^{-z})/2+ze^{-z}]/r_C^2$.
Dividing by $P(x)$ gives at most $5/(2r_C^2)$ since $e^z-1\ge z$. Both rates vanish at zero. Consequently, for all distances,

$$
 \left(1-\frac{R^2}{2r_C^2}\right)P(x)
 \le \frac{\Gamma_{\rm CSL}(x)}{\lambda(\mu M)^2}\le P(x).
 \tag{16}
$$

The lower factor is at least .98555. This relative bound works down to zero separation. It can be integrated against every nonnegative interval or flight measure used here. In (13) apply it separately to each of the three interval averages before signing them.

On either leg of (3), the point average is

$$
 F_0(y)=1-\int_0^1 e^{-(y d v/(2r_C))^2}\,dv,\qquad y=s/\mu .
$$

The ordinary exponent is bounded by $T[g+D(sd/\mu)^2/3]$. The CSL exponent is between the endpoints of the interval

$$
 T\lambda M^2[.995,1.005]^2 F_0(s/[.995,1.005])\,[.98555,1].
 \tag{17}
$$

This is interval multiplication with outward bounds, so no independence of the mass factors is presumed. Apply the same formulas with $t_2$ replacing $T$ for $H_{ij}$ in (7). In the classical transport model a momentum kick at time $t$ after the pulse displaces the final position by $(t_2-t)\Delta p/m$. Its characteristic argument reproduces the decreasing leg in (3), which explains the use of the post-pulse part only. A calibrated bound on that characteristic factor suffices even without a momentum-kick interpretation.

### 5.3 Certified margins

For the ideal witness, insert $\mu=1$ and $\phi=4.30$ in (2) and sum $1+(2/5)\sum c_i c_j B_n$. Its enclosure is $[-.5332709,-.5332708]$. For each pair let $m_{ij}$ be the upper endpoint of the signed Bessel interval enlarged by .020. Write $h_{ij}$ for the upper bound on the **full** exponent from ordinary plus benchmark loss. An upper bound on the observed signed mean under either quantum model is

$$
 z_{ij}=\max\{m_{ij},m_{ij} A_{\min}e^{-h_{ij}}\}+\epsilon .
$$

For a negative signed coefficient this uses maximum loss, for a positive one it allows no loss. The verifier checks $r h_{ij}/2\le k_{ij}$ on every edge and obtains

$$
 \mathbb E S\le1+\frac25\sum_{i<j}
 [(1+k_{ij})(z_{ij}+\epsilon)+k_{ij}]\le-.2161791 .
$$

The two appearances of $\epsilon$ account separately for the possible bias in the quantum forecast and the additive correction protecting the classical bound.

For (11), (14) gives $A\ge.98$ and interval evaluation of the signed pulse including its correction gives $.55\le B\le.61$. Rounded outward, the inputs to (12) are as follows. All exponents are dimensionless. Use the unrounded enclosures in the script for the final margins.

| Cell | Nominal peak separation | Total time (s) | Ordinary exponent at most | Additional CSL exponent |
|---|---:|---:|---:|---:|
| 1 | 38 nm | 2.4317–2.4319 | .001466 | .000483–.000511 |
| 2 | 38 nm | 7.9586–7.9588 | .004795 | .001581–.001671 |
| 3 | 494 nm | 31.6133–31.6138 | .031956 | .340912–.354870 |
| 4 | 494 nm | 103.4618–103.4632 | .104584 | 1.115713–1.161392 |

In the longest cell the aligned mean alone is at least .481 under ordinary evolution and at most .204 under the benchmark. Thus a well-calibrated absolute measurement could already distinguish these predictions. The additional cells test the timing dependence and permit the response cancellation in (10). Equation (12) gives

$$
 \mathbb E_{\rm linear}P\ge .0392139,\qquad
 \mathbb E_{\rm CSL}P\le-.0394313 .
$$

In the homogeneous central-mass case, the CSL contribution to (10) is enclosed in $[.7836673,.7951670]$ by applying (16) on the whole interval to
$\tau(100/11)\lambda M^2[s_h F_0(s_h)-s_l F_0(s_l)]$.
This is a log loss after cancellation. It differs from the raw exponent of cell 4.

## 6. A fixed-sample decision rule

Preregister the two hypotheses, phase reference, error budgets, eligibility, randomized choices and stopping counts. Take 22,500 witness shots, with the choice drawn independently after each pulse. Then take 15,000 blocks of four new releases for (11). Interleaving is possible if the conditional bounds continue to hold.

1. Require $\overline S<-.105$ to reject the classical transport null. If this fails, do not present a visibility difference as evidence of coherent interference under this protocol.
2. With the first test passed, $\overline P>0$ favors ordinary evolution over the benchmark and $\overline P<0$ favors the benchmark over ordinary evolution. Treat a tie or a failed calibration as inconclusive. Report both statistics, the individual complex moments, background calibrations and any failures of the assumed model. The binary comparison does not establish goodness of fit to either model.

For completeness the concentration input is the bounded-variable Hoeffding inequality in conditional form. For $U$ in an interval of length $b$, the log moment generating function of $U-\mathbb E U$ vanishes with its first derivative at zero, and its second derivative is a tilted variance at most $b^2/4$. Integrating twice gives an upper bound $t^2 b^2/8$ at argument $t$. Conditioning and iterating yields the same bound summed over trials, and the exponential Markov inequality optimized over $t$ gives $\exp[-2x^2/\sum b_i^2]$ for a one-sided excursion $x$ of the sum from its conditional means.

In (7) the range length over all choices is below $8(1+.024)+4\epsilon(.024)<8.25$. The classical false positive and each quantum false negative probability are bounded separately by $\exp[-2(22500)(.105)^2/8.25^2]<.001$. For (11) the two independent products per block have interval lengths 2 and $2\theta_*$. Their conditional moment generating functions multiply within the block. The wrong-sign probability, counting ties against the true hypothesis, is at most

$$
 \exp[-15000(.038)^2/(2(1+\theta_*^2))]<.001 .
$$

Under either quantum model the chance of missing the joint target is below .002 by a union bound. This is an unconditional operating guarantee under the stated assumptions. It is not a posterior probability or a bound on calibration failure. For a diagnostic on model adequacy, give the four signed cell means simultaneous two-sided intervals of half-width $\sqrt{2\log(8/\alpha)/15000}$ at error probability $\alpha$ by the same inequality and a union bound. They cover the averages of the conditional cell means. For each hypothesis compare with the per-cell envelope $[.98\cdot .55 e^{-E_{\max}}-\epsilon,\ .61e^{-E_{\min}}+\epsilon]$. Disjoint intervals are evidence against the corresponding calibrated model even when the product sign favors it. This diagnostic is separate from the two preregistered decisions.

There are 82,500 single-particle trials and at most 29.055 days of serial **free flight** in the design, using the longest delay on every witness shot for the upper bound. Loading, cooling, independent calibration, reset, missed shots and the optional diagnostics are extra. At 60 seconds of overhead per trial add about 57.3 days. No sustained source rate is assumed to have been achieved.

## 7. Engineering interpretation and falsification plan

This section translates the thresholds into example planning conditions. The long exposures point to a cryogenic free-fall platform. For scale, the [MAQRO design study](https://doi.org/10.1140/epjqt/s40507-016-0043-7) discusses roughly 100 s, pressures around or below $10^{-13}$ Pa and about 20 K. The [later research campaign](https://doi.org/10.1088/2058-9565/aca3cd) also discusses the thermal challenge. These are design references. They do not certify the system below.

### 7.1 Release, pulse and detection

A candidate is a neutral silica-like sphere with density near $2200\,{\rm kg\,m^{-3}}$ and radius about 16.3 nm. Mass-sort or characterize each particle before randomization. An unchirped minimum-uncertainty Gaussian at 4 nm rms would have $\sigma_v=\hbar/(2m_0\sigma_x)\simeq0.331$ micrometres/s. In 104 s the rms spread due to this velocity would be below 37 micrometres. A recoil $h/(m_0d)$ is about 62.5 nm/s. A pure ground state of a roughly 13 Hz one-dimensional trap would give these scales. Ground-state preparation is unnecessary for (4). With larger velocity spread the illuminated and detected region must grow. For example 2 micrometres/s gives about 0.21 mm rms over the same flight before allowing for diffraction, radiation and other impulses. One must demonstrate adequate acceptance in all three axes and uniform pulse response over the cloud. A position histogram cropped to a few bright fringes is unsafe.

In a dipole planning estimate let $f_{\rm opt}=(\varepsilon_{\rm opt}-1)/(\varepsilon_{\rm opt}+2)$ be real and $\chi=4\pi R^3 f_{\rm opt}$ the polarizability in volume units. Define effective antinode fluence $\mathcal F$ from the squared local electric field using the traveling-wave intensity convention. The dipole phase is $\chi\mathcal F/(2\hbar c)$. For $f_{\rm opt}=.27$ and 16.3 nm, $\phi=4.30$ takes about $.0185\,{\rm J\,m^{-2}}$. With $k=\pi/d$ and $\sigma_{\rm sca}=k^4\chi^2/(6\pi)$, the antinode scattered photon number is

$$
 N_{\rm sca}=\sigma_{\rm sca}\mathcal F/(\hbar c k)
            =\tfrac43(kR)^3 f_{\rm opt}\phi\le .0131
$$

for $R\le17$ nm, $f_{\rm opt}\le.28$, $\phi\le4.33$. This helps assess the .020 pulse allowance. For example, in a symmetric coherent scattering model with real mode overlap after phase compensation, let $a_\pm$ be outgoing field amplitudes at the two branches and $\|a_\pm\|^2=N_{\rm sca}\cos^2((z\pm KL/2)/2)$. The coherence multiplier is $\exp[-\|a_+-a_-\|^2/2]$. Its mean absolute departure from one is at most the phase average of $\|a_+\|^2+\|a_-\|^2$, equal to $N_{\rm sca}$. This also bounds the error in any Fourier coefficient. Absorption, complex phase shifts, finite-size optical forces, pulse duration and nonuniformity need their own validation within the budget. See [Talbot–Lau effect beyond the point-particle approximation](https://eprints.soton.ac.uk/433619/1/Talbot_Lau_effect_beyond_the_point_particle_approximation.pdf). The Rayleigh estimate alone cannot guarantee the coefficient bound.

Uniform phase commands remove unwanted terms. For the ideal grating, replacing the uniform phase by its nearest point on a uniform 16,384-point grid shifts any mean by at most $(4+4.33)\pi/16384<.0016$. Indeed the recorded phase factor has derivative bounded by $n$, and the two factors of the pulse operator each have derivative norm at most $\phi/2$. Unitary transport and trace-preserving channels cannot increase trace distance. This bound can be charged to $\epsilon$ if needed. A nonideal pulse requires its own grid or alias bound. The classical inequality itself works with an arbitrary phase distribution shared before the choice.

A residual transverse constant acceleration $a_x$ adds phase $nK a_x t_1t_2/2$ after refocusing in the moving grating frame. This follows from the final shift $a_x T^2/2$ and the grating-plane shift $a_x t_1^2/2$. At cell 4 the effective time squared $t_1t_2/2$ is about $409\,{\rm s^2}$. Even 2 nm of untracked effective shift corresponds to about $5\cdot10^{-12}\,{\rm m\,s^{-2}}$. Constant shifts can be compensated with independent metrology. Random, delay-dependent residuals must fit the declared transfer or mean-error bounds. If the sole residual were a centered Gaussian phase, a sufficient condition for .004 absolute mean error would be rms below .089 rad since $1-e^{-\sigma^2/2}\le\sigma^2/2$. For an unknown systematic phase the conservative requirement would instead be below .004 rad. These examples each consume the entire allowance. Actual contributions must be combined. A gravity gradient or variation across the cloud can spoil ballistic refocusing even when the common displacement is corrected.

### 7.2 Ordinary loss budget

**Gas.** For a dilute ideal gas at 20 K with pressure at most $9\cdot10^{-14}$ Pa, mean relative speed at most 470 m/s and total effective collision cross section at most $2\pi R^2$, the Poisson collision rate is at most $\nu=2\pi R^2 p\bar v/(k_B T_g)$. Even bounding each symmetric event by twice its rate gives $2\nu<.000557\,{\rm s^{-1}}$. A collision that always removes the particle and is scored as zero gives a contribution $\nu$ under independent loss. Validate the pressure, composition, cross section, local outgassing and loss rule by pressure scans and an independent collision or impulse monitor. A position-dependent survival probability changes the argument.

**Radiation.** Use a Planck photon rate measure $c k^2\sigma(k)\,dk/[\pi^2(e^{k/b}-1)]$, $b=k_B T/(\hbar c)$. Assume internal and bath temperatures at most 20 K throughout the run and that both absorption and emission admit the cross-section envelope $\sigma(k)\le.1\,k U_R$, $U_R=4\pi R^3$. Use $\sigma_{\rm sca}(k)\le k^4 U_R^2/(6\pi)$ for thermal scattering. These are sufficient spectral bounds or, equivalently for this estimate, one may verify the corresponding integrated moment caps directly. They are not tabulated material properties. For isotropic single-photon emission or absorption the loss factor is at most $k^2x^2/6$ by the projected second moment. For elastic scattering $|\Delta\mathbf k|\le2k$ gives at most $2k^2x^2$. Thus the radiation coefficient multiplying $x^2$ is bounded by

$$
 D_{\rm th}\le
 \frac{2c(.1 U_R)}{6\pi^2}5!\,\zeta(6)b^6+
 \frac{2c U_R^2}{6\pi^3}8!\,\zeta(9)b^9
 <3.5\cdot10^9\,{\rm m^{-2}s^{-1}}.
$$

The integrals follow by summing the positive exponential series for the Planck factor. This leaves at least $1.5\cdot10^9\,{\rm m^{-2}s^{-1}}$ for other quadratic noise within the adopted cap. Check spectra, thermometry and the energy deposited by trapping and grating pulses. Nonthermal stray light requires a separate bound. For delta-correlated transverse force with $\langle F(t)F(t')\rangle=S_F\delta(t-t')$, the quadratic coefficient is $S_F/(2\hbar^2)$ by Gaussian phase averaging. Any other assignment of this remaining budget must avoid double counting. Colored or coherent disturbances need time-domain calibration.

**Decision integrity.** Calibrate the preselected position response and readout transfer with independent reference displacements, dark and grating-off runs, phase reversals and scans over aperture. Measure out-of-window mass fractions and check the balance of input distributions across rows and columns. Maintain a trial ledger including failures. Use zero scores for missing readouts and validate the resulting response, or bound their entire influence. For example, zeroing an arbitrary fraction $f$ changes a bounded mean by at most $f$ relative to observing those shots. Discarding a selected fraction can cost $2f$. The quoted precision presumes either extremely efficient detection, explicitly modeled losses, or a justified common eligibility mechanism. An independent uniform readout efficiency can multiply the row factor if the resulting response still meets its lower bound. Never infer a calibration bound from the same visibility deficit being tested.

### 7.3 A shorter precursor and a limitation on attribution

At nominal $1.2\cdot10^6$ u the same witness uses all times divided by 20. Its maximum flight is under .730 s and a drop from rest at $9.81\,{\rm m\,s^{-2}}$ is below 2.62 m. The geometric separation, the ideal score and (14) are unchanged for the same fractional mass range, pitch and calibrated pulse. Ordinary exponents decrease at fixed rate bounds. The point CSL exponent scales as $\lambda M^3$ at fixed dimensionless settings. Thus the witness guarantee transfers at the same $\lambda$, even allowing up to $20^3$ times the benchmark if all other thresholds hold and $R\le17$ nm. The latter scaling is a mathematical comparison, with no claim of a viable white-noise parameter that large. The shorter precursor does **not** have the primary scan's sensitivity to $\lambda=3\cdot10^{-17}\,{\rm s^{-1}}$. Smaller optical response, larger velocity spread, charge control, moving detection planes and pulse fluence must be requalified.

There is also an exact obstruction to attribution. At one mass, an ordinary unmonitored Poisson source of momentum impulses with intensity measure
$\lambda(\mu M)^2 p(\mathbf k)|\widehat f(\mathbf k)|^2d^3\mathbf k$
and impulses $\hbar\mathbf k$ produces exactly (15), by averaging $e^{i\mathbf k\cdot(\mathbf x-\mathbf x')}$. It reproduces the entire averaged free dynamics in this problem. No collection of these visibilities can label that part of the generator as fundamental. External bounds on ordinary mechanisms, deliberate changes of environment and checks across masses remain indispensable. The ballistic inequality tests positive-ray propagation. It cannot identify the source of attenuation by itself.

## 8. Scope of verification

The accompanying script uses Python integer ratios, outward decimal rendering and no sampled grid over unknown parameters. Its inputs include the exact SI values of $h,c,k_B$ and the conservative interval $[1.66053,1.66055]\cdot10^{-27}$ kg for [one u](https://physics.nist.gov/cgi-bin/cuu/Value?ukg=). It checks the following numerical steps.

* Compute $\pi$ by $16\arctan(1/5)-4\arctan(1/239)$ with alternating remainders. The identity follows by the tangent addition formula and the first-quadrant range. Interval trimming uses floor and ceiling at 23 decimal places.
* For $e^{-x}$ and $\int_0^1 e^{-xv^2}dv$, use monotonicity at interval endpoints, Taylor through degree 56, and the next absolute term as remainder by Taylor's theorem on $x\ge0$. Integration gives the extra denominator $2j+1$ at degree $j$. Bound $\zeta(p)$ by $1+2^{-p}+2^{1-p}/(p-1)$.
* Enclose sine and cosine at the nominal argument through degree 55 with derivative remainder. For argument perturbation $h'$ the sine error is at most $|\cos(\pi s)|\,|h'|+|h'|^2/2$. Use $|h'|\le\pi s(1/.995-1)$. Include the phase-depth tolerance and all interval radii.
* For $J_n(x)$ expand (2) in the two exponentials of the sine and collect coefficient $n$. This gives the series with terms $(-1)^j(x/2)^{2j+n}/[j!(j+n)!]$. After 32 terms bound the tail by the next absolute term times $1/(1-\rho)$, $\rho=x^2/[4\cdot32(n+32)]$. Differentiating (2) gives $J'_n=(J_{n-1}-J_{n+1})/2$ and $|J''_n|\le\langle\sin^2 z\rangle=1/2$. Hence a radius $b$ in $x$ costs at most $b|J'_n|+b^2/4$. This controls the full mass and pulse intervals, including extrema inside them.
* Compute the overlap of timings, exact rank and curvature identities, physical planning estimates, corrected means, product bounds, tail exponents and free-flight cost. Negative controls rerun the checks with altered inputs. Each must fail at its specified check. Acceptance or failure at a different check stops the program.

The symbolic arguments, physical models, external context and calibration assumptions require human review. The verifier does not read the paper, simulate experimental data or certify a working apparatus. In particular the long-run stability, source and detection efficiency, temperature after illumination, and the force and phase budgets remain experimental obstacles. The empirical alternatives in PC-007961 are unresolved.
