# Two charges at one quantum point contact — what the noise can resolve

**PC-4939 · Partial result.** I find no experimental detection of concurrent tunneling here. I obtain a sharp **conditional** bound from a published trace and a prospective sensitivity threshold with a converse. The two calculations address different observables. In particular, a limit on a partition-noise slope does not by itself bound a bare squared matrix element.

* For the 15.3 GHz contact of [De et al., Fig. 3b](https://doi.org/10.1038/s41467-025-63308-2), the minimum per-band error required by the model below is $0.16495$ in units of $10^{-30}\ {\rm A^2/Hz}$. At an allowed error of $0.20$, the maximum $2e/3$ slope share is **15.89%**. At $0.25$ it is **36.60%**. These are sharp bounds on four specified averages. The archive does not certify either error budget.
* For the bare $\delta=2/3$ theory, a single 33-point driven scan can resolve a pooled amplitude ratio $r=0.10$ with size at most 5% and power at least 95% at per-point noise $\sigma/B_1\le 0.0045179$. **No test on this scan** with the same uniform guarantees can work above $0.00455885$ in the model specified below. This includes uncertainty in temperature and microwave amplitude and an unrestricted quadratic background. $B_1$ is an intrinsic noise scale defined in §2. The 2025 sensitivity is a separate experimental question.

## 1. What the published paired measurements constrain

### Data and model

[De et al., Eqs. (2)–(4) and Figs. 2–3](https://doi.org/10.1038/s41467-025-63308-2) report $e/3$ and a qualitative few-percent exclusion based on excess noise. [Iyer et al., Eqs. (5)–(8)](https://arxiv.org/abs/2502.15909) subtract each charge's own zero-photon term. This distinction matters. Write $`H=3hf/e,\ a=V_{\rm ac}/H,\ p_l(z)=J_l(z)^2`$. If $D_n$ is the DC contribution for $q_n=ne/3$ at the driven temperature, subtracting $`p_0(a)(D_1+D_2)`$ from total driven noise leaves, in addition to the desired nonzero sidebands,

```math
 [p_0(2a)-p_0(a)]D_2.
```

Unequal temperatures introduce another discrepancy. Moreover, the second sideband of $2e/3$ lies at the first $e/3$ voltage. Counting minima alone misses both effects. I use the separate driven and DC columns of Fig. 3b. This is a different setting from the Fig. 2B excess-noise plots at 14.15, 17 and 22 GHz. I do not pool settings or assume that the same weights apply to them.

The [figure data, D. C. Glattli and contributors, Zenodo v1](https://doi.org/10.5281/zenodo.16745945) are licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verifier embeds only the Fig. 3b table, losslessly compressed. For provenance, the published archive MD5 is `0d96b0071fbea4b24eda3b8e2ca8be85`. The member `Zenodo/Zenodo-Fig3b.txt` has SHA-256 `ab6bf3d8d4c64e6ed5c906d7a158a5b86ecaea07441653912d2cf91249e2440f`. I convert `V-ds` to µV, compute $10^{30}$ times the difference of `RE-pasn` and `RE-dcsn`, and use every row once. With $f=15.3$ GHz, $H=189.82715$ µV. The inner-edge transmission reported for this run is 0.98.

| Band in $`\lvert V\rvert/H`$ | Rows | Mean $Y_i$ | Mean after multiplying by $\mathrm{sgn}V$ |
|---|---:|---:|---:|
| $0$ to $1/4$ | 47 | 3.73564704 | 0.04861418 |
| $1/4$ to $1$ | 142 | 2.04586197 | 0.03680522 |
| $1$ to $2$ | 190 | 0.34537449 | 0.02900512 |
| $2$ and above | 122 | −0.02980190 | −0.00698457 |

Lower endpoints are included, upper endpoints excluded. The central band measures the increase due to heating and microwave excitation, the next contains $H/2$, the third includes $H$, and the last estimates the outer baseline. The signed means illustrate asymmetry. They cannot calibrate an even systematic error.

I extend the experimental partition model additively, with a common, bias-independent slope for each species across the on/off pair. Put

```math
 F(v,t)=v\coth(v/t),\quad F(0,t)=t,\qquad t_n(T)=2k_BT/q_n.
```

Use consistent voltage units. For each $n=1,2$, form the four-vector

```math
 h_{ni}=\mathrm{mean}_{V\in i}
 \left[\sum_{l\in\mathbb Z}p_l(na)F(V+lH/n,t_n(T))-F(V,t_n(U))\right].
```

This follows from taking backscattered current proportional to voltage in the experimental Eq. (2), absorbing the constant thermal subtractions into an offset and using Eq. (3). The driven temperature is $T$, the DC temperature $U$. I fit the on-minus-off difference with both temperatures explicit, using

```math
 Y_i=b+g h_i+\eta_i,\quad h=(1-w)h_1+w h_2,\quad
 b\in\mathbb R,\quad g\ge0,\quad 0\le w\le1,\quad |\eta_i|\le\epsilon .
```

Here $w$ is the share of the large-bias DC noise slope. The budget includes statistical errors of the averages, departures from constant reflection, residual heating and any other model discrepancy. There is no assumed row independence. I chose the bands in relation to the two Josephson voltages. The budgets are sensitivity examples.

The nominal calibration $(T,V_{\rm ac},U)$ is $(183,143,29)$ in mK, µV, mK. I also allow the **entire** rectangular range $[174,192]\times[140,146]\times[27.5,30.5]$ using the published Fig. 3b fit uncertainties as sensitivity ranges. Those fits used a single charge. Treating these ranges as valid for mixtures is an assumption, and they have no assigned joint coverage here.

### Sharp error curve

Index the bands by $0,1,2,3$, and set

```math
 C_c(v)=v_1-cv_0-(1-c)v_3,\qquad
 R(v)=\frac{v_1-v_3}{v_0-v_3}.
```

Use a star for the upper corner $(192,146,30.5)$. For **every** $w$, the smallest possible $\epsilon$ is exactly

```math
 E(w)=\tfrac12 C_{R(h^*)}(Y),\qquad
 h^*=(1-w)h_1^*+w h_2^*.
```

At fixed nominal calibration replace the star by the nominal values.

**Proof.** The interval calculation in §4 proves all three partial derivatives of $`C_c(h_n)`$ positive throughout the box for $0.30\le c\le0.464$. At the star, the two vectors are, to the precision displayed,

```math
 (101.522297,47.543902,8.312825,0.886312),\qquad
 (76.997553,24.350644,1.190463,0.010666).
```

Their endpoint gaps are positive and their $R$'s are $0.46362730,0.31615746$. Thus the mixed $`c=R(h^*)`$ is between them, and $`C_c(h)\le C_c(h^*)=0`$ everywhere. As $C_c$ cancels offsets and has coefficient absolute sum 2, $C_c(Y)\le 2\epsilon$.

For equality choose $`g=(Y_0-Y_3)/(h_0^*-h_3^*)`$ and $`b=Y_3-gh_3^*+E(w)`$. The errors in bands $0,1,3$ are $-E,+E,-E$. The remaining signed error at $w=0,1$ is about $-0.06765,-0.12512$, respectively, within the two budgets. The verifier checks this inequality directly. Each inequality $\pm\eta_2\le E$ becomes affine in $w$ after multiplying by the positive endpoint gap. Thus both hold throughout. The same endpoint checks work at nominal calibration. This proves attainability on the four summaries, without fitting the individual points. $\square$

Since $`R(h^*)`$ strictly decreases, $E$ strictly increases. The feasible set is empty below $E(0)$, all of $[0,1]$ at or above $E(1)$, and otherwise $[0,w_{\max}]$ with

```math
 c_\epsilon=\frac{Y_1-Y_3-2\epsilon}{Y_0-Y_3},\qquad
 w_{\max}=\frac{C_{c_\epsilon}(h_1^*)}
 {C_{c_\epsilon}(h_1^*)-C_{c_\epsilon}(h_2^*)}.
```

| $\epsilon$ in $10^{-30}\ {\rm A^2/Hz}$ | Nominal $w_{\max}$ | Full box $w_{\max}$ |
|---:|---:|---:|
| 0.18 | infeasible | 0.06970 |
| 0.20 | 0.04382 | 0.15886 |
| 0.22 | 0.13489 | 0.24430 |
| 0.25 | 0.26452 | 0.36599 |
| 0.30 | 0.46382 | 0.55318 |
| 0.40 | 0.80956 | 0.87825 |

At nominal calibration the endpoint errors are $0.1906721,0.4638334$, versus $0.1649495,0.4425946$ over the box. A 5% **slope** share first becomes possible at $0.1756957$ over the box. A small inferred upper limit can therefore reflect a budget barely large enough for any fit. In the weak limit with a common partition factor, slope $\propto q_n$ times backscattered conductance, giving a $2e/3$ current share $w/(2-w)$. If one additionally assumes a common effective $\delta=1$ kernel as in [Iyer et al., Fig. 3](https://arxiv.org/abs/2502.15909) and common prefactors, the large-bias slope scales as $`q_n^3|\Gamma_{q_n}|^2`$. Then $\mu_2=w/(8-7w)$, at most 2.31% for budget 0.20. A 5% weight under that assumption requires $w=8/27$ and budget at least $0.23259$. This conversion does **not** hold for bare dimension $2/3$.

There is no estimate of the total even error budget from independent repeats and calibration residuals in the embedded figure table. The bounds improve the quantitative interpretation of a null under stated assumptions. They are neither a confidence limit on the original excess-noise plots nor a measurement of bare tunneling amplitudes.

## 2. A finite design for the bare dimension, with a necessary noise bound

### Observable and assumptions

[The proposed PASN model](https://doi.org/10.1103/qrvd-19pb) predicts both features at $\mu_2=0.05$ in the [preprint's Fig. 2](https://arxiv.org/abs/2502.15909). I use its lowest-order **total driven** tunneling noise. A measured output must be calibrated to this kernel. Equating it to an arbitrary cross-correlation trace with bias-dependent transmission could invalidate the test. The two equal-charge channels have identical kernels, so only their summed intensities can be identified.

Use $x=V/H$, $\theta=k_BT/(hf)$, $t=\theta/0.03$, and

```math
 r=\frac{|\Gamma_{2e/3}|}{\sqrt{|\Gamma_{e/3,+}|^2+|\Gamma_{e/3,-}|^2}},
 \quad \mu_2=\frac{r^2}{1+r^2},\quad
 K_t(u)=\cosh(\pi y)\frac{|\Gamma(2/3+iy)|^2}{\Gamma(2/3)^2},
 \qquad y=\frac{u}{2\pi\theta}.
```

At $x_j=j/8,\ -16\le j\le16$, define

```math
 m_{nj}=\frac{\sum_{l\in\mathbb Z}p_l(na)K_t(nx_j+l)}{K_t(1)-1},\qquad
 Z_j=P_2(x_j)+B_1m_{1j}+B_2m_{2j}+N_j .
```

Here $P_2$ is any polynomial of degree at most two, $B_n\ge0$, and $N_j$ are independent zero-mean normal errors with known common standard deviation $\sigma$. For $`B_1>0`$, $`B_2/B_1=4r^2`$ from the $q^2$ in the noise. $B_1$ equals the undriven $e/3$ component's noise rise from zero to $H$ at the driven temperature. It sets the sensitivity scale. The test operates directly on the driven measurements without knowing this scale. Assume fixed amplitudes, stable voltage calibration and one sinusoidal drive throughout the scan.

Allow $t\in[0.9,1.1]$ and $a/a_0\in[0.97,1.03]$. Compare $a_0=1/3$, as in the theoretical figure, with my choice $0.90$. At 20 GHz, $H\simeq248.14$ µV. The latter design calls for a local AC amplitude near 223 µV, driven temperature near 28.8 mK, and DC biases through $\pm496$ µV. The two first-photon voltages have magnitudes 124 and 248 µV. Attaining such low driven temperatures at that amplitude is an experimental constraint. In particular the reported driven temperature in §1 is far higher.

### Test and power

The verifier gives explicit rational vectors `WIDE` ($0.90$) and `WEAK` ($1/3$). For each drive the table lists the entries of $u,v$ at $j=0,\ldots,16$ in units of $10^{-9}$. Set the negative-index entries by reflection about zero. They were designed by projecting out background and suppressing responses to the unwanted charge over varying calibrations. Only the listed coefficients and certified inequalities are needed. Both annihilate $1,x,x^2$ exactly and have norms at most $1.00001$.

| Index magnitude | $10^9 u_j$ at 0.90 | $10^9 v_j$ at 0.90 | $10^9 u_j$ at 1/3 | $10^9 v_j$ at 1/3 |
|---:|---:|---:|---:|---:|
| 0 | 100563682 | -215492104 | 41226154 | 40723156 |
| 1 | 124720481 | -144655077 | 174163151 | -178355748 |
| 2 | 102992766 | 84010891 | 89088067 | 88286530 |
| 3 | -66076246 | 105316435 | -64853501 | 252203823 |
| 4 | -456770721 | 169971205 | -447133922 | -205312238 |
| 5 | -108144580 | 97871666 | -107089046 | 245754334 |
| 6 | 15646814 | 75864421 | 9530352 | 112241903 |
| 7 | -15157011 | -133279399 | -25735481 | -110814517 |
| 8 | -117447833 | -459469146 | -113595023 | -414064297 |
| 9 | 59692172 | -129316582 | 48371263 | -149566550 |
| 10 | 186031237 | 96460183 | 178659850 | 36152416 |
| 11 | 221169725 | 176949514 | 221059661 | 119157618 |
| 12 | 192246891 | 163692660 | 205082612 | 142487069 |
| 13 | 140670856 | 160624243 | 143130498 | 124606186 |
| 14 | 41951256 | 91626026 | 40682314 | 69675647 |
| 15 | -99021569 | -35793380 | -99061725 | -17894146 |
| 16 | -272786079 | -212127608 | -272912147 | -134919608 |

Let

```math
 \begin{pmatrix}A&B\\C&D\end{pmatrix}
 =\begin{pmatrix}u\cdot m_1&u\cdot m_2\\ v\cdot m_1&v\cdot m_2\end{pmatrix}.
```

For $a_0=0.90$ the full-box enclosures, rounded out, are

```math
 \begin{pmatrix}
 [-0.000177,-0.0000008] &[0.37421,0.37745]\\
 {[0.22286,0.22806]}&[-0.000722,-0.000073]
 \end{pmatrix}.
```

Both designs have $`A,D<0,\ B,C>0,\ BC>AD`$ everywhere. The small negative responses protect against a strong single-charge signal of unknown size. The weights must be fixed before measuring the scan used for inference.

Declare both charges only if

```math
 z_2=u\cdot Z>1.64486\,\sigma\|u\|_2,\qquad
 z_1=v\cdot Z>1.64486\,\sigma\|v\|_2 .
```

Under either single-charge hypothesis at least one corresponding mean is nonpositive. Its upper tail alone bounds the false-positive probability by 0.05. Dependence between contrasts is harmless. Put $s=4r^2$. With each infimum over the full box, a sufficient condition for simultaneous power at least 0.95 is

```math
 \frac{\sigma}{B_1}\ \le
 \frac{1}{1.00001}\min\left\{\frac{\inf(A+sB)}{3.28972},
                              \frac{\inf(C+sD)}{6.64486}\right\}.
```

Indeed, after subtracting the thresholds, the means in standard deviations are at least 1.64486 and 5. Their lower-tail probabilities sum to less than 0.05. The asymmetric split spends most of the missed-detection probability on the smaller charge contribution. The verifier bounds the combined responses before minimizing, preserving their calibration dependence.

| Pooled $r$ | $\mu_2$ | Sufficient $\sigma/B_1$, $a_0=1/3$ | Sufficient $\sigma/B_1$, $a_0=0.90$ |
|---:|---:|---:|---:|
| 0.05 | 0.249% | 0.0002737 | 0.0010897 |
| 0.10 | 0.990% | 0.0012366 | 0.0045179 |
| 0.15 | 2.200% | 0.0028405 | 0.0102076 |
| 0.20 | 3.846% | 0.0035260 | 0.0181723 |
| $1/\sqrt{19}$ | 5.000% | 0.0035246 | 0.0239213 |
| 0.25 | 5.882% | 0.0035235 | 0.0284127 |

For instance, **if** $B_1=10^{-29}\ {\rm A^2/Hz}$, the $r=0.10,\ a_0=0.90$ target is $4.5179\times10^{-32}\ {\rm A^2/Hz}$ standard error per averaged point. The weak-drive column flattens when the test against pure $2e/3$ becomes limiting. The table is a guarantee for these particular tests. To apply it, establish gain, the driven temperature and waveform at the contact, weak backscattering across the sweep, and noise covariance independently. With known Gaussian covariance replace the contrast standard deviations by $\sqrt{u^\top\Sigma u},\sqrt{v^\top\Sigma v}$. A deterministic extra response bounded by $d_i$ requires adding $d_i$ to the threshold and subtracting $d_i$ from the alternative's guaranteed mean. Repeated sweeps with randomized bias order and independent thermometry could check drift and heating. If the effective dimension changes, the response certificates must be recomputed.

### Why no test can improve the 0.90 result by much at $r=0.10$

For two Gaussian means at distance $d$ with covariance $\sigma^2 I$, the likelihood ratio increases with the projection along their difference. Among regions of given null probability the upper level set of the ratio maximizes power, since exchanging mass for larger ratios increases alternative probability. Projection reduces this to two unit-variance normals separated by $d/\sigma$. Hence size 0.05 and power 0.95 require $`d/\sigma\ge2\Phi^{-1}(0.95)>3.28970`$.

Set $B_1=1$ in the mixture. Use the admissible pair

```math
 m_1(0.927,0.92)+0.04m_2(0.927,0.92),\qquad
 0.987745\,m_1(0.915166,0.908226)
```

where the arguments are $(a,t)$. Choose the difference of the free backgrounds to remove the orthogonal projection of the signal difference onto $1,x^2$. The odd component is zero. The residual distance is $0.0149972323$ to the shown precision. Consequently **even nonlinear tests** with uniform size and power require $`\sigma/B_1<0.00455885`$. The achieved 0.0045179 is over 99% of that ceiling. This compares procedures on the same fixed grid with the specified uncertainty, nuisance space and noise law.

At $a_0=1/3$, take the common nominal calibration and fit the pure amplitude and quadratic background by orthogonal projection. The pure amplitude is positive and $`d=0.04\|\Pi^\perp_{\{1,x,x^2,m_1\}}m_2\|`$. This gives the necessary bound $0.0018490$. Thus at equal $B_1$ the 0.90 design tolerates more than 2.44 times even this upper bound for the figure's drive. This comparison presumes the same temperature range is achievable.

### Weights after detection or a null

At known calibration solve the two-by-two linear system for $`B_1,B_2`$ and use $`\mu_2=B_2/(4B_1+B_2)`$. For a coverage guarantee even with uncertain calibration, form intervals $`I_i=z_i\pm 2.242(1.00001)\sigma`$. A union bound covers both means with probability at least 95%. Use the entire interval $[0,1]$ if $\inf I_1\le0$. Otherwise bound the mean ratio $q$ above by $`q_+=\max(0,\sup I_2/\inf I_1)`$. Write $`A_-,A_+`$ etc. for certified response endpoints. Then

```math
 s_{\rm hi}=\frac{q_+ C_+-A_-}{B_- -q_+D_+}.
```

Use $s_{\rm lo}=0$ unless $`\inf I_2>0`$, in which case use $`q_-=\inf I_2/\sup I_1`$ and $`s_{\rm lo}=(q_-C_- - A_+)/(B_+-q_-D_-)`$. Transform the endpoints by $s\mapsto s/(4+s)$. Indeed $q=(A+sB)/(C+sD)$ increases on the branch where the denominator is positive by $`BC>AD`$, and solving for $s$ gives these conservative substitutions. For pure $2e/3$ the first mean $E[z_1]\le0$, so the fallback applies on the coverage event. Coverage is unconditional on the detection decision.

For a check, feed the **synthetic mean** at nominal $`a_0=0.90,\ \sigma/B_1=0.004`$ to this rule. Pure $e/3$ gives $[0,0.00631]$ rounded out for $\mu_2$. A mixture with $r=0.10$ gives $[0.00373,0.01666]$. These examples test the inversion on model means.

## 3. An exact single-drive separation identity with an unknown common shape

There is also a way to see identifiability independently of the Gamma calibration. This ideal result requires an unbounded grid. Suppose the two terms in the driven noise have the form

```math
 B_n \sum_l p_l(na)\,G(nx+l)
```

with the *same* unknown shape $G$. Assume the fourth differences of $G$ on grids of spacing $1/4,1/2,1$ are absolutely summable, with the sideband sums defined. Take fourth forward differences in the integer index $j$ of the sequences sampled at $x=j/2$ and $x=j/4$, respectively. This removes a quadratic background. Transform both differenced sequences by summing against $\exp(-ikj/2)$, calling the results $`L_1,L_2`$.

For real $z$, the Fourier coefficients of $\exp(iz\sin u)$ are $J_l(z)$ by expanding the two exponentials in $e^{\pm iu}$. Averaging the product of the function at $u+\phi$ with the conjugate at $u$ gives

```math
 \sum_l p_l(z)e^{il\phi}=J_0(2z\sin(\phi/2)).
```

In particular the weights sum to one, so the sums after differencing can be interchanged by absolute convergence. In the first sequence the sideband shifts in index units are $2l,l$ respectively, in the second $4l,2l$. Choose

```math
 \sin k=2\sin(k/4),\quad 1.9402468<k<1.9402469,\qquad
 J_0(z)=0,\quad 2.4048255<z<2.4048256,\qquad
 a=z/(2\sin k).
```

The verifier brackets both roots by sign. The $B_2$ multiplier in $L_1$ and $B_1$ multiplier in $L_2$ vanish exactly. The survivors sample the **same** $G(j/2)$. If $W$ denotes the transform of its fourth difference, then

```math
 L_1=B_1 J_0(2a\sin(k/2)) W,\qquad
 L_2=B_2 J_0(4a\sin(k/2)) W.
```

The multipliers are near $0.15106,-0.36844$. Their ratio therefore yields $`B_2/B_1`$ from $`L_2/L_1`$ if $B_1 W\ne0$. A zero common transform gives no information. With finite windows the error of each sum is bounded by the omitted absolute fourth differences plus propagated measurement error. There is no universal finite-window guarantee from mere summability. This explains why §2 separately calibrates and certifies a finite grid.

## 4. Numerical proof and reproduction

Run `python3 verify_all.py` with Python 3.9 or later. No archive, library installation, randomness or network is needed. `verification_output.txt` is the captured standard output. Assertions use explicit exceptions, optimized execution is rejected, and two negative controls reject a slope share of 0.16 at budget 0.20 and a one-unit change to a filter coefficient. The checks certify computations conditional on the models. They cannot validate instrument calibration.

**Arithmetic.** Input decimals and the SI values of $h,e,k_B$ are treated as exact. The verifier uses rational arithmetic and interval endpoints in $10^{-38}\mathbb Z$, rounding out on products, quotients and square roots. Decimal exp and ln are correctly rounded at 65 digits on exactly representable fixed-point endpoints, with two extra fixed-point units allowed and magnitudes checked below $10^{20}$. Machin's identity for $\pi$ uses alternating arctangent bounds. Printed floating values only display the results. Interval endpoints control all tests. For integer $l\ge0$, the Bessel expansion used is

```math
 J_l(z)=\sum_{k\ge0}\frac{(-1)^k(z/2)^{2k+l}}{k!(k+l)!}.
```

Use $k=0,\ldots,21$ and bound the decreasing tail by its first term in magnitude. The sine and integrated normal-density series have the same first-omitted-term rule at the truncations used in the code (degrees 39 for sine and 179 for the integral). The normal tail is $`1/2-(2\pi)^{-1/2}\int_0^z e^{-s^2/2}\,ds`$.

**Continuous calibration in §1.** Write $`S_0=2F(V,t_n(T))`$ and $`S_l=F(V+lH/n,t_n(T))+F(V-lH/n,t_n(T))`$ for $`l>0`$, averaged by band. The driven part is $`J_0^2 S_0/2+\sum_{l>0}J_l^2 S_l`$. With $z=nV_{\rm ac}/H$ its amplitude derivative is

```math
 \frac nH\sum_{l\ge0}J_l(z)J_{l+1}(z)(S_{l+1}-S_l),
```

by $`2J_l'=J_{l-1}-J_{l+1}`$ and $`J_0'=-J_1`$. The temperature derivative uses $\partial_t F=(u/\sinh u)^2,\ u=|V|/t$ at the corresponding shifted argument, including value 1 at zero. Both $F$ and this derivative increase with $t$, since $u\cosh u-\sinh u\ge0$ for $u\ge0$. Thus endpoints enclose each band average and derivative. For $`0<z/2<0.78`$, $J_0$ decreases and the others increase. Indeed the first two series terms lower-bound $J_{l-1}$ above the first-term upper bound on $J_{l+1}$ for $l\ge1$.

The calculation covers 18 driven temperature intervals of width 1 mK and 12 AC intervals of width 0.5 µV. For the subtracted DC derivative the entire cold interval suffices. Enclose these sums on each rectangle, then apply $C_c$ at both $c=0.30,0.464$. Affinity fills the entire $c$ interval. Conservative derivative lower bounds in order $T,V_{\rm ac},U$ are $(0.0817,0.0870,0.0716)$ and $(0.0305,0.0125,0.0192)$. For all sums truncating after $l=10$, the added $10^{-10}$ covers tails. Indeed $F\le |V|+t$ at its argument, so each shifted value is bounded by $600+190l$ in µV. Each omitted term, including after contrasts or differentiation, is bounded by $16(600+190(l+1))0.78^{2l}/(l!)^2$ using the series and the derivative formulas. From $l=11$ the bounds decrease by a factor below $0.01$. These estimates also justify differentiating the sums.

**Real-axis kernel in §2.** Euler's product for the Gamma ratio gives

```math
 K_t(x)=\prod_{k=0}^\infty
 \frac{1+y^2/(k+1/2)^2}{1+y^2/(k+2/3)^2}.
```

Indeed the squared modulus of the normalized Gamma function follows by taking absolute squares in Euler's limit
$`\Gamma(z)=\lim_{m\to\infty}m^z m!/[z(z+1)\cdots(z+m)]`$, and the half-integer product is the cosine product at imaginary argument. Thus $`K_t(1)>1`$.

Here are details of the accelerated product, to specify its error independently of floating-point special functions. Take $N=64,\ m=20,\ H_y(s)=\log(1+y^2/s^2)$, $a'=1/2,\ b'=2/3$. After the first $N$ factors the log tail equals

```math
 \sum_{k=1}^m\frac{\mathcal B_k(b')-\mathcal B_k(a')}{k!}\,
 H_y^{(k-1)}(N)+R,\qquad
 |R|\le\frac{32(m-2)!}{6^m N^{m-1}} .
```

Here $\mathcal B_k$ are Bernoulli polynomials. For clarity, the shifted summation formula for $`\sum_{j\ge0}H_y(N+j+a')`$ has integral $`\int_N^\infty H_y(s)\,ds`$ and boundary terms $`-\mathcal B_k(a')H_y^{(k-1)}(N)/k!`$. It follows by integrating against the unit jumps of the negative periodic sawtooth $`-\mathcal B_1(\{s-a'\})`$, then integrating by parts with $`\mathcal B_k'=k\mathcal B_{k-1}`$. The two integrals cancel. The periodic order- $m$ remainder kernel has supremum at most $4/(2\pi)^m$ after division by $m!$, since its nonzero Fourier coefficients have moduli $(2\pi|j|)^{-m}$ by the same integration by parts, with zero mean. For $p\ge1$,

```math
 H_y^{(p)}(s)=2(-1)^{p-1}(p-1)!\mathrm{Re}[(s+iy)^{-p}-s^{-p}].
```

Integrating $4(m-1)!/s^m$ bounds each remainder and gives the stated joint bound.

**Guarantees between grid nodes in §2.** Retain $|l|\le16$ and interpolate the two factors separately. For $K_t(x)$ use degree 18 on 19 equally spaced $t$ nodes. For $p_l(na)$ use degree 10 on 11 equally spaced $a$ nodes. These polynomials are used only with the following error bounds.

1. For complex $t$ within radius $1/2$ of any real $t_0\in[0.9,1.1]$, $\mathrm{Re}(t^2)\ge0.155$ by minimizing the quadratic on the disk. Each log factor of the product is the integral over $[k+1/2,k+2/3]$ of

```math
 \frac{2x^2}{s(x^2+(2\pi\cdot0.03)^2s^2t^2)}.
```

The integrals converge locally uniformly. Bounding by the same expression with $t^2=0.155$ and extending the union to $`[1/2,\infty)`$ bounds the modulus of $K_t$ by $`1+x^2/((0.03\pi)^2\,0.155)<300001`$ for $|x|\le20$.
2. On complex disks of radius 1 about real $a$, the Fourier representation in §3 gives $`|J_l(na)^2|\le e^{2n}<60`$.
3. For degree $m$, interval length $d$, disk radius $R$ and supremum $M$, Cauchy's derivative estimate and the real interpolation remainder give an error at most $M(m+1)!(d/(mR))^{m+1}$. Indeed the product of distances to the nodes in grid units is at most $(i+1)!(m-i)!\le(m+1)!$ between nodes $i,i+1$. This gives errors below $2\cdot10^{-9}$ and $3\cdot10^{-16}$, respectively.
4. For real $na\le1.854$, $p_l\le1/(l!)^2$ for $l\ge0$. The same integral bound with real $t\ge0.9$ bounds the omitted shapes by $10^6((l+4)/21)^2$ for $l\ge17$. The resulting tail bounds have successive ratio below $0.01$. With $`\|u\|_1,\|v\|_1<5`$ and $\sum p_l=1$, a filtered numerator error of $10^{-7}$ covers both interpolations and both tails. For the simple-pair converse the unfiltered numerator tail alone is below $10^{-18}$.
5. Transform each polynomial to Bernstein coefficients on the unit interval. Explicitly the $i$-th cardinal polynomial is the product over $k\ne i$ of $((m-k)u-k(1-u))/(i-k)$. Divide its homogeneous monomial coefficients by $\binom mj$ to get Bernstein coefficients. Form the tensor product for each sideband, sum, and add the uniform error intervals to every coefficient. Use the same degree in temperature for the denominator $K_t(1)-1$, constant in amplitude. Since the basis is nonnegative and sums to one and each denominator coefficient is strictly positive after padding, the ratio lies between the smallest and largest paired coefficient ratios. This follows by weighting the basis by the denominator coefficients. The same proof works after combining columns at fixed $s=4r^2$. Hence this is a continuous-box certificate, with no assumption about extrema occurring at sampled nodes.

## Scope

These results quantify what a single contact could reveal and what one published operating point permits under explicit error bounds. The source's qualitative few-percent statement does not supply that error budget, and no new device was measured. Experimental confirmation still requires a calibrated contact, a validated noise model and a scan that rejects **both** single-charge explanations at the same settings.
