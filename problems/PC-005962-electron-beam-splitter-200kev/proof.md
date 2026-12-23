# PC-5962 · 200 keV coherent two-port electron splitting

**Partial result.** At the integers nearest the first equal split, the nominal 1 nm carbon and gold models deliver **72.2645%** and **78.8473%** of incident flux to the selected orders. If exact equality is required and the only adjustment is to attenuate the brighter output, the best achievable totals over *all integer pass counts* are **72.2598%** and **77.1557%**. These are model predictions. A near-lossless 200 keV device and its mutual coherence remain to be demonstrated.

[Yang et al., Secs. III–IV and Fig. 4(a,b)](https://arxiv.org/pdf/1808.03363#page=18) already calculate both intensities against pass count. The contribution here is to resolve the two physical removal channels at fixed counts, quantify imbalance and its cost, and certify the optimum under the stated final attenuation constraint. The **67.7134%** ideal vacuum result for the symmetric first-order pair reproduces [J. F. M. van Rens (2019), p. 137](https://pure.tue.nl/ws/files/133422586/20190919_van_Rens.pdf#page=154). Section 5 gives a continuous global proof.

## 1. Pass sequence and a two-dimensional reduction

Use the [sinusoidal phase grating and aperture of Yang et al., Eqs. (9)–(16)](https://arxiv.org/pdf/1808.03363#page=11). The thickness is $t=1$ nm in both cases. Treat the stated parameters as fixed model inputs.

| Material at 200 keV | Phase amplitude $A$ | Inelastic mean free path $\lambda$ |
|---|---:|---:|
| Amorphous carbon | $0.020\pi$ | 160 nm |
| Gold | $0.058\pi$ | 84 nm |

A period- $p$ grating multiplies the wave by $`g(x)=\exp[i z\sin(2\pi x/p)]`$ with $z=A/2$. Fourier expansion gives $`S_{ji}=J_{j-i}(z)`$ in an output-row convention. Reversing the order convention changes the sign of the rotation below and preserves the intensities. Since $|g|=1$, $S$ is unitary on the full set of orders.

Start in order 0 with unit incident flux. On **every** pass scatter, apply scalar amplitude survival $\sqrt{u}$ where $u=e^{-t/\lambda}$, then project with $P$ onto orders $0,+1$, including at the final output. Assume perfect reimaging with no relative phase accumulation between passes. Yang's Eq. (15) writes the aperture on the right. For this input the selected amplitudes agree because $P(SP)^N|0\rangle=(PS)^N|0\rangle$. We explicitly count final rejected flux as aperture loss.

The entering state has support only in the selected orders. Write $a=J_0(z)$, $b=J_1(z)$, $d=a^2+b^2$, $r=ud$ and $\theta=\mathrm{atan2}(b,a)$. Since $`J_{-1}=-J_1`$, the retained amplitudes evolve under

```math
B=\sqrt{u}\begin{pmatrix}a&-b\\b&a\end{pmatrix}
  =\sqrt r\,R(\theta),\qquad B^\dagger B=rI .
```

This reduction is exact for the stated projector. It needs no diffraction-order cutoff. For pass count $N$ the unconditional port probabilities and their sum are

```math
\eta_0=r^N\cos^2(N\theta),\qquad
\eta_1=r^N\sin^2(N\theta),\qquad T_{\rm bs}=r^N .
```

The first continuous crossing is $`N_*=\pi/(4\theta)`$. The nearest integers are 50 and 17. Neither integer gives exact equality. Define the fractional imbalance $`\delta=|\eta_0-\eta_1|/T_{\rm bs}`$ and ideal conditional visibility $`V_0=2\sqrt{\eta_0\eta_1}/T_{\rm bs}=\sqrt{1-\delta^2}`$.

| Material | $`N_*`$ | $N$ | $\eta_0$ | $\eta_1$ | $T_{\rm bs}$ | $\delta$ | $V_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Carbon | 49.997944 | 50 | 0.361299224 | 0.361345907 | 0.722645131 | 0.000064600 | 0.999999998 |
| Gold | 17.235416 | 17 | 0.402694197 | 0.385778593 | 0.788472790 | 0.021453630 | 0.999769844 |

## 2. Removal probabilities per incident electron

Let $`F_k=\|\psi_k\|^2=r^k`$ be the flux **entering** pass $k+1$, with $F_0=1$. Scattering conserves $F_k$. Inelastic removal leaves $uF_k$ across all orders. The aperture then leaves $`F_{k+1}=d uF_k`$. The disjoint removal probabilities for that pass are therefore

```math
\ell_{{\rm inel},k}=(1-u)F_k,\qquad
\ell_{{\rm ap},k}=uF_k-F_{k+1}=u(1-d)F_k .
```

An electron removed at either step contributes zero flux to subsequent passes. Summing gives

```math
G_N=\sum_{k=0}^{N-1}r^k=\frac{1-r^N}{1-r},\quad
L_{\rm inel}=(1-u)G_N,\quad
L_{\rm ap}=u(1-d)G_N,\quad
L_{\rm inel}+L_{\rm ap}=1-T_{\rm bs}.
```

Here $`0<r<1`$. For a lossless pass one uses $G_N=N$.

| Material | $N$ | Inelastic | Aperture | Total removed | Retained |
|---|---:|---:|---:|---:|---:|
| Carbon | 50 | **0.266854** | **0.010501** | 0.277355 | 0.722645 |
| Gold | 17 | **0.180316** | **0.031211** | 0.211527 | 0.788473 |

The former allocation $(1-u^N,\ u^N-T_{\rm bs})$ sums to the correct total. Its first term describes a hypothetical run with every surviving electron exposed to all $N$ material passes and no intervening aperture. It overcounts inelastic removal by

```math
(1-u)\sum_{k=0}^{N-1}(u^k-r^k)>0
```

for these two cases, understating aperture removal by the same amount. The misallocation is 0.001530296 for carbon and 0.002900316 for gold. The verifier tests the individual channels even when their sum passes.

For comparison, removing the aperture entirely gives the phase $Nz$ because successive transmissions multiply. With attenuation disabled the final fraction outside $0,+1$ is $`1-J_0(Nz)^2-J_1(Nz)^2`$, namely 0.455925 for carbon and 0.446906 for gold. This population can diffract back during a run without filtering. It is distinct from the cumulative removal in the table.

## 3. Comparison with the published curves

[Yang et al., Fig. 4(a,b), p. 18, and Sec. IV, p. 16](https://arxiv.org/pdf/1808.03363#page=18) give simulated direct and diffracted intensities versus pass count with inelastic attenuation. The table compares the **same horizontal coordinate in each panel**. The graphical readings are approximate. The model column uses the printed parameters without fitting.

| Panel and count | Figure $`(I_0,I_{+1})`$, approximate | Figure sum, approximate | This calculation $`(\eta_0,\eta_1)`$ | Calculated sum |
|---|---:|---:|---:|---:|
| (a) carbon, 50 | (0.34, 0.39) | 0.73 | (0.3613, 0.3613) | 0.7226 |
| (b) gold, 17 | (0.41, 0.39) | 0.80 | (0.4027, 0.3858) | 0.7885 |

To reproduce the reading, extract the 996 × 827 raster on PDF page 18. With zero-based pixel coordinates from the top left, the 40 and 60 ticks in (a) lie near columns 255.5 and 338.5. The 10 and 20 ticks in (b) lie near 675.5 and 789.5. Linear interpolation gives columns 297 and 755. The blue and red lines are near rows (233, 224) and (221, 224), respectively. The 1 and 0.5 ticks near rows 116.5 and 204.5 give $I\simeq(292.5-y)/176$. A two-pixel reading change is about 0.011 in intensity. The sums are close, but the carbon curves cross around pass 48 on the plot, earlier than the nominal 49.998. At 50 the individual carbon intensities differ from the calculation by roughly 0.02–0.03. The plot supplies no basis to assign a cause or claim numerical identity.

**Switching is a different operating point.** Yang et al. quote about **55% for carbon and 63% for gold** at the switch, when the direct beam is nearly extinguished and the surviving flux is transferred almost entirely to $+1$. Taking the integer nearest $\pi/(2\theta)$ here gives $\eta_1=0.522216$ at 100 passes and $0.621403$ at 34 passes. These are our nominal predictions. The quoted switch percentages are neither matched-count baselines nor improvements to subtract from the earlier two-port sums.

At the near-balanced integers, gold retains 0.065828 more of the incident flux. The reduction of 0.086538 in inelastic removal outweighs the additional 0.020710 lost at the aperture. This comparison concerns the two specified designs with different pass counts. It does not establish an intrinsic advantage for gold at fixed thickness traversed or fixed phase per pass.

## 4. Exact balance using a final attenuator

Suppose the grating and pass sequence are fixed as above and one may independently attenuate the two output intensities, without mixing orders or adding flux. Each surviving port at exact balance is bounded by the smaller original probability. Leaving that port unchanged and attenuating the brighter one attains the bound. Thus

```math
T_{\rm eq}(N)=2\min(\eta_0,\eta_1)
=r^N(1-|\cos(2N\theta)|).
```

The extra removal is $`|\eta_0-\eta_1|`$. It occurs **after** the budget in Section 2. For these two parameter sets, the following finite checks plus a geometric tail bound certify the global maximum over integers $N\ge0$.

| Material | Maximizing $N$ | Extra removal | $T_{\rm eq}$ | Upper bound at other scanned counts | Upper bound on all later counts |
|---|---:|---:|---:|---:|---:|
| Carbon | 50 | 0.000046683 | 0.722598449 | 0.704555 for $0\le N\le51$, $N\ne50$ | 0.713317 for $N\ge52$ |
| Gold | 17 | 0.016915603 | 0.771557187 | 0.723391 for $0\le N\le18$, $N\ne17$ | 0.766733 for $N\ge19$ |

For the finite ranges the verifier starts with $`(X_0,Y_0)=(1,0)`$ and iterates $(X,Y)\mapsto(aX-bY,bX+aY)$ using rational intervals. The probabilities are $`u^N(X_N^2,Y_N^2)`$. At every competing count the upper endpoint of the equalized sum is strictly below the lower endpoint at the claimed optimum. Beyond the scan use $T_{\rm eq}(N)\le r^N\le r^{52}$ for carbon or $r^{19}$ for gold. This proof allows no change of grating strength, inter-pass phase, coherent output mixer or recycling of blocked orders. Exact balance by this method reduces gold's advantage to about 4.90 percentage points.

## 5. Vacuum Raman–Nath limit for the symmetric first orders

**Reproduced result.** J. F. M. van Rens, [*Ultrafast transmission electron microscopy using resonant microwave deflection cavities* (TU/e, 2019), printed p. 137, Eqs. (10.29)–(10.30) and following text](https://pure.tue.nl/ws/files/133422586/20190919_van_Rens.pdf#page=154), gives the resolved-order weights $J_n^2(\beta)$ and relates the available modulation to the maximum phase change by $`\beta_{\max}=\Delta\phi_{\max}/2`$. The text identifies the ideal constant $\beta\simeq1.84$ with about 34% in each first order. The achievable modulation of a particular laser and the mathematical maximizer $`\beta_*`$ are separate quantities.

For one sinusoidal phase interaction, uniform modulation and well-separated orders, $`J_{-1}=-J_1`$ makes the $-1,+1$ pair balanced whenever populated. Its incident-flux throughput is $H(x)=2J_1(x)^2$ with $x=\beta\ge0$. We prove the optimum without imposing an upper cutoff on $x$.

### First stationary point

Put $y(x)=J_1(x)$. The convergent series and its differential equation are

```math
y(x)=\sum_{k=0}^{\infty}\frac{(-1)^k(x/2)^{2k+1}}{k!(k+1)!},
\qquad (xy')'=(1/x-x)y .
```

The equation follows by differentiating the series. For $`0<x\le2`$ the alternating terms decrease and $`y(x)\ge x/2-x^3/16>0`$. Since $xy'\to0$ at the origin, $xy'$ increases strictly on $(0,1)$ and decreases strictly on $(1,2)$. The rational series bounds in Section 7 give

```math
l=1.84118378134065930,\qquad h=1.84118378134065931,
\qquad y'(l)>0>y'(h).
```

Thus the first zero $`\beta_*`$ of $y'$ is unique in $(1,2)$ and lies in $(l,h)$. The function $H$ increases up to this point, starting at zero.

### Why every later peak is smaller

For $`x>1`$ set $`q(x)=1-x^{-2}>0`$ and $E(x)=y(x)^2+y'(x)^2/q(x)$. Substitute $y''=-y'/x-qy$ to obtain

```math
E'(x)=-\left(\frac{2}{xq}+\frac{q'}{q^2}\right)y'^2
      =-\frac{2y'^2}{xq^2}\le0 .
```

The derivative $y'$ cannot vanish identically on an interval because $y$ is analytic and nonconstant. Consequently $E$ decreases strictly between any two distinct arguments above 1. At $`\beta_*`$ we have $E=y^2$. For every $`x>\beta_*`$,

```math
y(x)^2\le E(x)<E(\beta_*)=y(\beta_*)^2 .
```

This proves the unique global maximum on the entire half-line. Bounding the series on $[l,h]$ gives, rounded to 15 decimal places,

```math
\eta_{-1}=\eta_{+1}\simeq0.338567139228272,\qquad
\max_{\beta\ge0}2J_1(\beta)^2\simeq0.677134278456545 .
```

The remaining 0.322865721543455 occupies order 0 and orders with $|n|\ge2$. It is rejected by selecting only the two first orders. There is no absorptive loss in this ideal phase model. The bound applies specifically to the single-interaction Raman–Nath pair. It leaves open other optical couplers.

## 6. What an experiment would test

For $K=200$ keV, $m_ec^2=510.99895$ keV and $hc=1.239841984\times10^{-9}$ keV m, the Lorentz factor is $1+K/(m_ec^2)=1.391390237$, $v/c=0.695314471$ and $pc=\sqrt{K(K+2m_ec^2)}=494.367859$ keV. The de Broglie wavelength is 2.507934 pm. A 1030 nm standing wave has adjacent transverse momentum spacing $2\hbar k$, giving small-angle spacing $`2\lambda_e/\lambda_{\rm opt}\simeq4.869775`$ microradians. The two symmetric first orders are twice this far apart. Resolving them also requires suitable angular spread and detector response.

[Moriová et al.](https://arxiv.org/abs/2511.14508) report coherent Kapitza–Dirac oscillations with 20 and 30 keV electrons. [Kruit et al., pp. 15–16](https://arxiv.org/pdf/1510.05946#page=15) distinguish diffractive scattering from ideal Bragg coupling. In a lossless two-state Bragg model the populations can be $\cos^2\alpha,\sin^2\alpha$, so $\alpha=\pi/4$ gives unit total throughput and perfect balance. Applying that model at 200 keV still requires evidence for the interaction length and strength, angular acceptance, beam overlap, isolation of two modes and optical collection efficiency. None of these idealizations certifies a near-unity device.

For the two-path application discussed by [Even-Haim et al.](https://arxiv.org/abs/2507.09243), measure the separated port fluxes relative to incident flux, then scan a relative phase $\phi$ at a calibrated lossless 50/50 recombiner. With a complex mutual-coherence and overlap factor $\gamma$, the output probabilities are

```math
I_\pm(\phi)=\tfrac12[T_{\rm bs}\pm2|\gamma|\sqrt{\eta_0\eta_1}
\cos(\phi+\phi_0)],\qquad V=|\gamma|V_0 .
```

The sum measures throughput and the contrast divided by $V_0$ estimates $|\gamma|$. High $V_0$ alone only establishes that balance permits high contrast. Independent Gaussian phase fluctuations of standard deviation $\sigma$ multiply contrast by $e^{-\sigma^2/2}$. With otherwise perfect overlap and the untrimmed ports, the cutoff for $`V>V_{\rm target}`$ is $`\sigma<\sqrt{2\log(V_0/V_{\rm target})}`$. The cutoffs for 0.90 and 0.99 are approximately 0.459044 and 0.141777 rad for carbon, 0.458542 and 0.140144 rad for gold.

## 7. Numerical certificates and controls

[verify_all.py](verify_all.py) evaluates the retained amplitudes and sums both flux drops pass by pass. Independently it encloses the rotation coefficients, the geometric sums and the finite exact-balance comparison with rational arithmetic. It checks that the certified intervals lie strictly inside the rounding bins for the two probabilities, throughput and each physical loss at 12 decimal places, and for each loss at six places. The numerical propagation must agree with these intervals within $2\times10^{-13}$ in absolute probability.

For reproducibility, let $S_m$ be the partial sum through index $m$ starting at zero. The verifier uses $`S_{15}\le S\le S_{14}`$ for each alternating series below, evaluating each signed term over the full rational input interval. Each tail is decreasing in absolute term size at these indices.

* Use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with the arctangent power series, and the exponential series at $-1/\lambda$ with lengths in nm. For the identity, the tangent double-angle formula gives $\tan(4\arctan(1/5))=120/119$. Subtracting $\arctan(1/239)$ gives tangent 1 and the angle is in $(0,\pi/2)$.
* For $J_m(x)$, $m=0,1$, the unsigned term is $`(x/2)^{2k+m}/[k!(k+m)!]`$. Its ratio to the preceding term for $k\ge1$ is $`x^2/[4k(k+m)]\le1`$ on $[0,2]$. For $J_1'$ the differentiated term has an extra factor $(2k+1)/x$. The ratio from $k$ to $k+1$ is at most $`(2k+3)/[(2k+1)(k+1)(k+2)]<1`$ for $k\ge1$. This controls the tail even if the first terms grow.
* For the material recurrence the verifier rounds the enclosures for $a,b,u$ outwards to multiples of $10^{-20}$ and then uses exact interval operations. The geometric sum increases with $r\ge0$, so the two endpoint evaluations bound it. For the optical maximum the verifier bounds $J_1'$ at both endpoints and $J_1$ throughout the bracket without decimal truncation.

The three failing controls substitute the former attenuation-only split, demand 99% gold throughput, and treat the old grid point 1.8412 as the exact maximizer. See [README.md](README.md) for commands and [verification_output.txt](verification_output.txt) for the deterministic positive run.
