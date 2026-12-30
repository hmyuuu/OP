# When does nuclear relaxation predict the superconducting dome in UGe₂ and URhGe?

**PC-7614 (PC-007614) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A large nuclear relaxation signal can reflect a strong interaction, a slow one, or both. I use the shape of the superconducting transition to constrain this ambiguity. In UGe₂ the four pressure points in a single zero-field $^{73}$Ge study give two different tests. On the high-pressure side of the maximum, $1/(T_1T)$ increases as the transition temperature falls. On the low-pressure side the transition disappears too quickly for an entire class of single-channel models, even allowing the pairing energy to soften. The latter test uses only the first three pressures. It follows from a concavity property of the inverse effective coupling that I prove for a continuum of overdamped three-dimensional $p$-wave models including mass renormalization. An explicit model fits all four constraints after a large background subtraction and predicts an independently testable change in fluctuation energy.

In URhGe I use undoped $^{73}$Ge data and an orbital interpolation to predict transition temperatures from the two relaxation channels separately. Neither simple extrapolation matches the whole dome. In a specified range of registration and orbital parameters, the steep longitudinal echo change between 11 and 11.5 T alone requires a constant effective cutoff below 1.32 K if the coupling is proportional to the corrected echo rate. This is a constraint on the conversion from nuclear noise to pairing. It leaves room for longitudinal pairing.

## 1. What is being tested?

Throughout, energies are in kelvin. The starting point is the single equal-spin channel approximation in [the UCoGe comparison, Sec. IV](https://arxiv.org/pdf/2109.14426#page=5),

$$
T_*=\Omega \exp(-F),\qquad F=1/g_{\rm eff}.
$$

$T_*$ is the transition without external orbital suppression. The model can include a normal self-energy through $F=(1+\lambda_Z)/\lambda_p$. In zero applied field I set $T_c=T_*$, absorbing any pressure-independent reductions in the phenomenological model. Changes in internal induction, pair breaking or volume selection could violate this identification. The cutoff $\Omega$ includes numerical prefactors. I keep the exponential rather than expand around a reference state far from the dome.

For an approximately diagonal hyperfine tensor in a strong quantizing field along $n$, the two magnetic observables have the schematic forms

$$
 X=\frac1{T_1T}\ \propto\
 \sum_{q,i\perp n}|A_i(q)|^2\frac{\chi_i''(q,\omega_N)}{\omega_N},
\qquad
 W=\frac{1/T_2-1/(2T_1)}{T}\ \propto\
 \sum_q |A_n(q)|^2 \lim_{\omega\to0}\frac{\chi_n''(q,\omega)}{\omega}.
$$

Here $T$ is the probe temperature. The echo expression uses the decomposition in [the undoped URhGe study, Eqs. (1)–(3)](https://arxiv.org/pdf/1503.04520#page=6). For a real echo, pulse timing, multiple nuclear levels, domain dynamics, nonmagnetic dephasing and line overlap can matter. I use $W$ as an operational proxy. For $\chi^R=\chi_0/(1-i\omega/\Gamma)$ the nuclear limit gives $\chi_0/\Gamma$. The odd pairing projection samples a signed momentum integral of the response. Even at fixed $q$, multiplying $\chi_0$ and $\Gamma$ by the same positive number leaves the nuclear limit unchanged. Thus transferring the UCoGe proportionality requires a physical hypothesis. Sections 3–5 test one such hypothesis and Section 6 tests two others.

**Polarization.** In URhGe with $H\parallel b$, $X$ samples $a,c$ hyperfine noise, usually assigned mostly to $c$ because of the hard $a$ axis. $W$ samples $b$ noise. Longitudinal relative to the electronic moment changes from roughly $c$ to $b$ as the moment rotates. Projecting a diagonal fluctuation tensor on a moment tilted by $\phi$ from $c$ gives weights $\cos^2\phi,\sin^2\phi$. The two *nuclear* channels do not rotate in this way. Neither pure proxy can be assumed throughout.

In UGe₂ the easy axis and internal field are approximately along $a$. Under the Zeeman-dominant interpretation in [JPSJ 90, 073707, Figs. 2–4 and note 42](https://da.lib.kobe-u.ac.jp/da/kernel/0100481848/0100481848.pdf#page=3), the echo is the more direct longitudinal probe. $X$ is mainly transverse, with quadrupole and site complications. The older zero-field experiment below uses overlapping lines. Its $X$ is also a plausible density-of-states indicator. A successful $X$ model would need either leakage of the relevant mode into this observable or common pressure evolution of separate modes. Failure of such a model has no implication that the $a$-polarized fluctuations disappear.

## 2. A pressure comparison with consistent transition criteria

I use [cond-mat/0412311, Figs. 3–9, especially Fig. 8 on PDF page 7](https://arxiv.org/pdf/cond-mat/0412311#page=7) for both the rate and the transition. The study reports the three detected onsets with ±0.05 K and no confirmed onset at 0.95 GPa down to about 50 mK. I encode the latter as $T_0\le0.05$ K, conditional on a detectable transition of the same kind. Subscripts 0 through 3 below label pressures in increasing order. $T_i$ in this indexing denotes a **superconducting temperature**, distinct from the nuclear relaxation times in $X,W$.

**Table 1. Normal-state rates and superconducting onsets in UGe₂**

| $i$ | GPa | principal assignment of observed line | points | mean $R=X$ | full graphical range | $T_i$ in K |
|---|---:|---|---:|---:|---:|---:|
| 0 | 0.95 | FM2 | 4 | 0.12474 | 0.1021–0.1443 | ≤0.05 |
| 1 | 1.15 | FM2 dominated | 3 | 0.15097 | 0.1319–0.1715 | 0.30–0.40 |
| 2 | 1.20 | FM1-like recovery | 5 | 0.50251 | 0.4348–0.5568 | 0.65–0.75 |
| 3 | 1.30 | FM1 | 5 | 0.73480 | 0.6381–0.8204 | 0.50–0.60 |

Rates are in $\mathrm{s}^{-1}\mathrm{K}^{-1}$. I use all main-panel marker centers between 0.76 and 2.25 K. This window is above the highest onset band, includes the low-temperature plateau near 1 K and avoids the strong upturn of the 1.15 GPa curve around 3 K. Each marker counts once, with a geometric mean per pressure on the logarithmic plot. This is one defined estimator. Averages over other temperatures or a different line selection need separate checks.

**How to reproduce the digitization.** Use the decompressed page drawing commands before the common factor 0.1. The pressures in table order are open up-triangle, open circle, open square, filled down-triangle. Do not include the inset, legend, arrows or model curves. With the axis crossing 1 K at $x=1885.36$, I use $(x-1885.36)/497.44$ for $\log_{10}(T/\mathrm K)$, using the lower decades for spacing. The vertical 0.1, 1 and 10 ticks lie at 5788.00, 6564.34 and 7340.69. I use $(y-6564.34)/776.34$ for $\log_{10}R$. `GEO` in the verifier contains the complete selected coordinates. Center means the midpoint of vertical extent, including for triangles. The full range takes extrema over markers, allowing the whole symbol height and another three drawing units in each direction (circle half-height 18.41). It is a graphical envelope. It supplies no sampling confidence level.

For a second, different robustness test allow **independent errors** $|\log(R_i/\bar R_i)|\le e$ around the tabulated means. Moving every point within its graphic envelope changes the corresponding log mean by at most 0.07853. Deleting any one point per pressure with all remaining centers fixed costs at most 0.04046. Thus $e=0.08$ covers each operation separately. It does not cover arbitrary changes of protocol, pressure calibration or an unknown line mixture. In particular the low-pressure full ranges overlap.

At 1.15 and 1.20 GPa the reported FM2 to FM1 intensity fractions are approximately 50 to 50 and 20 to 80, respectively, with pressure spread about 0.03–0.04 GPa. Intensity fractions are not recovery weights. The selected 7.75 MHz peak favors FM2 at 1.15 GPa, where the resistive transition is substantially higher. At 1.20 GPa the recovery resembles that of FM1, and the paper reports a common onset across frequencies. At 1.30 GPa the measurement is on the FM1 peak. The comparison concerns the published **line-selected** onsets, without mixing these with resistive values or with PM relaxation at 1.5 GPa. The later [phase-separated measurements, Fig. 4](https://arxiv.org/pdf/cond-mat/0508731#page=3) reinforce that precaution. A constant conversion across the first-order transition is explicitly on trial.

## 3. A shape test with no fitted coupling or cutoff amplitude

Write $S=R-b>0$ for the signal after subtracting a common background $b\ge0$. Consider

$$
 T(S)=\Omega(S)\exp[-F(S^{-\alpha})],\qquad
 F>0\ \text{increasing and concave},\qquad
 m\le -\frac{d\log\Omega}{d\log S}\le B,\quad 0\le m\le B.
 \tag{1}
$$

Only secants on the sampled interval are needed. A fixed unit for $S$ is implicit. For $\alpha=1$ this includes $g\propto S^p$ for $0<p\le1$, and a constant additive term in $1/g$. Section 4 establishes the property directly for a momentum integral.

### 3.1 The high-pressure side requires a falling cutoff

Even allowing arbitrary point selection in the full graphical ranges, $R_3/R_2>1.146$ while $T_3/T_2\le 12/13$. Thus no single nondecreasing map from this measured $R$ to $T$ works. This includes any common monotone density-of-states rescaling. With (1), $b=0$, $\alpha=1$ and $S_1<S_2<S_3$, set $F_i=F(1/S_i)$. Concavity gives

$$
 F_2-F_3\ge Q(F_1-F_2),\qquad
 Q=\frac{1-S_2/S_3}{S_2/S_1-1}.
$$

Since $F_1-F_2\ge\log(T_2/T_1)$, one needs

$$
 \frac{\Omega_2}{\Omega_3}\ge
 \frac{T_2}{T_3}\left(\frac{T_2}{T_1}\right)^Q .
 \tag{2}
$$

The bound is 1.3983 at central values and exceeds 1.1196 even with $e=0.08$ and the full transition bands. To minimize $Q$ take rates 1 and 3 low and rate 2 high. This is stronger than just requiring $\Omega_2/\Omega_3\ge T_2/T_3$.

### 3.2 A second obstruction on the rising side

Return to arbitrary $\alpha>0$ in (1) and write $F_i=F(S_i^{-\alpha})$. Let $x=\log(S_1/S_0)>0$, $y=\log(S_2/S_1)>0$, $L=\log(0.75/0.30)=\log(2.5)$. Concavity now puts an **upper** bound on the rise. The slope of $F$ over the larger inverse arguments is no greater than that over the smaller ones. Hence

$$
\begin{aligned}
 \log(T_1/T_0)
 &\le F_0-F_1-mx\\
 &\le \frac{e^{\alpha x}-1}{1-e^{-\alpha y}}(F_1-F_2)-mx\\
 &\le M(x,y)=\frac{e^{\alpha x}-1}{1-e^{-\alpha y}}(L+By)-mx .
\end{aligned} \tag{3}
$$

The data require at least $\log6=1.791759\ldots$. This uses the maximum possible $T_2/T_1$ and minimum possible $T_1/T_0$, jointly attainable at $T_1=0.30$ K. The bound is sharp for these three points within (1) with fixed rates. Take affine $F$ with slope fixed by $F_1-F_2=L+By$, a sufficiently large intercept, cutoff slopes $-m,-B$ on the two consecutive intervals and normalize to $T_1=0.30$. Smooth cutoffs can approach the corner. The fourth point and microscopic constraints can only restrict this construction further.

For $\alpha=1,m=0,B=3/2$ and no subtraction the result is

| log error $e$ | worst $M$ | lower bound on $T_0$ (K) | necessary $B$ if freed | necessary $b$ if $B=3/2$ |
|---:|---:|---:|---:|---:|
| 0 | 0.81753 | 0.13245 | >4.19 | >0.06372 |
| 0.05 | 1.31244 | 0.08074 | >2.32 | >0.02985 |
| 0.08 | 1.63404 | 0.05854 | >1.71 | >0.00955 |

The last two columns relax one assumption at a time. Background units are those of $R$. For the means the minimum subtraction from this test alone is about **51% of the 0.95 GPa rate**. The no-subtraction inequality ceases to exclude between $e=0.094$ and $0.095$. A detection floor worse than the bound would likewise weaken the result.

**Extremization.** Put $u=S_0,s=S_1,w=S_2$. At $\alpha=1,m=0$, maximize $(s/u-1)(L+B\log(w/s))/(1-s/w)$. Decrease $u$. Increasing $s$ raises the rational prefactor with log derivative in $\log s$ equal to $s/(s-u)+s/(w-s)$. The loss from the log factor is at most $1/\log(w/s)$, smaller since $1+t/(1-t)>1/\log(1/t)$ for $0<t<1$. For fixed $u,s$ the derivative in $y$ has sign $B(e^y-1-y)-L$, so the maximum is at an endpoint. Thus use the low allowed $R_0$, high $R_1$ and both endpoints for $R_2$. A growing common subtraction raises the prefactor through $(R_2-b)/(R_0-b)$ and increases $y$. This proves the threshold brackets by monotonicity. The test excludes smaller $B$ as well. No grid over couplings is involved.

## 4. Why the shape restriction applies to an odd pairing channel

Consider a spherical sheet, one overdamped magnetic polarization, constant hyperfine form factor, and fixed stiffness, damping amplitude and electronic vertices. Put $k=q/(2k_F)$ and integrate to $k=1$ for both experiments in the model. Take

$$
 \chi^R(k,\omega)=\frac{\chi_*}{r+k^2-i\omega/(\Gamma_* k^p)},\qquad
 0\le p\le1,\quad r>0 .
$$

The rates are taken in the low-frequency limit. Here $p=1$ represents Landau damping and $p=0$ local relaxation. This range is a sensitivity analysis. Experiments on UGe₂ motivate caution about assuming a single damping law, including [neutron evidence for nonconserved magnetization](https://pubmed.ncbi.nlm.nih.gov/14683387/) and [evidence for two fluctuation regimes](https://arxiv.org/abs/1801.10278). Neither fixes this model at the pressures and temperatures of Table 1.

For $t=k^2$ and $\nu=(1-p)/2$, the three-dimensional nuclear integral is

$$
 S=K\int_0^1 \frac{t^\nu}{(r+t)^2}\,dt,\qquad K>0 .
 \tag{4}
$$

Indeed the radial measure gives $k^{2-p}dk$, and the factor $1/2$ is included in $K$. The integrand at zero frequency dominates the positive finite-frequency quotient and is integrable for $r>0$. On the Fermi surface $z=\cos\theta=1-2t$ with uniform measure $dt$. Use the direct exchange kernel $[2(r+t)]^{-1}$ with the overall scale absorbed into couplings. Its angular average and first odd projection are

$$
 L_r=\tfrac12\log[(1+r)/r],\qquad
 G_r=\int_0^1\frac{1-2t}{2(r+t)}dt=(1+2r)L_r-1.
$$

Antisymmetrizing doubles the odd integral up to normalization. A momentum-independent interaction drops out. The normal and anomalous channels give the following concrete model,

$$
 F=\frac{c+dL_r}{G_r},\qquad c>0,\quad d\ge0,\qquad
 \Omega=\Omega_* r^{\,1+p/2}. \tag{5}
$$

For $\lambda_p=g_pG_r$ and $\lambda_Z=g_ZL_r$ this corresponds to $c=1/g_p,d=g_Z/g_p$. The cutoff uses the relaxation energy at $k=\sqrt r$ with the factor two absorbed. The scale law is a hypothesis, most natural inside the momentum cutoff. It is not an Eliashberg solution. The following inequalities hold for its mathematical extension to all $r>0$.

### Lemma 1. Mass renormalization preserves the concavity

Set $s=(1+2r)^2=1+4r(r+1)$, $h=\sqrt{s}$. Elementary integration gives

$$
 G_r=\int_0^1 \frac{v^2}{s-v^2}dv>0,\qquad
 \frac{L_r}{G_r}=\frac{1+A(s)}{\sqrt{s}},\qquad A=1/G_r .
$$

$A'>0$ and $A''\le0$ by differentiating under the integral. In detail, $(G')^2\le GG''/2$ by Cauchy–Schwarz with measure $v^2dv$. Furthermore

$$
 \frac{sA'}{A}=
 s\frac{\int_0^1 v^2/(s-v^2)^2\,dv}{\int_0^1 v^2/(s-v^2)\,dv}
 \ge s\int_0^1\frac{dv}{s-v^2}=1+G_r.
$$

The inequality is nonnegative covariance of $v^2/(s-v^2)$ and $1/(s-v^2)$ under the uniform measure, equivalently the integral of paired differences with the same sign. Hence $sA'\ge A+1$. The derivative of $(1+A)/\sqrt{s}$ is positive and its second derivative has the sign of
$s^2A''-sA'+3(1+A)/4<0$. Thus $F$ is increasing and concave in $x_r=r(r+1)$, including for $d>0$.

### Lemma 2. Changing the damping exponent

Set $\alpha=1/(1-\nu)=2/(1+p)$. Then $Y=S^{-\alpha}$ is increasing and convex in $x_r$. To see this, substitute $u=t(1+r)/(r+t)$ into (4), giving

$$
 S=KJ/x_r,\qquad
 J=\int_0^1 t(u)^\nu du,\qquad t(u)=\frac{ru}{1+r-u}.
$$

Use a dot for $d/d\log x_r$. At fixed $u\in(0,1)$ the log derivative of the integrand is

$$
 a(u)=\nu\,\frac{1+r}{1+2r}\,\frac{1-u}{1+r-u}.
$$

It decreases weakly with $r$ and lies in $[0,\nu]$. With expectations weighted by $t^\nu/J$ let $e_J=\dot J/J=E[a]$. Differentiation on any compact positive $r$ interval gives
$\dot e_J=E[\dot a]+\mathrm{Var}(a)\le e_J(\nu-e_J)$.
The log slope $z=\dot Y/Y=\alpha(1-e_J)\ge1$ is positive. Therefore

$$
 \frac{d\log(dY/dx_r)}{d\log x_r}
 = z-1-\frac{\dot e_J}{1-e_J}
 \ge (\nu-e_J)\left(\alpha-\frac{e_J}{1-e_J}\right)\ge0,
$$

using $\nu\le1/2$. This includes constant $J$ at $\nu=0$. The inverse $x_r(Y)$ is increasing and concave. Composition with Lemma 1 proves the required shape in (1).

The same substitution bounds $-d\log S/d\log r=(1-e_J)(1+2r)/(1+r)$ between $1-\nu$ and 2. Thus (5) allows

$$
 m=\tfrac14+\frac1{2\alpha},\qquad B=1+\frac{\alpha}{2}.
 \tag{6}
$$

These bounds are conservative. At $p=1$, (4) gives $S=K/[r(1+r)]$ exactly, $m=3/4$, $B=3/2$.

### Consequence for all coupling amplitudes

At $b=0$ apply (3) and (6). The following bounds use the three lower pressures only. The last column brackets the log error where the *bound* reaches $\log 6$. Beyond it this inequality alone is inconclusive.

| range of $p$ | largest $\alpha$ | upper $M$ at means | implied $T_0$ floor in K | log error crossing |
|---|---:|---:|---:|---:|
| 1 | 1 | 0.67441 | 0.15283 | 0.1219–0.1220 |
| 3/5 to 1 | 1.25 | 0.87043 | 0.12563 | 0.0790–0.0791 |
| 1/3 to 1 | 1.5 | 1.08718 | 0.10114 | 0.0489–0.0490 |
| 1/7 to 1 | 1.75 | 1.32960 | 0.07937 | 0.0265–0.0266 |
| 0 to 1 | 2 | 1.60123 | 0.06049 | 0.0091–0.0092 |

For completeness the maximization here is also analytic. For $x,y>0$ the ratio in (3) increases with $\alpha$ since its log derivative is $x/(1-e^{-\alpha x})-y/(e^{\alpha y}-1)>0$. $B$ increases and $m$ decreases. For $e\le0.122$ the allowed $y$ exceeds 0.958. If $x\le0$, the maximal log rise is at most $2(2e-\log(\bar R_1/\bar R_0))<\log6$ by monotonicity of $F$ and the cutoff bound. For $x>0$, increase $x$ by lowering rate 0, since $\partial_x M>0$ by $\alpha L>m$. To increase rate 1, differentiate in the direction $(1,-1)$. Put $N=e^{\alpha x}-1,D=1-e^{-\alpha y},J_0=L+By$. The derivative is
$[\alpha J_0+N(\alpha J_0-B)]/D+N J_0\alpha e^{-\alpha y}/D^2-m>0$, as $\alpha J_0>B$. Finally $\partial_y M>0$ since $e^{\alpha y}-1-\alpha y>\alpha L/B$. This follows already at $y=0.958,\alpha=1,B=1.5$, and $(e^{\alpha y}-1-\alpha y)/\alpha$ increases with $\alpha$. Consequently the worst ordered triple uses low, high, high rates, giving $x=\log(\bar R_1/\bar R_0)+2e$, $y=\log(\bar R_2/\bar R_1)$. The table needs no discretization of $r,K,c,d,\Omega_*$ or $p$.

The distinction between the rows matters. The Landau result covers the entire symbol displacement test. The result for the full damping family at the means is sensitive even to small changes of the estimator. Neither applies to temperature-dependent backgrounds, discontinuous vertices, separate phase laws or relaxation from a second polarization with an independent pressure dependence.

## 5. A constructive alternative in UGe₂ and tests of it

### 5.1 A numerical witness with a large background

The obstruction has a physical way out. Keep (4)–(5) with $p=1$ and let most of the low-pressure rate be unrelated to the pairing mode. One choice at the tabulated means is

$$
 b=0.100,\quad K=0.020\quad(\mathrm{s}^{-1}\mathrm{K}^{-1}),\qquad
 c=0.36,\quad d=1,\quad \Omega_*=1100\ \mathrm K .
$$

Use $r=(\sqrt{1+4K/(R-b)}-1)/2$. All other quantities are fixed. These parameters were selected with knowledge of all the data. A way to find such choices is to scan $b,K$, solve the two linear equations in $\log\Omega_*,c$ from pressures 1 and 2 at $d=1$, and check the remaining bands. I give the actual rounded witness so that no search is necessary for verification.

| GPa | $r$ | $G_r$ | $F$ | $\Omega$ (K) | $T_c$ (K) |
|---:|---:|---:|---:|---:|---:|
| 0.95 | 0.5288 | 0.0922 | 9.661 | 423.0 | 0.02694 |
| 1.15 | 0.3015 | 0.1722 | 6.337 | 182.1 | 0.32215 |
| 1.20 | 0.04744 | 0.6941 | 2.748 | 11.37 | 0.72820 |
| 1.30 | 0.03057 | 0.8664 | 2.446 | 5.88 | 0.50968 |

Here the odd projection and effective coupling still grow past the maximum. The falling energy scale wins. From 1.20 to 1.30 GPa the same-mode static $q=0$ susceptibility would rise by a factor 1.552, the characteristic energy would fall to 0.517 of its original value, and the background-subtracted rate would rise by a factor 1.577. These are tests for a polarization-resolved measurement at matched pressures. A magnetization-based [spin fluctuation analysis](https://pubmed.ncbi.nlm.nih.gov/30576177/) already found a maximum of a spectral width at the boundary. Its width parameter cannot be equated to $\Omega$ here without a conversion.

This is a feasibility example with four adjusted constants for three detections and a limit. The implied 423 K low-pressure scale, strong normal enhancement, background of 80% at the first pressure, and use of a mainly transverse probe all need outside checks. Changing the 1.15 GPa rate alone by −5% or +5% at fixed parameters gives 0.218 or 0.425 K, both outside its band. The fit is fragile. No inference of a unique mode or background is warranted.

### 5.2 A quantitative test for the longitudinal interpretation

The [2021 zero-field echo data, Fig. 4](https://da.lib.kobe-u.ac.jp/da/kernel/0100481848/0100481848.pdf#page=5) at about 1.6 K show an asymmetric longitudinal enhancement near the maximum, especially on the FM1 side. This is qualitatively different from the $X$ ordering. The paper cannot uniquely assign the largest echo decay to a magnetic phase. I use its textual site information only. I could not reliably extract phase-matched numerical echo values at the three detected pressures.

A matched measurement could avoid an absolute echo calibration. Suppose $g=g_{\rm bg}+aW$ with $a>0$ and a constant $\Omega>T_2$ over pressures 1, 2, 3. Then the central transitions require

$$
 \frac{W_2-W_3}{W_2-W_1}=
 \frac{\log(0.70/0.55)}{\log(0.70/0.35)}
 \frac{\log(\Omega/0.35)}{\log(\Omega/0.55)} .
 \tag{7}
$$

This follows by differencing $g_i=1/\log(\Omega/T_i)$. For $\Omega\ge1.5$ K the contrast must lie between 0.3479 and 0.5047. The 1.5 K lower bound is a proposed test condition, and these numbers use central temperatures. Apply (7) separately by site with the same phase selection as for $T_i$. Both constant offsets and multiplicative gains cancel. For identical internal-field noise and echo filters the quoted frequency sensitivities 1.55 and 1.27 MHz/T give an independent excess-rate ratio $(1.55/1.27)^2=1.4896$ for Ge2 versus possible Ge1, conditional on equal fluctuating local fields. Distinct hyperfine form factors could invalidate that stronger check. The contrast test does not need that equality.

## 6. URhGe with the field along $b$

### 6.1 Inputs and registration

I use [the aligned-powder experiment, Figs. 7 and 10](https://arxiv.org/pdf/1503.04520#page=5) on **undoped** URhGe, at 1.5–1.6 K. A [Co-substituted experiment](https://pubmed.ncbi.nlm.nih.gov/26066447/) is relevant to the polarization question but is a different material for this comparison. In Fig. 10 I take the filled squares and triangles for $H\parallel b$, excluding guides and open $H\parallel c$ symbols. The following are central plotting conventions. $Y=1/T_2$ is in $\mathrm{ms}^{-1}$ and $W$ in $\mathrm{ms}^{-1}\mathrm K^{-1}$, with $X$ in $\mathrm s^{-1}\mathrm K^{-1}$.

$$
 X=\frac{y_{\rm square,lower}+15.1836-1215.04}{552.39},\quad
 Y=\frac{(y_{\rm tip}+2y_{\rm base})/3-2463.62}{308.57},\quad
 W=Y/1.55-X/2000 .
$$

Numbers refer to the same pre-scaling drawing convention as in Section 2, here with positive vertical coordinates of marker fills. The lower-panel ticks at 0 and 2 are 1215.04 and 2319.82, the upper ones 2463.62 and 3080.76. Fields follow the plotted abscissas, approximately 96.7 units per tesla from 3684. The factor 2000 includes conversion between seconds and milliseconds. The triangle centroid is a convention. Section 6.3 uses its entire height. `RH` records the raw vertical positions.

The independent transition and orbital data are from [arXiv:0808.2500, sample 1a, Figs. 2 and 4(b)](https://arxiv.org/pdf/0808.2500#page=2). The criterion is the resistive midpoint. The text gives $T_c(0)=0.25$ K, $H_{c2}(0)\simeq2$ T, a 0.330 K maximum at 13.3 T, and edges near 10.7 and 14.2 T at 0.072 K. In this sample $H_R\simeq13.7$ T. The powder NMR paper estimates about 13 T and discusses how a few degrees of misalignment move the nominal 12 T transition. Thus I evaluate two registrations $H=\sigma h$ of the NMR field $h$ to the transport field $H$. Use $\sigma=1$ (I) and $\sigma=13.7/13$ (II). The latter assumes that reduced field transfers across samples. Neither choice corrects all angular and purity effects.

For audit, in the 610 by 488 pixel Fig. 2 image, from upper left, use approximately $H=15(x-100)/446$ T and $\log_{10}(T/\mathrm K)=(230-y)/126$ for the filled dark circles. In the 494 by 648 pixel Fig. 4 image use $H=16(x-82)/357$ and $A\simeq1+(549-y)/69.3$ for the lower panel. $A$ is the quadratic resistivity coefficient in $\mu\Omega\,\mathrm{cm}\,\mathrm K^{-2}$. The last two table columns below are **rough** interpolations of that graph, used in the forward calculation. Reading precision is limited by symbols and interpolation. For the two final transport targets I take $A(13.3)=3.94,A(14.2)=3.27$. The calculations are conditional on the transcribed inputs.

| $h$ (T) | $X$ | $W$ | $A$ I | $A$ II |
|---:|---:|---:|---:|---:|
| 4 | 0.787 | 0.056 | 2.54 | 2.53 |
| 6 | 0.894 | 0.047 | 2.54 | 2.56 |
| 8 | 1.002 | 0.192 | 2.67 | 2.69 |
| 9 | 1.096 | 0.444 | 2.73 | 2.78 |
| 10 | 1.183 | 0.323 | 2.79 | 2.88 |
| 11 | 1.402 | 0.590 | 2.99 | 3.12 |
| 11.5 | 1.534 | 0.904 | 3.09 | 3.32 |
| 12 | 1.638 | 0.855 | 3.29 | 3.57 |

### 6.2 A calibrated prediction and its failures

Following the clean orbital scale $H_{\rm orb}(0,H)\propto (m^*T_*)^2$ and $A\propto(m^*)^2$ used in [the transport study, Sec. 3 and Fig. 6](https://arxiv.org/pdf/0808.2500#page=4), assume $H_{\rm orb}(T,H)/H_{\rm orb}(0,H)=1-(T/T_*)^2$. This last interpolation is an additional choice. With $t=0.25$ K, $H_0=2$ T, $M(H)=A(H)/2.93$, define

$$
 O(H)=\frac{t^2H}{H_0 M(H)},\qquad
 T_c(H)=\sqrt{[T_*^2-O(H)]_+}.
 \tag{8}
$$

Zero denotes no transition in this interpolation. The equation tests orbital survival in the applied field. Substituting the measured midpoint directly into the exponential would omit this effect. This approach does not account for changing Fermi-surface geometry, mean free path, demagnetizing fields, Pauli limitation or the full temperature dependence of the orbital eigenvalue.

For each proxy $P=X,W$ take $T_*=\Omega\exp(-C/P)$. To close the zero-field reference use $P(0)=P(4)$, the lowest available field in Fig. 10. This is particularly uncertain for the tiny echo. Use just one reentrant point to calibrate, $h_B=11.5$ T with $T_B\simeq0.190$ K for I or 0.265 K for II from Fig. 2. Then

$$
 U_B=\sqrt{T_B^2+O(\sigma h_B)},\quad
 C=\frac{\log(U_B/t)}{1/P(4)-1/P(h_B)},\quad
 \Omega=t\,e^{C/P(4)}.
$$

The following predictions in K use no further transition temperatures in calibration. Right of the NMR coverage I explicitly **hold the last measured signal fixed** while updating $A$. This tests the need for new information above 12 T. It is an extrapolation and carries no measured NMR shape there.

| NMR $h$ or transport target | I from $X$ | I from $W$ | II from $X$ | II from $W$ |
|---|---:|---:|---:|---:|
| 4, 6, 8 T | 0 | 0 | 0 | 0 |
| 9 T | 0 | 0.177 | 0 | 0.209 |
| 10 T | 0 | 0 | 0 | 0 |
| 11 T | 0 | 0.130 | 0 | 0.196 |
| 11.5 T, calibration | 0.190 | 0.190 | 0.265 | 0.265 |
| 12 T | 0.301 | 0.201 | 0.366 | 0.278 |
| $H=13.3$ T, extrapolated, target 0.330 | 0.340 | 0.255 | 0.386 | 0.304 |
| $H=14.2$ T, extrapolated, target 0.072 | 0.165 | 0 | 0.246 | 0.063 |
| fitted $\Omega$ (K) | 1.583 | 0.652 | 1.702 | 0.677 |

Both registrations convert the 9 T echo measurement into a transition well above 72 mK at a field below the lower resistive edge, then give zero at 10 T. Conversely $X$ misses the observed superconductivity at $h=11$ T in both registrations. At 12 T in registration I the transport curve is roughly 0.25 K, between the predictions. The small discrepancy of the extrapolated I-$X$ peak coexists with a large error at the high edge. The low $W$ cutoffs put the model close to saturation, where a weak-coupling interpretation is questionable. The agreement of II-$W$ at the high edge is sensitive to the inferred orbital cost.

One can turn the extrapolation around. At a measured transport point the required ratio to the last NMR signal is

$$
 \frac{P_{\rm req}(H)}{P(12)}
 =\frac{C}{P(12)\log[\Omega/\sqrt{T_c(H)^2+O(H)}]} .
$$

| transport target | I from $X$ | I from $W$ | II from $X$ | II from $W$ |
|---|---:|---:|---:|---:|
| 13.3 T | 0.991 | 8.100 | 0.953 | 1.439 |
| 14.2 T | 0.971 | 2.395 | 0.935 | 1.023 |

In I-$W$ the required intrinsic temperature is close to the fitted cutoff, so the denominator nearly vanishes. The 8.100 is a warning about ill conditioning. These targets should be recalculated for a single co-aligned sample. The exercise does not select $X$ as the pairing mode.

### 6.3 A two-field bound independent of the 4 T normalization

Choose $h_A=11,h_B=11.5$ T. Retain (8) but allow all of the following, as explicit sensitivity assumptions around the same figures,

* $1\le\sigma\le13.7/13$, $0.24\le t\le0.26$ K and $1.8\le H_0\le2.2$ T,
* $M_A\le1.16$, $M_B\ge0.97$, $0<M_A\le M_B$,
* $T_A\ge0.08$ K, $T_B\le0.31$ K.

The two transition inequalities are deliberately wider than the readings on this part of the rising branch. They are not statistical intervals or conclusions about other samples. Allow probe temperatures independently in 1.5–1.6 K. Use each triangle's full vertical extent plus one unit on both ends and allow $0<X_B<1.6$ from the square. Then

$$
 \frac{W_A}{W_B}\le
 \rho=\frac{(2766.34+1-2463.62)/(308.57\cdot1.5)}
 {(2886.02-1-2463.62)/(308.57\cdot1.6)-1.6/2000}
 <0.76952.
$$

Dropping the positive $X_A$ subtraction is conservative. With $k=h_B/h_A$, $U_i=\sqrt{T_i^2+O_i}$, $O_B/O_A\le k$. Set $O_-=(0.24)^2\,11/(2.2\cdot1.16)$ and $O_+=(0.26)^2(13.7/13)11.5/(1.8\cdot0.97)$. Direct division gives

$$
 \frac{U_B}{U_A}\le D=\sqrt{k+\frac{0.31^2-k\,0.08^2}{0.08^2+O_-}}<1.182,\qquad
 U_B\le V=\sqrt{0.31^2+O_+}<0.752\ \mathrm K.
$$

For $U_i=\Omega e^{-1/g_i}$ with a common cutoff, $\log(U_B/U_A)=(g_B/g_A-1)\log(\Omega/U_B)$. Pure $g=aW$, $a>0$, gives $g_B/g_A\ge1/\rho$. The same holds after subtracting a constant positive floor from $W$, provided both signals stay positive. Consequently

$$
 \boxed{\ \Omega\le V D^{\rho/(1-\rho)} <1.314\ \mathrm K\ }.
 \tag{9}
$$

Alternatively impose a hypothetical $\Omega\ge1.5$ K. Then $g_B/g_A\le J=1+\log D/\log(1.5/V)<1.242$. For pure $g\propto W^\beta$ one needs $\beta\le\log J/\log(1/\rho)<0.827$. For $g_i=a_iW_i$ this implies $a_B/a_A\le J\rho<0.956$. A simple increasing $b$-projection weight would make the mismatch larger. If $g_i=aW_i+u_i$ with $a>0$ constant and $0\le u_A\le u_B$, put $f=aW_B/g_B$. Then $1/J\le g_A/g_B\le 1-f(1-\rho)$, giving

$$
 f\le (1-1/J)/(1-\rho)<0.845 .
$$

This bounds only the part proportional to the echo **in that additive effective coupling**. Rotation could make $u_A>u_B$, even with rising $X$, or the echo could be dominated by slowing down. The cutoff ceiling does not require a claim that 1.5 K is the actual scale. It uses no transition at zero field to set the coupling, though $t,H_0$ enter the orbital cost.

## 7. Scope, dependencies and decisive measurements

The empirical starting points are established. The [2015 undoped experiment](https://arxiv.org/abs/1503.04520) reports both increasing rates, the [2008 transport analysis](https://arxiv.org/abs/0808.2500) already links reentrance to mass enhancement, and [the longitudinal UGe₂ study](https://doi.org/10.7566/JPSJ.90.073707) already relates the asymmetric echo peak to superconductivity. The contribution here is the elimination of the unknown scales by (2)–(3), the preservation of concavity under the odd projection, normal self-energy and damping conversion, the measured-rate bounds and counterexample, and the separate forward and inverse orbital tests (8)–(9). I found no equivalent analysis in the sources checked. This is a claim of a specific derivation, with no guarantee of literature priority.

The proofs use elementary calculus, changes of variables, Cauchy–Schwarz and positivity of covariance for monotone functions, with the relevant arguments given above. The nuclear response formulas, single-sheet model, frequency scale and orbital law are physical assumptions. None is established for these crystals by the arithmetic certificate. It verifies the numerical consequences from the stated figure transcriptions, with explicit stress ranges where given. Graphical digits in the log file serve reproducibility and do not measure experimental precision.

Two measurements would separate the remaining explanations. In UGe₂ obtain $X,W$ and the onset for **the same phase and line** through 1.15–1.30 GPa, with both Ge sites where possible, and a second frequency or an energy-resolved line shape to test the cutoff ratio. This distinguishes a softening scale from a pressure-dependent projection or phase fraction. In URhGe follow $X,W$, the moment angle, transport $A$ and the transition on one crystal past both edges. Echo-spacing dependence would test whether very slow noise enters $W$. A separated intrinsic pairing scale or an independent orbital kernel is needed to remove the interpolation in (8).

The published data used here disfavor a direct single-rate transfer from UCoGe. They still permit spin-mediated pairing, including an enhanced longitudinal mode that the transverse relaxation misses. Neither a phase-resolved longitudinal pressure prediction nor a measured relaxation prediction through the entire reorientation has been established.

