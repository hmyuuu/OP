# How far must the extra gap in deeply underdoped Bi2212 extend?

**Partial Result · PC-007702 (PC-7702)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

I reanalyze two supplementary figures of [*Phase competition in trisected superconducting dome*](https://arxiv.org/pdf/1209.6514#page=38) (S7 and S8). Above both transitions, the principal constraint comes from the **end of the apparent Fermi arc**. In a folded gap profile with 3 meV tolerance, ordinary doping drift of up to 2 meV there leaves at least 9.41 meV² more *excess squared gap* there than near the diagonal. An arbitrary *common* rescaling of the older gap profile plus a nonincreasing squared addition also fails. With no new component, the minimum curvature needed to fit the panel is 11.65 meV per squared doping percentage point on the empirical scale and continuation interval used here.

I derive the sharp tradeoff between allowed angular curvature and the extra gap that must survive towards the antinode. At d-wave coordinate 0.90, a convex excess requires at least 139.60 meV², whereas a downward curvature allowance specified below permits **zero**. The bounds are attained with all 37 plotted points, and two continuations agree even on the entire measured angular interval. In a separate, direct **10 K** antinodal comparison, a background-insensitive line-shape ratio departs from an affine doping trend by 0.256. Neither the low-temperature finding nor a fit to an apparent gap determines the normal-state antinodal spectral weight. The results constrain models and specify what the missing measurement must discriminate.

## 1. Observations and estimand

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007702/) asks for a change beyond the ordinary evolution with hole doping. Three distinctions matter.

* **Sample and temperature.** In [the 2012 study, Sections I and IV and supplementary Sections S.1–S.4](https://arxiv.org/pdf/1209.6514), UD34 is assigned to the low-doping, nodally gapped region A and UD40 to region B. I use these assignments, including the boundary convention, without redetermining them from one marker. Using its empirical law on the underdoped branch,
  $$
  p(T_c)=0.16-\sqrt{(1-T_c/96)/82.6},
  $$
  the labels give 0.071576 and 0.075963. The right panel of S8 labels both traces 53 K. S2 and S3 label the highest UD40 laser trace 52 K, and S2 and S8 also differ by 1 K on a lower label. I use S8 as drawn, call its panels high and low, and require any temperature mismatch to fit within the error or drift budgets. No exact thermometer match can be verified here.
* **Observable.** Let $x=|\cos k_x-\cos k_y|/2$, $t=x^2$, and write $A(t),B(t)$ for nonnegative effective gap energies (meV) on the respective minimum-gap loci. This folds both sides of the diagonal. It is an assumption that one function per sample describes the folded points to the stated accuracy. The largest $x$ in the higher panel is about 0.546. A target $T=X^2$, $0.80\le X\le1$, denotes a putative near-boundary cut **if accessible**. $T$ here is a momentum coordinate. In particular, 1 is a form-factor endpoint and need not lie on the measured Fermi contour. No antinodal point is imputed to S8.
* **Counterfactual.** Let $Q(t)$ be the gap at the UD34 doping under continuation of the ordinary trend from region B, absent the new regime. Define
  $$
  D(t)=A(t)^2-Q(t)^2 .
  $$
  The unit is meV². Subtracting $B^2$ instead would include ordinary doping drift. Squaring is motivated by the residue of the gap term in the self-energy used in Section S.2 of the study. It also makes an independent gap added in quadrature a constant $D$. Neither interpretation requires that independent orders really add this way.

S8 gives fitted energies. A reported zero can mean an unresolved split peak. [The 2018 review, Figs. 5–6 and Section V](https://arxiv.org/pdf/1803.11228) explains the gap-filling ambiguity. The results below concern the **effective gap** unless a spectral model is supplied. The [50 K Dy-substituted series, methods and Fig. 3](https://arxiv.org/pdf/2008.00399) follows the low-doping side from about 0.066 towards zero with 20 meV resolution. Its broad hump supplies neither a second side of the onset nor a bound on the drift of the S8 fit.

## 2. A local test above both transitions

Allow a uniform vertical half-width $w$ on each plotted gap, clipping at zero. This is a deterministic sensitivity analysis. The high-panel vertical bars extend about 2.49 meV upwards. In fact, simply folding B onto a nondecreasing curve requires $w\ge2.5984025$ meV. At increasing $x$ the points B16 and B5 fall from about 7.99 to 2.80 meV. Half the largest such inversion is necessary and sufficient by taking a running maximum of the lower endpoints. I use $w=3$ meV and vary it below. These boxes have no assigned coverage probability.

The labels below count vertices from one along each original colored path. Coordinates are rounded only for display. The entire transcription and scale are specified in Section 8.

| S8 high | Sample | $x$ | Gap (meV) | Use |
|---|---|---:|---:|---|
| A10 | UD34 | 0.01209435 | 2.12514026 | near-diagonal upper limit |
| A6 | UD34 | 0.25959746 | 10.78958247 | arc-end lower limit |
| B15 | UD40 | 0.27209860 | 0 | arc-end upper limit |
| B3 | UD40 | 0.45166813 | 22.21874446 | outer lower limit |
| A2 | UD34 | 0.47333111 | 23.31276206 | outer upper limit |

Denote the first two squared coordinates by $u,v$ and the corresponding plotted gaps by $n,m$. Assume $B$ nondecreasing between A6 and B15. Allow $Q(v)-B(v)\le d$ in meV. There is **no assumed slope of the ordinary antinodal trend**. Then
$$
 D(u)\le U=(n+w)^2,\qquad
 D(v)\ge L=(m-w)_+^2-(w+d)^2. \tag{1}
$$
Indeed $Q(u)^2\ge0$, and $Q(v)\le B(x_{\rm B15}^2)+d\le w+d$. This uses an order comparison, avoiding interpolation across a steep arc edge. For $d=2$, $U=26.26706,\ L=35.67760$. In particular **any change that only weakens away from the node fails** under these assumptions. Even a freely chosen constant squared addition needs
$$
 d\ \ge\ d_c=\sqrt{(m-w)^2-U}-w=2.86604913\ldots\ {\rm meV}. \tag{2}
$$
Section 4 gives a fit at equality. The statement concerns the change after allowing ordinary drift. It does not establish a phase transition or a causal role for the nodal gap.

### What size of drift has been removed?

The parameter $d$ can be supplied by independent samples. A sufficient smoothness condition gives it physical units without assuming an unmeasured slope. Put $z=(p-p_B)/0.01$ and $h=(p_B-p_A)/0.01\simeq0.438743$. Suppose the ordinary effective gap $f(z)$ at $v$ is nonnegative on $[-h,H]$, $f(0)=B(v), f(-h)=Q(v)$, and $f''\le K$. For $0<r\le H$, concavity of $f(z)-Kz^2/2$ gives
$$
 f(-h)-f(0)\le \frac h r[f(0)-f(r)]+\frac K2h(h+r)
 \le \frac{hw}{r}+\frac K2h(h+r). \tag{3}
$$
The minimum on the right is at $r=\min(H,\sqrt{2w/K})$ for $K>0$, or $H$ for $K=0$. For $H=1,K=2$ meV per squared percentage point and $h\le0.439$, the cap is 1.948721 meV. This motivates the round 2 meV example. **The paper does not measure $K$.** A moving resolution threshold could violate this assumption even for a smoothly varying underlying spectrum. The angular extrapolation theorem uses the drift budget itself.

### How much ordinary evolution alone suffices?

There is a second sharp threshold that needs **no extrapolation in angle**. Suppose the entire high panel is explained by one ordinary trend $f(t,z)$ with $Q=A$, hence $D=0$. Use $w=3$, the nominal empirical spacing $h$, and the interval $-h\le z\le1$. Let $f\ge0$ be nondecreasing in $t$ and have a continuous doping derivative with Lipschitz constant at most $K$, uniformly in $t$. Equivalently for the proof one can impose $|f_{zz}|\le K$ almost everywhere with absolutely continuous first derivative. Put
$$
 a_*=m-3,\quad k=\sqrt{a_*}-\sqrt3 .
$$
The simultaneous minimum required gap drift at the arc edge and minimum uniform curvature are
$$
 d_{\rm ord}=a_*-3=4.78958247\ldots\ {\rm meV},\qquad
 K_{\rm ord}=\frac{2k^2}{h^2}=11.6505267\ldots\,\frac{\rm meV}{(\text{doping percentage point})^2}.
$$
In fact $f(v,-h)\ge a_*$, $f(v,0)\le3$. Use (3) with $r=h\sqrt3/k=0.71763373\ldots<1$ to obtain
$a_*\le3(1+h/r)+Kh(h+r)/2$, which rearranges to the claimed lower bound. The drift bound follows directly. The same lower bounds use only an upper curvature bound at $v$.

**Construction.** In increasing $t$ order assign the following energies $g=f(t,0)$ at the 37 knots, using multiplicities.

| $g$ in meV | 0 | 1 | 2 | 3 | 5 | 14 | 19 | 21 | 27 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Number of successive knots | 1 | 10 | 4 | 5 | 3 | 4 | 2 | 5 | 3 |

For $g\le3$ use $f_g(z)=(\sqrt g-kz/h)_+^2$. For $g=5$ use $2+f_3(z)$. For all larger listed values use the constant $g$. Interpolate **the functions** linearly in $t$, adjoining the $g=0$ function at $t=0$ and the constant 50 at $t=1$. The ordering holds for every $z$ because the positive-part square is nondecreasing in its argument and $2+a_*<14$. Every profile is nonincreasing with doping and has a Lipschitz first derivative with the required constant, including at each join to zero. Convex interpolation preserves the derivative bound. The verifier checks all A and B boxes with rational square-root enclosures. In particular both arc anchors saturate and the fit leaves **the whole antinodal sector unchanged** between the two dopings. A small ordinary slope can also be added at the unobserved outer end without disturbing a single data point.

This extremal null model gives a continuous quadratic opening at the diagonal on the low-doping side of $z=0$. Thus an apparent nodal onset can coexist with a differentiable doping dependence and no additional antinodal signal. The threshold scales as $h^{-2}$, so a change in the hole calibration matters.

### A separate test with no small-drift assumption

Consider the alternative explanation
$$
 A^2=R(t)B^2+N(t),\quad R\ge0\ \text{nondecreasing},\quad
 N\ge0\ \text{nonincreasing}.
$$
This includes an arbitrary common multiplicative change in the old gap scale plus a nodal or isotropic contribution. Here also require monotonicity of B between B3 and A2. Since $N(v)\le U$, the inner pair implies $R(v)\ge[(m-w)^2-U]/w^2=3.82339$. The outer pair requires
$$
 R(v)\le R(x_{\rm A2}^2)
 \le \left(\frac{y_{\rm A2}+w}{y_{\rm B3}-w}\right)^2=1.87449 .
$$
The bounds still conflict at $w=3.25$ (2.64645 versus 1.96096). The order comparisons survive independent $x$ perturbations of 0.006. A shift of the arc edge, momentum-dependent filling, or a scale factor peaked at the edge can evade this test. It excludes a particular shape of the ordinary evolution even when its amplitude is completely free.

## 3. Sharp angular extrapolation

Assume $D(t)+\lambda t^2$ is convex between $u$ and $T$, with $\lambda\ge0$ in meV². For a twice differentiable profile this means $D''\ge-2\lambda$ in **squared form factor**. For example, an isotropic squared mass plus a change in the coefficient of $x^2$ has $\lambda=0$. A negative $x^4$ coefficient of magnitude $\lambda$ can bend that extrapolation back down. The choice of coordinate matters. No conservation law imposes this convexity on Bi2212.

**Theorem.** Define
$$
 b=\frac{L-U}{v-u},\qquad E(T)=U+b(T-u),\qquad
 C(T)=(T-u)(T-v).
$$
Then
$$
 \boxed{D(T)\ge E(T)-\lambda C(T).} \tag{4}
$$
For the high-panel data with $w=3,\ 0\le d\le2.5,\ 0.64\le T\le1$, the minimum possible **positive part** of $D(T)$ equals $[E(T)-\lambda C(T)]_+$ for every $\lambda\ge0$. This holds even requiring nondecreasing A, B and Q over the whole domain, $0\le Q-B\le d$ everywhere, and $D\ge0$. Thus the first $\lambda$ allowing zero at the target is exactly $\lambda_0=E/C$. The signed inequality holds independently of the sign restriction. No sharp negative endpoint is claimed.

**Lower bound.** Apply the increasing-secant-slope inequality for a convex function to $u<v<T$. The extrapolated value has a negative coefficient on the value at $u$ and a positive one at $v$. Use (1) and subtract $\lambda T^2$. This gives (4). Attainment is proved next.

| $d$ (meV) | $L$ | $b$ | $E(0.81)$ | $\lambda_0(0.81)$ |
|---:|---:|---:|---:|---:|
| 0 | 51.678 | 377.882 | 332.296 | 552.534 |
| 1 | 44.678 | 273.785 | 247.993 | 412.356 |
| 2 | 35.678 | 139.945 | 139.602 | 232.126 |
| 2.5 | 30.428 | 61.872 | 76.374 | 126.993 |

All columns after the first are in meV². At $X=0.9$ the cost per unit $\lambda$ is 0.601405. Even allowing $\lambda=100$ leaves 79.46 meV² for $d=2$. At $X=0.8,0.9,1$, the zero-bend floors for $d=2$ are respectively 115.81, 139.60 and 166.19 meV². These are limits on **squared-gap differences**. If $Q=50$ meV, the middle floor implies only $\sqrt{2500+139.60}-50\simeq1.38$ meV of additional gap energy.

## 4. Attainment with every marker

A three-point bound could be misleading if other points forced a larger response. The following simultaneous construction rules this out.

Sort all 37 markers by increasing $t$. Define $G=B^2$ by linear interpolation through $(0,0)$, the following ordinates at the sorted knots, and $(1,2500)$, in meV².

~~~text
15 zeros, then
6  9  9  11  17  30  30  30  150  170  190  215
290  330  360  390  430  460  470  680  760  800
~~~

The sequence gives $G(u)=0,\ G(v)=9$. Fix
$$
 s=(3+d)^2-9,\quad Q^2=G+s\min(1,G/9),\quad
 P_a(t)= U+b(t-u)-a(t-u)(t-v).
$$
Take $a=\min(\lambda,\lambda_0(T))$, $D=\max(0,P_a)$, $A^2=Q^2+D$. For $B\le3$ the ordinary change is $dB/3$, and for $B\ge3$ it is $\sqrt{B^2+s}-B\le d$. At $v$ it equals $d$. The maximum of the two convex functions $a t^2$ and $P_a+a t^2$ is convex, so the prescribed curvature allowance holds. The value at $T$ attains the bound.

There is even a smooth continuation in doping for the ordinary part. For $z\in[-h,1]$, use
$$
 B+(Q-B)\frac{(1-z)^2-1}{h(h+2)} .
$$
This is nonnegative, passes through both required profiles, and is nonincreasing with doping. To see angular monotonicity for $z\ge0$, the coefficient lies in $[-1,0]$ since $h(h+2)>1$. Below $B=3$ the slope with respect to B is at least $1-d/3>0$. Above 3 the difference $Q-B$ decreases. For $z\le0$ this is a convex combination of the profiles. This interpolation witnesses smoothness, with no claim to the particular $K$ of the example in (3).

**Finite proof for the continuum.** At fixed $d$, $\lambda_0(T)$ decreases for $T>v$ since it equals $U/[(T-u)(T-v)]+b/(T-v)$, with both coefficients positive. All parameter pairs $(s,a)$ required lie in the trapezoid
$$
 0\le s\le(5.5)^2-9,\qquad 0\le a\le\lambda_0(0.64\,|\,s).
$$
Its top is affine in $s$. The verifier checks the following rational inequalities at its four vertices. Affinity then proves them throughout.

1. $P_a(0)>0,\ P_a(0.64)\ge0$. By concavity the positive-part operation leaves all measured values intact.
2. For each A knot with plotted value $y$, $Q^2+P_a$ lies between $(y-3)_+^2$ and $(y+3)^2$. The analogous check on B uses $G$ alone.
3. On every knot interval $[\ell,r]$, including the last interval up to 1,
   $$
   G(r)-G(\ell)+(r-\ell)[b-a(2r-u-v)]\ge0 .
   $$
   This suffices because the slope of $Q^2$ is at least the slope of $G$, while $P_a'$ is smallest at the right end. Hence both $Q^2+P_a$ and $Q^2$ are nondecreasing, and so is their maximum.

This proves sharpness on the whole stated range without a parameter grid. For (2), separately take $s=(m-3)^2-U-9$ and $D=U$ constant. The same $G,Q$ formulas and all boxes pass exactly. Thus a sufficiently large ordinary change really can restore the constant model.

### What perfect data on the measured arc would still miss

Set $t_*=\max t_i=0.29797062\ldots$, $T=0.81$. With the same $G,Q$, compare
$$
 D_1(t)=U+b(t-u),\qquad
 D_2(t)=\left[D_1(t)-\frac{E(T)}{(T-t_*)^2}(t-t_*)_+^2\right]_+ .
$$
These give **exactly identical** gap functions at every $t\le t_*$. The first has an antinodal excess, while the second vanishes for $t\ge T$. For $d=2$ the second uses 532.478 meV² of curvature allowance. At $T$ its left derivative is negative but is outweighed by the last slope of $G$, as the verifier checks. This gives two nondecreasing full gap profiles. The larger allowance permits equality on the entire observed interval, a stronger requirement than fitting the boxes.

An abrupt join to zero is inessential. Make the return slightly earlier and replace the positive part near zero by 0 below $-\epsilon$, $(y+\epsilon)^2/(4\epsilon)$ for $|y|\le\epsilon$, and $y$ above $\epsilon$. Its derivative is in $[0,1]$, its curvature nonnegative. With sufficiently small $\epsilon$ the measured segment stays identical and the return is continuously differentiable and complete by $T$. The derivative margin at the join is strict. This observation concerns the angular excess, leaving the piecewise interpolation of the common profile unchanged.

## 5. Sensitivity and scope of the high-panel result

These are intentionally severe checks because (1) depends on an individual low marker.

| $w$ in meV | $L-U$, $d=2$ | Raw lower bound $E(0.81)$, $d=2$ |
|---:|---:|---:|
| 2.60 | 23.58 | 306.34 |
| 2.75 | 18.31 | 244.23 |
| 3.00 | 9.41 | 139.60 |
| 3.25 | 0.39 | 33.60 |
| 3.50 | −8.75 | −73.79 |
| 4.00 | −27.42 | −292.70 |

Outside the main $w=3$ theorem these are necessary inequalities only. A negative lower bound is inconclusive. If B zeros can hide an additional 1 meV at fixed $w=3,d=2$, replace $w+d$ in (1) by 6. The secant floor falls to 7.12 meV² and (1) alone no longer excludes a constant. Conversely, independent $|\delta x|\le0.006$ preserves the anchor order. Writing $u_\pm=(\sqrt u\pm0.006)^2$ and similarly for $v$, use $L+(L-U)(T-v_+)/(v_+-u_-)$ and cost at most $(T-u_-)(T-v_-)$ for $T=0.81$. The lower bound is greater than $134.37-0.6040\lambda$ meV².

Deleting A10 allows $A^2=B^2+52$ meV² with **no drift** at $w=3$. Deleting only A6 or only B15 still excludes a constant at zero drift. In the lower S8 panel (41 and 42 K), all 37 points allow $A^2=B^2+36$ meV² with the same $w$. The exact feasibility test for constant $c$ subtracts $c$ from each A squared interval and scans the ordered list, intersecting shifted intervals at equal coordinates and taking the running maximum of zero and each shifted lower endpoint. Any smaller value would violate an earlier bound, so exceeding an upper endpoint is necessary and sufficient for failure. This control argues for remeasuring the near-diagonal point and the arc edge at the **same** temperature. It supplies no evidence for a thermodynamic transition between the panels.

## 6. From an energy parameter to missing spectral weight

### 6.1 A conditional prediction and a failure mode

Use the normal-state phenomenology of [*Phenomenology of Photoemission Lineshapes of High Tc Superconductors*](https://arxiv.org/abs/cond-mat/9711232), at a particle-hole symmetric crossing, in the form
$$
 G_R(z)=[z+i\Gamma_1-S/(z+i\Gamma_0)]^{-1}.
$$
Here $S$ is the effective gap squared, and the nonnegative rates describe broadening and gap filling. For normalized spectral measure $\mathcal A$, its low-energy weight with Lorentzian kernel is
$$
 W_\eta=\int \frac{\eta}{\omega^2+\eta^2}\,d\mathcal A(\omega)
 =-\mathrm{Im}\,G_R(i\eta)
 =\frac{1}{\eta+\Gamma_1+S/(\eta+\Gamma_0)} .
$$
The middle equality follows by taking the imaginary part of the retarded spectral representation. At fixed rates, $S: Q^2\longrightarrow Q^2+D$ suppresses the weight by a fraction
$$
 \frac{D}{(\eta+\Gamma_1)(\eta+\Gamma_0)+Q^2+D}.
$$
With $(\eta,\Gamma_1,\Gamma_0,Q)=(20,30,5,50)$ meV the $d=2,\lambda=0,X=0.9$ floor gives **3.59%**. This is an illustration. S8's fit uses a vanishingly small $\Gamma_0$. An energy fitted with that constraint need not equal the parameter obtained with nonzero filling. At a single $\eta$, changing $\Gamma_1$ by $-D/(\eta+\Gamma_0)$ cancels the signal exactly whenever the resulting rate stays nonnegative.

### 6.2 A sharp five-width test when the rate is distributed

Here is a way to quantify this ambiguity in a follow-up experiment. It uses a restricted family of causal line shapes. It also shows why observing a larger effective gap, by itself, need not identify the weight change. Replace $S/(z+i\Gamma_0)$ by $\int d\mu(g)/(z+ig)$, where $\mu$ is a finite nonnegative measure on a specified $[l,r]\subset[0,\infty)$ and $S=\int d\mu$. This is a sum of self-energy contributions with different relaxation rates. The imaginary part of the denominator is positive for $\mathrm{Im}\,z>0$, and $zG_R\to1$ at infinity. With an unknown positive multiplicative intensity, the five **reciprocal** weights at $0<e_0<\dots<e_4$ have the form
$$
 Y_i=a\left[e_i+\Gamma_1+\int\frac{d\mu(g)}{e_i+g}\right],\quad a>0.
$$
Assume complete, background-corrected spectra, or independently bounded tail and resolution corrections. Each width specifies an integration kernel applied to the same spectrum.

Define $P(g)=\prod_{i=0}^4(e_i+g),\,Q_j(g)=\prod_{i=j}^4(e_i+g)$ and $d\nu=a\,d\mu/P$. Write $Y[0:k]$ for the divided difference on the first $k+1$ widths. From the identity $[0:k](e+g)^{-1}=(-1)^k/\prod_{i=0}^k(e_i+g)$, which follows by induction, the data fix three moments $m_i=\int g^i d\nu$.
$$
 m_0=Y[0:4],\quad m_1=-Y[0:3]-e_4 m_0,\quad
 m_2=Y[0:2]-(e_3+e_4)m_1-e_3e_4m_0 .
$$
Conversely for *any* such measure put
$$
 a=Y[0:1]+\int Q_2 d\nu,\quad
 \Gamma_1=(Y_0-\int Q_1 d\nu)/a-e_0,\quad S=\int P\,d\nu/a .
$$
If $a>0,\Gamma_1\ge0$, the reconstructed model agrees in all five initial divided differences, hence at all five widths. Overall rescaling of $Y$ rescales $a,\nu$ together and leaves $S$ unchanged.

**Endpoint theorem.** For $m_0>0$, write $b_0=m_1/m_0$, $V=m_2/m_0-b_0^2$. If $V=0$ the measure is concentrated at the mean. Otherwise require $l<b_0<r$ and $0<V\le(b_0-l)(r-b_0)$, the latter from averaging $(g-l)(r-g)\ge0$. For $x=l,r$ set
$$
 z_x=b_0-\frac{V}{x-b_0},\quad p_x=\frac{b_0-z_x}{x-z_x},\qquad
 \nu_x=m_0[p_x\delta_x+(1-p_x)\delta_{z_x}].
$$
These have the required support and moments by substitution. Let $S_l,S_r$ be the corresponding reconstructed strengths. If both reconstruct physical rates and scales, and both strengths are below $\sum_{i<j}e_i e_j$, then the **exact feasible strength interval** is $[S_l,S_r]$.

For proof, take $F=P-S_xQ_2$. Its third derivative is positive for $g\ge0$, since $P'''(0)=6\sum_{i<j}e_i e_j,\ Q_2'''=6$, and all higher coefficients of $P$ are positive. Interpolate $F$ by a quadratic matching value at $x$, value and derivative at $z_x$. The remainder has sign $(g-x)(g-z_x)^2$. Indeed subtract a multiple of this cubic chosen to give a further zero at $g$ and apply the mean value theorem repeatedly, counting the double zero. Thus the interpolant minorizes at $x=l$ and majorizes at $x=r$. Its integral depends only on the three moments. Subtract $S_xY[0:1]$ from the resulting inequalities to get $a(S-S_l)\ge0,\ a(S-S_r)\le0$. Both endpoints occur. Mixtures of the two $\nu_x$ preserve the moments and positivity of $a$ and $a\Gamma_1$, and sweep the interval continuously. If the stated checks fail, no such sharpness claim is made.

**Exact synthetic example.** Use $l=5,r=35,\Gamma_1=30,a=1$. Split 2500 meV² between $g=5,20$ in proportion to $P_{10}(5),2P_{10}(20)$, where $P_{10}$ uses widths $10,20,30,40,50$ meV. Apply both sets of kernels to **this same input spectrum**.

| Widths (meV) | Feasible $S$ (meV²) | Upper-end $a$ | Upper-end $\Gamma_1$ (meV) |
|---|---:|---:|---:|
| 10, 20, 30, 40, 50 | [2500, 2815.968] | 1.015727 | 26.0903 |
| 20, 40, 60, 80, 100 | [2500, 2562.200] | 1.001076 | 29.5644 |

The first interval hides an extra 139.60 meV² at exactly equal measured weights up to scale. The second interval is narrower than that increment. These exact-spectrum examples leave experimental resolution and sensitivity to noise open. Wider kernels increase sensitivity to tails. Divided differences can amplify measurement error substantially. For finite errors, one must allow all admissible reciprocal weights and rate supports, retaining their covariance if known. Any physical branches that fail the endpoint theorem’s sufficient tests need independent bounds. The example does not infer a distribution of rates from S8.

## 7. A direct check on the antinodal line shape at 10 K

[Fig. S7 and the accompanying discussion](https://arxiv.org/pdf/1209.6514#page=38) show three symmetrized antinodal energy distribution curves taken at 10 K with 19 eV photons, parallel cuts, in the second zone. The authors already describe the contrast in quasiparticle visibility between UD40 (B) and UD25, UD30 (A). My question is how much of a **line-shape** contrast remains after removing offsets, parabolic backgrounds, gain and an affine doping trend. Only the UD40 label overlaps the S8 pair. All three are below their transitions.

### A line-shape statistic independent of peak picking

The plotted UD25 trace reaches negative ordinates. Reading absolute spectral depletion from its zero would be unsafe. On the occupied half of the plotted symmetrized trace take four windows centered approximately at 0, 60, 120 and 210 meV absolute energy. Call the centers $0,s,h,r$. Let $I_j$ and $M_j$ be each window's mean ordinate and mean **squared** energy, respectively. Set
$$
 P_j= I_j-I_0-\frac{M_j-M_0}{M_r-M_0}(I_r-I_0),\qquad
 F=P_s/P_h .
$$
This measures how much of the rise at intermediate binding energy has occurred by the inner window after subtracting the quadratic through the central and outer averages. For each independent $I(E)\mapsto cI(E)+a+bE^2$, $c>0$, both contrasts scale by $c$ and $F$ stays fixed. Using actual $M_j$, including the half-window at zero, makes the cancellation exact on the digitized grid. No assertion is made about an energy-dependent matrix element or higher backgrounds.

| Label | Empirical $p$ | $P_s$ (plot units) | $P_h$ | $F$ |
|---|---:|---:|---:|---:|
| UD25 | 0.065376 | 143.287 | 213.475 | 0.671210 |
| UD30 | 0.068768 | 143.446 | 195.652 | 0.733169 |
| UD40 | 0.075963 | 288.512 | 257.574 | 1.120116 |

Let $z_i=100p_i$ in the order 25, 30, 40, and $\rho=(z_3-z_2)/(z_2-z_1)=2.120819\ldots$. The extrapolation residual
$$
 J=F_3-F_2-\rho(F_2-F_1)=0.25554199\ldots
$$
annihilates any affine function of doping. If $F=f(z)+\delta\,1_B$ and $|f''|\le K_F$, then
$$
 |J-\delta|\le K_F (z_3-z_2)(z_3-z_1)/2 .
$$
This follows from the quadratic interpolation remainder or by subtracting the interpolating quadratic and applying the mean value theorem twice. It is sharp since a quadratic of constant curvature attains equality. With nominal traces, explaining the primary contrast without a step needs maximum absolute curvature **at least 0.67086 per squared doping percentage point**. A quadratic reaches that value, so smooth evolution remains a concrete possibility. In this calculation positive $\delta$ means a larger ratio on the B side.

### Robustness

I explored the following grid after inspecting the curves. It is a sensitivity analysis, with no significance level. Use $s\in\{50,55,60,65,70\}$, $h\in\{110,120,130\}$, $r\in\{190,210,230\}$, half-width $w_E\in\{8,10,12\}$, all in nominal meV. The 135 choices reuse the same curves. The reference choice was $60,120,210,10$. For each trace allow an error up to $\epsilon$ plot units independently on each of its four window means. With $P_h>0$, a ratio of affine forms in these errors is monotone or constant in each coordinate with the others fixed. Its extrema are thus at corners. The verifier carries the same central and outer errors into both contrasts, then extremizes $J$ over independent samples. It encloses the empirical doping square roots using integer arithmetic.

| $\epsilon$ | Smallest lower bound on $J$ over windows | Windows with positive floor |
|---:|---:|---:|
| 0 | 0.16862 | 135 |
| 1 | 0.11013 | 135 |
| 2 | 0.04012 | 135 |
| 3 | −0.05281 | 119 |
| 4 | −0.15580 | 12 |

At $\epsilon=2$ the primary interval is [0.11640, 0.39446] rounded outwards. Every tested choice still needs ordinary curvature exceeding 0.1053 to eliminate the step. Two plot units correspond to about 0.00225 on the displayed vertical scale. This error budget is illustrative and does not estimate counting noise. Using instead independent ±1 K perturbations of the three labels in the doping conversion gives $\rho$ between about 1.211 and 4.244. The primary residual stays positive for the drawn curves, but combining this with $\epsilon=2$ gives approximately [−0.111, 0.410]. Uncertainty in the empirical law itself could be larger.

This finding isolates a departure from a specified ordinary trend in a directly observed antinodal quantity. It cannot separate superconducting coherence, doping curvature, a change of composition, or a change of the normal-state pseudogap. [*Universal features in the photoemission spectroscopy of high temperature superconductors*](https://arxiv.org/abs/1309.1903) documents the importance of the route to underdoping. S7 does not establish simultaneous nodal-gap measurements on each of those very cleaves. A low-temperature quasiparticle remnant is not an above-transition pseudogap measurement.

## 8. Numerical provenance and reproduction

Source for both numerical analyses is the [41-page arXiv v1 PDF, page 38](https://arxiv.org/pdf/1209.6514v1#page=38), read from [the unversioned PDF](https://arxiv.org/pdf/1209.6514). The source check used the following digests.

~~~text
PDF       76665758afeddfe38f5502c234736588d68ac2db460b9e16df741519ecf78c59
stream    70f2579c634587ae8c3c999325310b058ff70fbd1f891027f9946734d3e6bfe8
DATA      2f0c8d75503a154e03e47a74dab473fa85959a4134e3185f1a8941263962584e
~~~

These are SHA-256 checksums. The PDF is external. The offline proof checks the transcription checksum and all downstream arithmetic. It cannot authenticate the source or the fitted energies. The extraction was repeated directly on the public bytes using decimal coordinate parsing and gave the same transcription digest.

**Audit recipe.** In that PDF inflate the Flate stream of object 635 generation 0. In the stream coordinates before the 0.1 page transform, select maximal paths starting with a move followed by at least 16 consecutive straight line vertices. Their counts are 500, 492, 498, 20, 17, 20, 17. The S7 order is UD30, UD25, UD40 from the green, yellow-green and red keys. Ignore separate short legend strokes. The S8 order is B42, A41, B53, A53 from the green and red keys. Use the first move as a point. The narrow initial polyline on each S8 trace supplies marker centers, avoiding the square borders and clipped error bars.

* S8 uses $x=0.6(X-X_0)/988.23$ with $X_0=2015.82$ or 3265.72 at the zero tick of the left or right panel. Energy is $30(Y-2229.68)/677.32$ meV. The two panels have the same vertical ticks.
* S7 has zero at $X=3213.30$ and ±200 meV ticks at 2781.45 and 3645.20. Use $|E|=(3213.30-X)/2.16$ on the negative half. Only ratios of differences of mean squared energies enter. The plotted vertical ticks at 0 and 1 are 6270.70 and 7161.30. Both halves have exactly mirrored ordinates and are counted once. Reverse the negative half to run from the center out. For rank $i=0,1,\ldots$, the measured $|E|$ differs from $i+1/2$ meV by less than 0.5 meV throughout. Use $j-w_E\le i<j+w_E$, clipping negative ranks, to select window $j$. Compute $M_j$ from the actual coordinates.
* The verifier embeds integer pairs $100X,100Y$ in the order B42, A41, B53, A53, S25, S30, S40. There are 74 fitted markers and 745 distinct half-trace samples by rank across the three curves. For the digest, use one initial newline, a label on its own line, up to seven comma-pairs per line separated by single spaces, and LF after each line. The included input block is sufficient for all tests.

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. The code uses rational operations, integer square roots for outward enclosures, and decimal formatting only at output. A bound reported to a few places may be rounded to nearest. All comparisons use the underlying fractions. Thirteen mutations must fail the specified checks. No statistical inference, phase assignment, experimental uncertainty, literature priority or model selection is machine-certified. The analytic arguments use elementary convexity, interpolation, the spectral representation and the explicitly stated line-shape ansatz. No unpublished data or numerical optimizer is needed.

## 9. What would decide the remaining issue?

Select the onset using the diagonal spectra alone, before looking at the antinodal contrast. Reacquire the three key momenta near $x=0.012,0.260,0.272$, retaining the two sides of the diagonal separately. Measure actual antinodal cuts on the same samples at a fixed absolute temperature above all transitions, including a repeat close to the high S8 panel where feasible. Use matched substitution, photon conditions, momentum definition, band selection, resolution and temperature. Record backgrounds and a chemical potential reference, check surface drift, retain unsymmetrized spectra and compare independent cleaves. Include several ordinary-side dopings to test (3), multiple points inside A, and an independent doping calibration. Compare a direct low-energy weight as well as the fitted energy. A fit that requires a filled gap at B15 or fails the folding test changes the inference at its source.

For a direct test independent of angular extrapolation, choose the same weight statistic $W$ at three actual dopings $z_1<z_*<z_2<z_3$, with the lower-doping point in A. Extrapolate the two B values to $z_1$ and subtract from $W_1$. Under a twice differentiable ordinary trend with curvature bounded by $K_W$, the maximum spurious residual is $K_W(z_2-z_1)(z_3-z_1)/2$, plus the propagated measurement errors with absolute extrapolation coefficients. Report the minimum $K_W$ needed for no effect and compare to independent same-side controls. Use several spacings and replicates to check whether the association survives changes in bandwidth, onset location and temperature. A continuous change of slope needs separate fits on both sides. No finite set of controls alone guarantees a global curvature bound.

**Conclusion.** A simple isotropic extra squared gap with modest ordinary drift cannot describe the nominal higher-panel boxes. The angular response must grow away from the diagonal somewhere near the end of the apparent arc under those assumptions. A return to zero by the antinode remains possible and has an explicit cost in curvature. The 10 K antinodal shape has a measurable nonlinear doping dependence. Whether the normal-state antinodal spectral suppression itself changes at the nodal onset, and whether short-range spin order plays any part, remain open.

