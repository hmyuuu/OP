# Field polarization or changing magnetic populations in normal Sr₂RuO₄?

**Partial Result for PC-8550 (PC-008550) · Revision 2, 2026-12-31**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Revision note.** Review asked for a comparison of the crystal A model (Section 5 of version 1) with published magnetization of pure Sr₂RuO₄. The comparison is in the new Section 5. The model fails it. At 10 kOe its density, which the TF width fixes, gives a rise in $M/H$ between 10 K and 2 K of 0.30 (H∥c) and 0.29–0.43 (H∥ab) in units of $10^{-3}$ emu/mol. [Fig. 1 of arXiv:cond-mat/0101367](https://arxiv.org/pdf/cond-mat/0101367v1#page=6) shows 0.14 and 0.077 for the pure compound. The model is therefore **withdrawn** as an explanation of pure Sr₂RuO₄. The same applies to its predictions: the half-occupation temperatures, the 180 mT step and the extra TF targets. Sections 1–4 and 6 are unchanged. All their verified numbers are identical to version 1.

## Abstract

A frozen moment that only reverses sign can shift a transverse-field line without broadening it. A rapidly averaging moment can broaden the line through the spatial distribution of its thermal mean. These scenarios make different predictions. I use all 82 transverse-field (TF) symbols in [Fig. 5 of the experimental preprint](https://arxiv.org/pdf/2611.27240#page=6) to study the distinction. Two inequalities fail for additive polarization models, one even for arbitrary nonnegative mixtures of Brillouin functions with distributed moment and nonnegative temperature offsets, plus separate arbitrary nonnegative functions of field and temperature. The inequalities use measured rates directly and avoid defining an onset.

A different mechanism is not excluded by these tests. A field can *change which magnetic configurations are occupied*. I give sharp two-field bounds on the required maximum moment in a static equilibrium class, including a construction attaining the bounds in closure. For crystal B the minimum cap on the absolute c-axis moment exceeds $8.87\,\mu_B$ if the configuration contribution cannot decrease with field, or $3.40\,\mu_B$ if it can. These are necessary conditions, not a demonstration that the mechanism operates. Version 1 also gave an explicit three-manifold dipolar model for crystal A. It agreed in-sample with all 49 A symbols. It is withdrawn here, because its magnetization at 10 kOe rises between about 10 K and 2 K by at least 1.59 times (H∥c) and 2.36 times (H∥ab) the padded rise in published data on pure Sr₂RuO₄. I also give a nearly sharp bound on the narrow spectral contribution to B's separate 2 K longitudinal-field (LF) data.

These are conditional statements about digitized rates and digitized magnetization, with a deterministic error budget below. The defect species, equilibration, line-shape assumptions and common origin of TF and LF remain open. No explicit microscopic realization of the occupancy mechanism is proposed in this revision.

## 1. What was measured and what is tested

Let $B$ denote nominal applied field in tesla, $T$ temperature in kelvin and $R$ the fitted exponential rate in units of $10^{-3}\,\mu{\rm s}^{-1}$. Subscripts on $R$ give **mT**. A and B are separate unstrained crystals. [Table I and Figs. 2–6](https://arxiv.org/pdf/2611.27240#page=4) put their zero-temperature c-axis bulk critical fields at 74.0 and 71.7 mT. The 80, 200, 500 and 1000 mT TF data used here are normal-state data. The two lower fields occur on both crystals. The two higher fields occur on A. Only the 2 K panel of Fig. 6 on B enters the LF analysis. No vortex subtraction, zero-field to TF conversion, or inference from a superconducting-state LF curve is used.

### Digitization and error convention

The input is the vector artwork of [arXiv:2611.27240v1](https://arxiv.org/abs/2611.27240v1), PDF retrieved through the unversioned PDF link, 1,349,779 bytes, SHA-256
**5cdda26e7f3b1bdb7b7aeb0d0aed0d656e17590b16d054f2d1b39dd2e6570832**.
Object numbers below refer to that byte sequence. Underlying histogram data are available by request according to the preprint. They are not inputs here.

To reproduce the extraction, inflate the Flate streams of PDF objects 722 and 723. Work before the common drawing transform in each clipped panel, with $y$ increasing downwards. Read $y$ at the move to the leftmost point of each circular marker (four cubic arcs). Pair markers in drawing order with the two vertical error segments of the same series. Use $x$ and the *starting* $y$ values $u,v$ of these two move–line paths. Their other ends run to the marker. Series in drawing order in object 722 are A black/red/blue/green (80/200/500/1000), then B red/black (200/80). In 723 take only the lower red series. Ignore legends and the continuous fit paths. The verifier embeds these coordinates, sorted by abscissa. It retains all repeated symbols, including both A 200 mT measurements near 1.2 K.

| Panel | Count | Zero line $z$ | Drawing units per rate unit $s$ | Horizontal calibration |
|---|---:|---:|---:|---|
| 5a | 49 | 1968 | 35.45 | $x=441+1012.5T$ |
| 5b | 33 | 3858 | 37.30 | same |
| 6b | 11 | 3624 | 36.75 | $x\simeq668+(1594/3)\log_{10}(B_{\rm mT}/0.1)$ |

The vertical major ticks at rate 20 are at 1259, 3112 and 2889. Define $r=(z-y)/s$, $e=(v-u)/(2s)$. I use nominal TF temperatures rounded to the nearest 0.01 K, and nominal LF fields (see embedded table). These assignments agree to within two horizontal drawing units or 1% in LF field. Comparisons at the same temperature assume matched setpoints. A sharp physical change within an unresolved mismatch can invalidate them.

The main **two-bar box** for each point is

$$
I_i(k)=[r_i-k e_i-0.12,\ r_i+k e_i+0.12],\qquad k=2 .
$$

Here $e_i$ is half the plotted vertical bar. The additional 0.12 rate units allow roughly four drawing units for digitization, including the marker offset and rounding. This is a specified sensitivity tolerance. It cannot cover unknown experimental systematics by construction. Repeated points must be met simultaneously. No independence, Gaussian errors, confidence level or exact relation of the bars to standard errors is assumed. Contrasts and candidate parameters were chosen **after** inspecting the plots. Their margins are deterministic and have no discovery significance attached. A point outside a box could be an ordinary fluctuation. All numerical exclusions refer to the specified boxes and setpoints.

## 2. How a dilute distribution produces the TF rate

Use the secular high-field approximation, with a single effective muon environment and independent marked Poisson sources in three-dimensional continuum space. A source at $r\hat n$ has projected field $C f(\hat n)/r^3$ with a state-dependent mark. Set $C=\mu_0/(4\pi)$ and $f=3n_z(\hat n\cdot\mathbf m)-m_z$ for a magnetic dipole. The angular frequency constant is $\gamma_\mu$. For density $\rho$, conditioning on the Poisson count in a finite shell and summing its generating function gives the log modulus of the TF characteristic function. Taking the shell limits gives

$$
-\log |P_+(t)|=\rho\int d\Omega\int_0^\infty r^2\,dr\,
{\mathbb E}[1-\cos(\gamma_\mu t C f/r^3)]
=\frac{\pi\rho\gamma_\mu |t| C}{6}\int d\Omega\,{\mathbb E}|f| .
\tag{1}
$$

The integrand is nonnegative. Substitute $u=|\gamma_\mu t C f|/r^3$ and use $\int_0^\infty(1-\cos u)du/u^2=\pi/2$ (integration by parts and the Dirichlet integral). The phase can depend on sample shape. Equation (1) only needs the modulus. This uses the established [random dipole Lorentzian limit](https://arxiv.org/abs/quant-ph/0406178). Lattice cutoffs round the very early decay, and nearby strong fields can violate the secular approximation. Treating an experimental fitted exponential as (1) is an explicit physical hypothesis.

Two limits matter.

* **Frozen during each muon event.** The rate averages an absolute value. Changing the probabilities of $+\mathbf m$ and $-\mathbf m$ alone has exactly zero effect. This sign invariance of the Poisson modulus even survives a fixed exclusion volume. A static mechanism needs changes in magnitude, axis, occupancy, spatial correlations or coupling to change the width.
* **Mean moment at each fixed location.** If fast local motion leaves only a time-averaged vector parallel to a fixed axis, replace $\mathbf m$ by its thermal mean before taking the absolute value. Independent species then add positive multiples of their mean polarizations. This limit neglects extra dynamical decay. It is the precise sense of passive polarization tested next.

For a time-dependent independent mark the same Poisson argument replaces $|t f|$ by $|\int_0^t f(s)\,ds|$ inside the expectation. The two limits need not exhaust finite-window fits. In particular, a field-sensitive switching time can evade both.

## 3. Two tests without fitting a crossover temperature

### 3.1 Crystal A and monotone scaling

Consider the following rate class with a positive measure, $a,\theta\ge0$ and each $F$ nondecreasing,

$$
R(B,T)=b(B)+g(T)+\int F\!\left(\frac{a B}{T+\theta}\right)d\nu .
\tag{2}
$$

The response function may vary across species. Assume $b(0.20)\ge b(0.08)$ and $g$ nonincreasing in temperature. No ordering of $b(0.50)$ is required. At every $\theta$,
$0.08/(0.50+\theta)\le0.20/(1.20+\theta)$. Thus $R_{80}(0.50)-R_{200}(1.20)\le g(0.50)-g(1.20)$. Meanwhile $R_{500}(0.20)-R_{500}(1.20)\ge g(0.20)-g(1.20)$. Consequently

$$
C_A=R_{80}(0.50)-R_{200}(1.20)-R_{500}(0.20)+R_{500}(1.20)\le0 .
\tag{3}
$$

The four rates are approximately 30.23, 21.71, 32.90 and 36.71, using the narrower of the two 1.20 K bars at 200 mT. Meeting both bars entails meeting this one. The central contrast is **12.329**, with minimum **2.622** over the boxes. If the only violated assumption is the field background ordering, one needs $b(0.08)-b(0.20)\ge2.622$. The high-field control matters because an arbitrary field-independent cooling enhancement could otherwise explain the first difference.

### 3.2 Crystal B with both backgrounds free

Allow arbitrary nonnegative $b(B)$ and $g(T)$, even a nonmonotone $g$. Restrict the scaling terms in (2) to independent Brillouin polarizations of arbitrary spin, including the classical Langevin limit. Distributed moment, fixed easy-axis projection, nonnegative screening offset $\theta$, and mixtures are allowed. Put $D(T)=R_{200}(T)-R_{80}(T)$. I obtain

$$
C_B=D(1)-D(0.60)-0.26\, R_{200}(1.90)\le0 .
\tag{4}
$$

The subtraction of field differences removes both backgrounds. The last rate bounds the remaining polarization from above at a reference temperature. The data give $D(1)\simeq17.00$, $D(0.60)\simeq-3.70$, $R_{200}(1.90)\simeq22.61$. The central contrast is **14.817**, with minimum **2.561** over the boxes. Raising the bar multiplier from 2 to 2.436 still leaves a positive margin. At $k=2$ extra independent absolute biases of about 0.60 rate units per point could exhaust that margin if coherently signed. The 0.6 and 1 K pairs deserve replication.

**Proof.** Use the common generator

$$
h(x)=\coth x-x\,{\rm csch}^2 x,\qquad h(0)=0 .
$$

For spin $J>0$ the normalized Brillouin function is $\int_{1/(2J)}^{1+1/(2J)}h(sx)\,ds$ by differentiating $s\coth(sx)$. Integrating instead from 0 to 1 gives the Langevin function. It suffices by positivity to treat $h$. It increases to 1 since $h'=2\,{\rm csch}^2 x\,(x\coth x-1)>0$, and is concave since $h''$ has the sign of $3\sinh t-t\cosh t-2t$ for $t=2x$. Its power series has zero linear and cubic coefficients and negative higher odd coefficients. Also $h'(0)=2/3$.

Set $r=5/2$, $G(x)=h(rx)-h(x)$. For the low-field argument $x$ at 1 K, the one at 0.60 K is $y=x(1+\theta)/(0.60+\theta)$. The high-field argument at 1.90 K is at least $(25/19)x$. The following slightly enlarged domain suffices,

$$
G(x)-G(y)\le 0.26 h(1.30 x),\quad 0\le x\le y\le1.68x .
\tag{5}
$$

For $x\le1/5$, $r h'(0.84)>2/3$ gives $G'\ge0$ up to $y$. For $x\ge4$, $G(x)-G(y)\le1-h(4)<0.26h(4)$. Both scalar bounds are enclosure checks. In the middle let $N=1200$, $i=\lfloor Nx\rfloor$. Cover $y$ by cells $j=i,\ldots,\lceil1.68(i+1)\rceil-1$ including the last right endpoint. An upper bound on the left is

$$
h(r(i+1)/N)-h(i/N)
-\min_j\{h(rj/N)-h((j+1)/N)\}.
$$

Compare to $0.26h(\lfloor2.6 i\rfloor/(2N))$. The verifier uses outward exponential bounds and a rolling minimum, with positive slack above 0.0027 throughout these 4560 cells. Integrating (5) proves (4). This covers arbitrarily many species without a grid on their moments or offsets. It does not cover cooperative interactions, positive Weiss temperatures in $T-\Theta$, or arbitrary temperature-dependent weights.

A useful caution is that B at 200 mT rises from 32.91 at 0.80 K to 39.83 at 1 K, by at least 1.074 even in the boxes. A strictly monotone cooling curve already has difficulty here. Equation (4) allows this entire reversal to be present in a common temperature background.

## 4. Crystal B and the smallest moment compatible with static reweighting

### 4.1 From a Hamiltonian to a sharp two-field constraint

Consider independent defect complexes. Each may have arbitrarily many energy levels. A time-reversed pair has zero-field energy $E$ in kelvin, a positive statistical weight, c-axis moments $\pm m\mu_B$ with $0\le m\le M$, and the same nonnegative projected width weight $w$ for both signs. Field-independent eigenstates and a linear Zeeman term give paired weights proportional to

$$
e^{-E/T}\cosh(\kappa m B/T),\qquad \kappa=\mu_B/k_B .
$$

Nonmagnetic levels are included. The configurations equilibrate between measurements and stay fixed over a muon trace. Widths add as in (1). Nonnegative, temperature-independent offsets $\beta_L,\beta_H$ at the two fields are allowed. Any field-independent temperature contribution counted as part of the variable signal must obey the same total width budget when one is imposed.

Let $x,y$ be the rates after offset subtraction at $B_L=0.08$ and $B_H=0.20$ T at the same temperature. Write

$$
Q=Q_T(M)=\frac{\cosh(\kappa M B_H/T)}{\cosh(\kappa M B_L/T)} .
$$

The ratio of unnormalized weights is in $[1,Q]$, by differentiating its logarithm with respect to $m$. Thus

$$
x/Q\le y\le Q x .
\tag{6}
$$

For pure on/off dipoles, or more generally when the conditional mean width is nondecreasing in $m$ within each species, the lower bound improves to $x\le y$. Indeed the covariance of two increasing functions of the same variable is nonnegative by averaging the product of their differences on two independent draws. I call the latter class **upward**. The **either-direction** class permits, for instance, a large Zeeman moment coupled weakly to the probe. It is a more permissive model of the local coupling.

Now suppose the sum of species' maximum widths including density factors is at most $W$. One may add unused capacity of zero width. For a species normalize the width to $p\in[0,1]$ and denote the field weight ratio by $q$. The high-field odds of the expected fraction are
$\mathbb E_L[pq]/\mathbb E_L[(1-p)q]\le Q\,\mathbb E_L[p]/(1-\mathbb E_L[p])$.
By concavity of the resulting map, averaging over species weighted by capacity gives

$$
y\le \Phi_Q(x)=\frac{WQx}{W+(Q-1)x} .
\tag{7}
$$

The reverse bound follows by exchanging fields and using $Q/q$. In the upward class $x\le y\le\Phi_Q(x)$. There is no assertion that the maximum **observed** width equals $W$.

**Sharpness across temperatures.** At one temperature the upper boundary in (7) is achieved by two levels, a zero-width nonmagnetic level and a full-width magnetic pair of moment $M$. Choose their weight ratio at $B_L$ to give probability $x/W$ of the pair. An always-active or always-inactive mixture gives $y=x$ with the same $x$. Splitting capacity between these constructions fills the interval. Reversing which level is bright gives the lower boundary in the either-direction class, where brightness is allowed to be independent of moment.

The same finite set of spectra can approximate all these choices at once on **any finite temperature grid**. Refine the species splits into common subfractions by taking the product of the splitting proportions at the different temperatures. Each subfraction now has a desired one-temperature model at each $T_i$. Give it the union of those finite level blocks. With $s=1/T$ and $s_i=1/T_i$, multiply the entire statistical weight of block $i$ by

$$
\exp[K(2s_i s-s_i^2)] .
$$

This only changes constant weights and energies, which can all be shifted by a common constant. At $s_i$, every other block loses a factor $\exp[-K(s_i-s_j)^2]$ relative to block $i$, before its fixed finite partition factors. This works simultaneously at both fields as $K$ tends to infinity. Endpoints can be reached in closure, and positive real degeneracies can be approximated by ratios of integers. For upward response one can keep a fixed c-axis dipole of size $M$ in every bright level. The price can be extreme energy spreads, degeneracies and finely tuned crossovers. The construction proves a limit on identifiability under these assumptions, with no assertion of chemical plausibility. Letting $W$ grow yields (6) in closure. Unmatched temperatures constrain only the observed field, since the two variable rates can be chosen equal there.

### 4.2 Eliminating the offsets and evaluating the bound

At one temperature write the low and high boxes as $[l,U]$ and $[h,V]$. For unlimited capacity subtract the smaller offset from both offsets and add it to both variable rates, preserving (6) and any upward ordering. Thus $d=\beta_H-\beta_L$ suffices, with offsets $((-d)_+,d_+)$. Set $q=Q$ in the either-direction class and $q=1$ for upward response. Intersection of the shifted rectangle with $y\le Qx,\ x\le qy$ gives

$$
\begin{aligned}
d&\ge \begin{cases} h-QU & h\ge QU \\ h/Q-U & h<QU,\end{cases}\\
d&\le \begin{cases} V-l/q & l\le qV \\ qV-l & l>qV .\end{cases}
\end{aligned}
\tag{8}
$$

Indeed for $d\ge0$ use $h-d\le QU$ and $l\le q(V-d)$, and for $d\le0$ use $h\le Q(U+d)$ and $l+d\le qV$. Enforce $d\ge-U,\ d\le V$ at all available fields. These conditions suffice by interval overlap after clipping at zero. Intersect over the 33 B observations, with no interpolation.

The table brackets the **infimum** of the allowed maximum c-axis moment in $\mu_B$ per independently reweighted complex. The verifier proves an empty intersection at each left endpoint, and positive room at the right. Slack and continuity give the open brackets. The [CODATA value of $\kappa$](https://physics.nist.gov/cgi-bin/cuu/Value?mubskk) is enclosed by 0.67171 and 0.67172 K/T.

| Bar multiplier with pad | Either direction, unlimited | Upward, unlimited |
|---:|---:|---:|
| 1 | (4.46, 4.48) | (16.54, 16.55) |
| 2 | (3.40, 3.41) | (8.87, 8.89) |
| 2.5 | (2.79, 2.81) | (5.69, 5.71) |

At two bars, deleting **any one temperature**, including all its observations, still requires $M>1.54$ or $M>5.02$, respectively. In the upward case the 0.60 K pair limits how much of the field splitting can be an offset. The 2 K splitting is costly in Zeeman energy because $B/T$ is small. These bounds concern a moment cap, not the typical moment, the spin of a single Ru ion, or a concentration estimate.

For a finite width budget the two-bar upward results are

| $W$ in rate units | Infimum bracket in $\mu_B$ | Low-field offset for upper witness |
|---:|---:|---:|
| 45 | (12.87, 12.88) | 5.226 |
| 60 | (10.78, 10.80) | 0 |

Here is the finite-capacity certificate. Write $\beta=\beta_L$ and $d_*= \min_T(V-l)=2.11855\ldots$ at 0.60 K, so $d\le d_*$. At a matched temperature where $0\le U-\beta\le W$, necessity of (7) gives

$$
h-U-d_*\le \Phi_Q(U-\beta)-(U-\beta).
\tag{9}
$$

For $W=45$ at $M=12.87$, the right side at 1 K is too small at $\beta=5.226$ and decreases for smaller $\beta$. At 2 K it is too small there and decreases for larger $\beta$. For $W=60$ at $M=10.78$, the 2 K check alone at $\beta=0$ excludes all $\beta\ge0$. These directions follow from the decreasing derivative $QW^2/[W+(Q-1)x]^2-1$ of $\Phi_Q(x)-x$. A negative $U-\beta$ is already impossible. At each upper endpoint use the tabulated $\beta$ and $d=d_*-0.0001$. Clip the shifted boxes to $[0,W]$ and replace a missing one by $[0,W]$. For clipped intervals $[a,b],[c,d']$, strict $a<d'$ and $c<\Phi_Q(b)$ together with positive interval lengths suffice by monotonicity and continuity. The verifier checks all temperatures. These are conditional budget examples. Magnetometry or defect-density data would be needed to fix a budget.

### 4.3 An energy constraint independent of the moment bound

The reversal on B has an additional implication if it survives replication. Keep the temperature-independent spectra and width weights of Section 4.1. At 200 mT include Zeeman energies in the level energies, expressed in kelvin. Suppose that within **each** complex their span is at most $\Delta$. Different complexes may have arbitrarily different energy origins.

For $s=1/T$ each positive rate contribution $f$ is a ratio of two positive sums of Boltzmann factors. Twice differentiating its logarithm gives

$$
(\log f)''={\rm Var}_{\rm width}(E)-{\rm Var}_{\rm Gibbs}(E)
\ge-\Delta^2/4 .
$$

The first distribution weights each level additionally by its width. The variance bound follows by taking the second moment about the midpoint of the energy range. Thus $\exp(\Delta^2s^2/8)f(s)$ is log-convex. This property survives summation or integration by Hölder's inequality, including a constant offset. It need not survive an arbitrary temperature-dependent background outside the equilibrium model.

At $s=1$ the interpolation weights on $5/6$ and $5/4$ are $3/5$ and $2/5$. Let $u,w$ be the upper rate endpoints at 1.20 and 0.80 K, and $v$ the lower one at 1 K. The log-convexity condition requires

$$
v^5\le u^3 w^2 \exp(5\Delta^2/192).
$$

The endpoints are approximately 33.325, 35.844 and 36.918 for $u,w,v$. The inequality fails at $\Delta=3.74$ K. Hence at least one contributing complex needs more spectral range than this at 200 mT, independent of its absolute energy origin.

For a **single** species with equal width for all active configurations and zero width for all inactive ones there is a stronger interpretation. With constant offset $\beta$ and full species width $W$, the log odds $\log[(R-\beta)/(W+\beta-R)]$ equal the difference of the log active and log inactive partition functions. The same second derivative bound now uses only the **inactive** energy span. Its log-odds peak must be at least as high above the interpolated endpoints as the peak in $\log R$, because both endpoints are lower and the log-odds derivative with respect to $R$ is at least $1/R$. Thus the inactive spectrum alone needs span greater than 3.74 K. A single inactive energy cannot work on B, even if every energy and degeneracy in the active sector is refitted.

## 5. The version-1 model for crystal A, and why it is withdrawn

Version 1 gave one explicit realization of the occupancy mechanism, fitted to crystal A. Review pointed out that its magnetization disagrees with published data on pure Sr₂RuO₄. This section states the model, derives its magnetization at 10 kOe, digitizes the published curves and compares them. The result is a withdrawal. Sections 3, 4 and 6 do not use this model.

### 5.1 The model and its in-sample agreement

Poisson-distributed defects have three groups of configurations with fixed zero-field energies and multiplicities. The state lasts longer than the muon measurement and can equilibrate during the experimental dwell.

| Configurations | Energy divided by $k_B$ in K | Multiplicity | Projected dipolar width when fully occupied |
|---|---:|---:|---:|
| In-plane, five each on $+a,-a,+b,-b$ | 0 | 20 | 33.51 |
| Nonmagnetic | 2.04 | 135 | 0 |
| c-axis, two signs | $3\mp16.65B$ | 17 per sign | 33.51 |

Here $B\parallel c$. The c-axis moment is $m_c=16.65/\kappa\simeq24.79\,\mu_B$. The in-plane moment is $m_{ab}=m_c\,2\pi/(3\sqrt3)\simeq29.97\,\mu_B$. This ratio gives equal widths, since the angular averages of $|f|$ in (1) for unit moments along $c$ and in-plane are $4/(3\sqrt3)$ and $2/\pi$. Version 1 wrote "both signs on tetragonally related axes" for the in-plane group. The bounds below hold for every in-plane field direction, so they also cover the diagonal choice of axes. With an independent width proportional to $|B|$, the TF prediction is

$$
J=1.70e^{-3/T}\cosh(16.65B/T),\quad N=6.75e^{-2.04/T},\qquad
R=3.28|B|+33.51\,\frac{1+J}{1+J+N}.
\tag{10}
$$

Direct substitution gives these in-sample bounds without the 0.12 pad. The parameters were chosen after a simplex search on the same symbols.

| TF in mT | Symbols | Maximum $\lvert R-r_i\rvert/e_i$ |
|---:|---:|---:|
| 80 | 9 | 1.859 |
| 200 | 18 | 1.809 |
| 500 | 11 | 1.731 |
| 1000 | 11 | 1.582 |

The sum of squared scaled residuals is below 58.261. In-sample agreement does not test the model. The magnetization test below does.

### 5.2 The magnetization that the model implies

For c-axis point dipoles, (1) gives the saturated rate $\lambda_{\rm sat}=\gamma_\mu\mu_0\rho m_c\,2\pi/(9\sqrt3)$. With $\lambda_{\rm sat}=0.03351\,\mu{\rm s}^{-1}$ and [the muon frequency constant](https://www.psi.ch/sites/default/files/import/lmu/EducationLecturesEN/Chapter3-MuoniumSpectroscopy.pdf#page=1) $\gamma_\mu/(2\pi)$ in [135.53,135.55] MHz/T, the saturation magnetization $M_{\rm sat}=\rho m_c\mu_B$ obeys $\mu_0M_{\rm sat}\in[97.615,97.630]$ µT. Only the product $\rho m_c$ enters the width, so the split between density and moment does not change this. In-plane states carry $r M_{\rm sat}$ with $r=2\pi/(3\sqrt3)$.

A field along $c$ has no linear Zeeman coupling to the in-plane states. The longitudinal magnetization is

$$
\frac{M_c}{M_{\rm sat}}=\frac{1.70e^{-3/T}\sinh(16.65B/T)}{1+J+N}.
\tag{11a}
$$

A field in the plane at angle $\phi$ from $a$ has no linear coupling to the Ising c-axis states. Put $x=16.65\,rB/T$, $p=x\cos\phi$ and $q=x\sin\phi$. Then

$$
\frac{M_\parallel}{rM_{\rm sat}}=
\frac{[\cos\phi\sinh p+\sin\phi\sinh q]/2}{[\cosh p+\cosh q]/2+1.70e^{-3/T}+6.75e^{-2.04/T}} .
\tag{11b}
$$

The SQUID measures this component along the field. By the symmetries $\phi\to-\phi$ and $\phi\to\pi/2-\phi$, $0\le\phi\le\pi/4$ suffices.

For molar units I use the [lattice constants of Gardner et al., Physica C 252, 303 (1995), Table 2](https://warwick.ac.uk/fac/sci/physics/research/condensedmatt/supermag/pubs1995/physicac_vol252_pp303.pdf#page=4). At 5 K they give $a=3.8627(4)$ Å and $c=12.7176(8)$ Å. At 300 K they give $a=3.8720(3)$ Å and $c=12.7345(7)$ Å. With two formula units per I4/mmm cell, I take the molar volume $V_m=N_Aa^2c/2$ between the 5 K values minus three standard errors and the 300 K values plus three. This gives $V_m\in[57.08,57.53]$ cm³/mol. In CGS units $M=10^4\mu_0M/(4\pi)$ emu/cm³ with $\mu_0M$ in tesla. At $H=10$ kOe the saturated value is therefore $M_{\rm sat}V_m/H\in[0.4434,0.4470]\times10^{-3}$ emu/mol.

**Lemma (monotone in temperature).** At $B=1$ T, (11a) and, for $0\le\phi\le\pi/2$, (11b) decrease strictly as $T$ increases.

*Proof.* Let $s=1/T$ and $\beta=16.65$ K/T. For (11a), the reciprocal is $(e^{3s}+6.75e^{0.96s})/(1.70\sinh\beta s)+\coth\beta s$. The logarithmic $s$-derivative of the first term is at most $3-\beta\coth\beta s<0$. The second term also decreases. For (11b), let $P$ be its numerator and $D=[\cosh p+\cosh q]/2$. At 1 T, $p=\beta rs\cos\phi$ and $q=\beta rs\sin\phi$. The reciprocal of (11b) is $D/P+(1.70e^{-3s}+6.75e^{-2.04s})/P$. $P$ is positive and increases with $s$, so the second term decreases strictly. Since $dD/ds=\beta rP$ and $dP/ds=\beta r[\cos^2\!\phi\cosh p+\sin^2\!\phi\cosh q]/2$, the sign of $d(D/P)/ds$ is that of $P^2-D[\cos^2\!\phi\cosh p+\sin^2\!\phi\cosh q]/2$. Cauchy–Schwarz and $\sinh^2\le\cosh^2$ give
$(\cos\phi\sinh p+\sin\phi\sinh q)^2\le(\cosh p+\cosh q)(\cos^2\!\phi\cosh p+\sin^2\!\phi\cosh q)$.
So this sign is not positive. $\square$

The lemma lets one temperature pair bound all pairs. If $T_{\rm lo}\le2.25$ K and $T_{\rm hi}\ge9.5$ K, the model rise $M(T_{\rm lo})-M(T_{\rm hi})$ is at least its value at 2.25 K and 9.5 K. The verifier encloses all exponentials with outward rational rounding. It encloses the in-plane minimum over $\phi$ with 200 cells in $t=\tan(\phi/2)\in[0,0.4143]$, which covers $0\le\phi\le\pi/4$. In each cell it uses the exact rational parametrization $\cos\phi=(1-t^2)/(1+t^2)$, $\sin\phi=2t/(1+t^2)$. It bounds the numerator and the denominator of (11b) separately by monotonicity in $\cos\phi$ and $\sin\phi$.

| Field at 10 kOe | Model rise, 10 K to 2 K | Model rise, any $T_{\rm lo}\le2.25$ K and $T_{\rm hi}\ge9.5$ K |
|---|---:|---:|
| $H\parallel c$ | [0.2985, 0.3009] | ≥ 0.2871 |
| $H\parallel[100]$ | [0.4283, 0.4319] | |
| $H\parallel[110]$ | [0.2946, 0.2971] | |
| every in-plane direction | | ≥ 0.2762 |

Units are $10^{-3}$ emu/mol. These enclosures confirm the reviewer's estimates of 0.30 for $H\parallel c$ and 0.43 for $H\parallel ab$ with $H\parallel a$. Along [110] the in-plane value is lower, about 0.295. No in-plane direction brings it below 0.276 in the windows.

### 5.3 Published magnetization of pure Sr₂RuO₄

[Minakata and Maeno, arXiv:cond-mat/0101367v1](https://arxiv.org/abs/cond-mat/0101367v1), report SQUID (Quantum Design MPMS) DC magnetization of Sr₂Ru₁₋ₓTiₓO₄ crystals. Their Fig. 1 shows $M/H$ at $H=10$ kOe for (a) $H\parallel c$ and (b) $H\parallel ab$, including pure Sr₂RuO₄ ($x=0$). The text says the pure normal state shows "almost isotropic magnetization with weak temperature dependence". The in-plane direction for $x=0$ is not stated. The lemma and the in-plane minimum make the comparison independent of it.

The input is the PDF from https://arxiv.org/pdf/cond-mat/0101367v1, 431,235 bytes, SHA-256
**366a87dcba5bc5c748291338d23bffb9355a06cc0f07b75d763813ad05a97789**.
Fig. 1 is vector art in the content stream of page 6 (object 94). I use stream units before the common 0.1 scale, with $y$ increasing upwards.

| Panel | $y$ at $M/H=0$ | Units per $10^{-3}$ emu/mol | $x$ at 1, 10, 100 K |
|---|---:|---:|---|
| (a) $H\parallel c$ | 5037.27 | 360 | 1735.19, 2606.39, 3479.99 |
| (b) $H\parallel ab$ | 3225.27 | 720 | 1730.39, 2601.59, 3472.79 |

These values come from the major tick strokes. The factor two between panels agrees with the caption. Temperature is interpolated logarithmically within each decade. The lowest symbols then fall at 1.798 K and symbols at 2.003 K and near 10.03 K appear, which agrees with an MPMS sweep starting at 1.8 K. The position of a symbol is the centre of the bounding box of its subpaths.

Panel (a) has five symbol series. These are circles (376), open squares (122), open triangles (166), filled symbols (203) and '+' symbols (509). The '+' series is the lowest curve at low temperature, from 0.95 to 1.20. It is the curve just above the label "Sr₂RuO₄ (x = 0)", so it is the pure crystal. It contains two sweeps that agree within 0.014 wherever both have a symbol at the same abscissa. One isolated '+' symbol is drawn between the 10.4 K and 56 K points of the first sweep. It sits at 2.03 K with $M/H=1.057$, which is the value of the neighbouring 10.2–10.4 K points. I keep it. It cannot raise the maximum used below. Panel (b) has four series. The open-triangle series (311 symbols, 0.865 to 1.088) lies between Sr₂TiO₄ near zero and the circles labelled $x=0.03$. It is the pure crystal.

Take every pure-crystal symbol with temperature certified in [1.75, 2.25] K or in [9.5, 10.5] K. The published rise is at most the largest low-window value minus the smallest high-window value. I add 0.02 to each of the two symbols. This pad is 7.2 drawing units in (a) and 14.4 in (b). For comparison, the symbol half-height is 6 units and the coordinates lie on a 2.4-unit grid.

| Pure Sr₂RuO₄, 10 kOe | Symbols, low / high window | Largest minus smallest | With pads |
|---|---:|---:|---:|
| $H\parallel c$ | 11 / 20 | 0.1400 | ≤ 0.1800 |
| $H\parallel ab$ | 5 / 11 | 0.0767 | ≤ 0.1167 |

Units are $10^{-3}$ emu/mol. This confirms the reviewer's reading of "about 0.15 or less in either direction".

### 5.4 Comparison and decision

Write the measured $M/H$ as a host term plus the model's defect term. Assume that the host term does not decrease on cooling from the high window to the low window. Then the measured rise is at least the model rise. The verifier finds:

* $H\parallel c$: model rise ≥ 0.2871, published rise ≤ 0.1800. The ratio is at least 1.59.
* $H\parallel ab$, every in-plane direction: model rise ≥ 0.2762, published rise ≤ 0.1167. The ratio is at least 2.36.

At exactly 10 K and 2 K, without pads, the numbers are 0.30 against 0.14 for $H\parallel c$. For $H\parallel ab$ they are 0.29–0.43 against 0.077. The H∥c conflict alone does not depend on the in-plane part of the model.

The conflict is robust to the following changes:

1. **Digitization.** The H∥c conflict survives any per-symbol pad below 0.0735, which is 26 drawing units in (a).
2. **Temperature assignment.** The lemma covers every pair of symbols in the two windows.
3. **Molar volume.** The full interval [57.08, 57.53] cm³/mol is used.

For consistency, at least one of these, or a combination with the same total effect, would be necessary:

1. The host susceptibility would have to fall on cooling by at least 0.107 (H∥c) and 0.159 (H∥ab) between the windows. That is about 10% and 16% of its value. I know of no evidence for such a fall in pure Sr₂RuO₄, and I do not assume one.
2. The muon would have to couple to each moment at least 1.59 times (c-axis) and 2.36 times (in-plane) more strongly than a point dipole, so that a smaller $M_{\rm sat}$ gives the same width. Such a coupling is outside the model, and nothing here supports it.
3. Crystal A would have to differ from the published pure crystal. Its own rise would have to exceed the padded published rise by the factors above, at least 1.59 (H∥c) and 2.36 (H∥ab).

The last point needs care. The μSR preprint reports dc magnetization at 10 mT and 1 T on pieces from the same growth rods ([arXiv:2611.27240v1, Sec. IV B 3, citing Fig. S4 of its Supplementary Information](https://arxiv.org/pdf/2611.27240#page=9)). It estimates about 600 ppm SrRuO₃ and 1.3% Sr₃Ru₂O₇ signatures for sample A. The Supplementary Information is not in the arXiv v1 files. I checked the 14-page PDF and the source archive, which holds only the TeX file, seven figure PDFs and a build note. So crystal A's own 1 T curve could not be compared. An impurity phase with a non-monotone susceptibility could in principle hide part of a Curie-like rise in one crystal. I have not quantified this and do not rely on it. The preprint also states that the low-temperature increase of $\Lambda$ "is observed in all samples". It adds that sample C, with the weakest impurity signatures, shows a comparable or larger increase. An explanation that needs crystal-specific impurity phases would therefore not account for an effect seen across samples.

**Decision.** The model of Section 5.1 is withdrawn as an explanation of the normal-state relaxation in pure Sr₂RuO₄. With it I withdraw the following claims of version 1:

* its half-occupation temperatures (1.20–8.51 K);
* the predicted magnetization step of about 98 µT near 180 mT;
* the additional TF targets at 300 and 500 mT.

The in-sample table in Section 5.1 remains a true statement about a curve, but it is not evidence for the model.

What remains is unchanged. Contrast (3) on A and the B results of Sections 3.2 and 4 do not use this model. The bounds of Section 4 are necessary conditions for the reweighting class. Magnetization data can only remove more models from that class. I have not derived a combined bound for that class, because its spectra and width budget are unrestricted.

Any future realization must pass this magnetization check. A rough guide follows from the point-dipole normalization of (1). A change $\Delta M$ in c-axis magnetization corresponds to fully polarized c-axis dipoles of width $33.51\,\Delta M/M_{\rm sat}$. So the padded H∥c bound allows at most 13.61 rate units of such polarized width to appear between the windows at 1 T, under the host assumption above. The withdrawn model has $33.51\,\Delta M_c/M_{\rm sat}$ in [22.55, 22.56] between 10 K and 2 K.

## 6. What the 2 K longitudinal scan can establish on its own

The LF observable is a decay fitted with the spin initially parallel to the field. There is no reason to insert it as a second TF linewidth. As a concrete dynamic test, suppose that at 2 K this fitted rate can be written as a **positive sum of Lorentzians in field**, with a possible constant,

$$
L(B)=\int_{(0,\infty]} \frac{h^2}{h^2+B^2}\,dA(h),\qquad dA\ge0 .
\tag{12}
$$

Only in this section both $B$ and half-field $h$ are in mT. This is the spectral shape from weak-coupling exponential correlations, by integrating $e^{-t/\tau}\cos(\gamma_\mu Bt)$ over positive time, with $h=1/(\gamma_\mu\tau)$ in consistent units. A direct feasible example for all eleven points is

$$
L(B)=\frac{33}{1+(B/0.22)^2}+\frac{6}{1+(B/10)^2}.
$$

Its largest scaled residual is below 1.445. This is a shape test. In particular a slow mode need not satisfy the motional-narrowing condition behind a perturbative rate formula.

**Claim.** Of the rate at 0.075 mT at least **42.107%** must come from $h<1$ mT in (12), even with two bars and the digitization pad. This limit is tight within 0.013 percentage points. In the correlation-time interpretation the threshold corresponds to about 1.17 µs.

**Proof.** Normalize the contributions to $L(0.075)$ to a probability distribution on $z=h^2$. Set $x=0.075^2$, $a=0.1^2$, $b=0.5^2$, $u=0.004$. The mean of $r_v(z)=(z+x)/(z+v)$ is $L(\sqrt v)/L(0.075)$. A majorant of the fast fraction indicator is

$$
{\bf1}_{z\ge1}\le
P(z)=\frac{(1+a)(1+b)}{(1-u)^2}\frac{(z-u)^2}{(z+a)(z+b)}
=A+D r_a(z)+E r_b(z).
\tag{13}
$$

It is nonnegative everywhere, equals 1 at 1, and both factors $(z-u)/(z+v)$ are positive and increasing for $z\ge1$. The coefficients follow by clearing denominators and evaluating at $-x,-a,-b$. For $K=(1+a)(1+b)/(1-u)^2$ they are the cyclic evaluations of $K(v+u)^2/[(w-v)(s-v)]$ on $(v,w,s)=(x,a,b),(a,x,b),(b,x,a)$. Thus $D<0<E$. For lower and upper box endpoints denoted by superscripts, the numerator $D L^-_{0.1}+E L^+_{0.5}$ is positive. The fast fraction is at most

$$
A+\frac{D L^-_{0.1}+E L^+_{0.5}}{L^-_{0.075}}<0.57893 .
$$

Conversely $L(0.075)=31.704$ and normalized weights 0.5788 at $h=1$ and 0.4212 at $h=0.0622$ satisfy every box. For each field the predicted value is $31.704\,\mathbb E[r_{B^2}(z)]$. This near-extremizer is a mathematical witness for (12). It is especially unsafe to assume weak coupling for its narrow component without raw time traces.

For comparison, in secular weak-coupling dynamics with the same field direction and a field-independent noise process the exponential coherence decay has rate $R_2=R_\phi+L(B)/2$, since population relaxation damps the off-diagonal density matrix at half the total transition rate. With field-independent pure dephasing this is nonincreasing under (12). Yet B at 2 K has $R_{200}\simeq24.33$ and $R_{80}\simeq14.22$ with disjoint two-bar boxes. This rules out that restricted common passive bath. A field-dependent background, different axes, static inhomogeneity or field-tuned spectra invalidate this comparison. The LF bound alone says nothing about the fraction of the **low-temperature TF increment** that is static.

## 7. Interpretation and next observations

The [posing study, Sec. IV](https://arxiv.org/pdf/2611.27240#page=8) already identifies dilute sources, magnetic regions at defects, slowing and modified muon sampling as possibilities. Its static dilute-field discussion and the classical Poisson line shape are prior ingredients. The additional results here are the rate inequalities (3)–(5), the sharp inverse constraint with unknown offsets and finite width budget, a magnetization consistency test, and the two-sided LF fraction certificate. The magnetization test withdrew the only explicit occupancy model of version 1. An [adjacent Commons result on PC-8551](https://github.com/OpenRSI-Foundation/physics-commons/issues/7049) studies local muon motion with a prescribed field scale. The present tests address different hypotheses.

A priority for B is to repeat the matched 80 and 200 mT scans at 0.60, 0.80, 0.90, 1.00, 1.90 and 2.00 K in interleaved field order. Publish the full time spectra, Gaussian–exponential fit covariance, magnetic history, background reference and thermometer offsets. The 0.8–1 K reversal can then be checked separately from the shifted crossover. Acquire LF and TF for the same field axis and temperature on this crystal, rotating the initial spin. Compare the TF modulus in early and late time windows after the nuclear and holder contributions are accounted for. Equation (1) predicts a window-independent exponential in its continuum limit. Switching within the window generally changes that prediction. The preprint reports dc magnetization at 1 T on pieces of the μSR growth rods (its Fig. S4). Numerical curves between 2 and 10 K for both field axes would let the check of Section 5 be applied crystal by crystal. That includes any future occupancy realization for A or B.

No assignment to a particular defect, structural environment, interaction or muon site follows from these calculations. In particular the LF witness and the TF occupancy class have not been derived from one joint microscopic noise process. No conclusion about broken time reversal in the superconducting phase is required.

## 8. Reproducibility and dependencies

The companion verifier contains the complete coordinate table. It uses integers and rational arithmetic. For exponential enclosures it halves a nonnegative argument to at most $1/8$, uses the degree-20 Taylor sum with tail bounded by the first omitted term divided by $1-x/22$, then squares with directed rounding at scale $10^{26}$. Negative arguments use reciprocals. The mesh in (5) uses repeated outward multiplication by the enclosed step exponential and the rational identity $h(z)=(E+1)/(E-1)-4zE/(E-1)^2$ for $E=\exp(2z)$. For the dipolar normalization the code encloses $\pi$ by the arctangent identity $16\arctan(1/5)-4\arctan(1/239)$ using alternating series, and encloses $\sqrt3$ by integer square root.

For Section 5 the verifier embeds the 47 pure-crystal symbols of Fig. 1 of arXiv:cond-mat/0101367 that fall in the two temperature windows, with the panel calibrations. It certifies the window of each symbol through enclosures of $10^u$ with $\ln10\in[2.302585092994045,2.302585092994046]$, and it rejects any symbol outside both windows. The moment ratio $2\pi/(3\sqrt3)$ is rounded outward to [1.20919, 1.20921] and checked against the $\pi$ and $\sqrt3$ enclosures. $1/\sqrt2$ is enclosed by [0.70710, 0.70711]. Cell values of $\cos\phi$ and $\sin\phi$ are rounded outward to six decimals. The script uses the lemma of Section 5.2 but does not prove it.

External inputs are the plotted coordinates of both preprints, field and temperature assignments, the Sr₂RuO₄ lattice constants, physical constants and the stated physical approximations. The analysis also uses standard calculus, Jensen's inequality, the Poisson generating function and the Dirichlet integral. The script verifies the finite inequalities, witnesses and enclosures. It does not independently authenticate the PDF, run an optimizer, formally prove the continuous arguments or validate any Hamiltonian experimentally.
