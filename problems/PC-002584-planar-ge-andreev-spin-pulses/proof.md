# Finite phase pulses for a planar Ge Andreev spin

**PC-2584 · Partial theoretical result · 19 December 2026**

The experimental question remains open on the evidence examined here. No purified junction was operated, no odd-spin time trace was supplied, and I have no measured Ge Ramsey time or evidence of a causal isotope advantage. This analysis addresses a narrower question. Can a single excursion of the superconducting phase still implement a Ramsey experiment and a complete spin inversion when switching takes several precession periods?

**Result.** In the single-harmonic odd-doublet model below, let $D=4E_{\rm SO}/h$ be the range of the longitudinal frequency term. For **every** prescribed monotone ramp of finite duration, with its time-reversed return, a suitable static effective field gives unit ideal Ramsey contrast at **any** chosen dwell splitting $`0<F<D`$. In the same model the leading resonator spin separation at readout is at least $\lambda^2(D/2)\sqrt{1-(F/D)^2}$. For $`F>D`$ the sharp upper bound on single-visit spin transfer is $(D/F)^2$, reduced further by a constraint on readout. These statements require two freely tunable Zeeman components and an isolated coherent doublet. They do not require a sudden or infinite-time Landau–Zener approximation.

For a fitted Ge spin-orbit scale and a **design** frequency of 684 MHz, I give three waveforms with certified ideal spin-flip probability above $0.999999999$. Even with reproducible vector distortions up to 30 MHz a separate calibration of the two ramp durations suffices for exact balance in one example. These are numerical tolerances and existence results for a Hamiltonian. Laboratory fidelities require leakage, noise, initialization and detector measurements.

## 1. What has been measured

- The linked [Pita-Vidal et al. review, §§5.4, 6 and outlook](https://arxiv.org/abs/2512.23336v2) discusses the III–V spin bath and the motivation for Ge. In InAs, [Hays et al., Fig. 4](https://arxiv.org/abs/2101.06701) obtained $T_{2R}=18\pm1$ ns with Raman pulses and heralding. Their 684 MHz spectroscopy in Fig. 2 was at a **different bias**. [Pita-Vidal et al., Figs. 2–3 and supplement G](https://arxiv.org/abs/2208.10094) obtained $11\pm1$ ns with direct drive at about 11.5 GHz in a dot junction. The two experiments provide reference points. Their different operating conditions preclude a matched comparison.
- The other linked source, [Fabris et al., Fig. 5 and §§S10, S13–S14](https://arxiv.org/abs/2602.21364v4), measured subgap states and Zeeman splittings in Ge with a granular Al contact. The quoted drive rate is a model estimate. Spectroscopy fixes $g^Tg$, leaving a possible gate-dependent spin rotation undetermined. The two-lead readout calculation uses an illustrative cotunneling amplitude. I do not combine those separate configurations into a measured drive/readout pair.
- [Shah et al., Figs. 2–4 and Eqs. (3)–(8)](https://arxiv.org/abs/2612.27392v1) report planar Ge junction parity and spin spectroscopy and a 76 MHz vacuum splitting. Their Fig. 3 fit gives $E_{\rm SO}/h=347$ MHz and the text gives a junction zero-point phase near 0.13. The spin widths of $19.0\pm1.5$ and $16.7\pm1.2$ MHz and the cavity width of $4.2\pm0.2$ MHz refer to the Fig. 4 study, with different settings. Vacuum splitting measures spin–photon hybridization. A Ramsey sequence tests the phase memory of a prepared spin.
- [Michel Pino et al., §§IV.2, V–VI](https://arxiv.org/abs/2612.29201v1) already propose baseband hops, including a sudden orthogonal-axis phase flip at $`|\mathbf E_Z|=2E_{\rm SO}`$ in the sine case, and calculate model coherence times. Their phase-dependent Zeeman term is treated separately in §3. Double passage interference itself is standard [Shevchenko, Ashhab and Nori](https://arxiv.org/abs/0911.1917). The extension here is the fixed-frequency finite-ramp theorem, its sharp high-frequency counterpart with a readout constraint, and explicit pulse and uncertainty certificates. The analysis uses established interferometry and hopping principles.

## 2. Model and observable

Use cycles/ns (GHz) for frequencies, ns for times, and a fixed spin basis. Project onto two odd-parity states of one junction. Remove a scalar energy, irrelevant to spin dynamics. Following the sine model of Shah et al., set

```math
 H(\varphi)/h=\tfrac12\mathbf v(\varphi)\cdot\boldsymbol\sigma,\qquad
 \mathbf v=(b,0,c+A\sin\varphi),\qquad A=2E_{\rm SO}/h>0,\quad D=2A.
```

Here $b\ge0,c$ are transverse and parallel Zeeman frequencies relative to the spin-orbit axis. The doublet must persist along the whole path. Assume the delivered phase is controlled independently of these frequencies, and there is no extra time-dependent basis term. A static coil flux sweep alone does not establish that capability. One implementation would use a pulsed local flux line with a calibrated transfer function, independent field control, and checks for other subgap levels and induced electric drive.

Write $R=+\pi/2$ for the preparation/readout point and $W=-\pi/2$ for the waiting point. Denote the lengths $|\mathbf v_R|=G$, $|\mathbf v_W|=F$, both positive, and unit directions $`\mathbf n_R,\mathbf n_W`$. Each splitting has zero first phase derivative at its endpoint. One visit means a monotone ramp $R\to W$, a dwell $\tau$, and the reversed ramp $W\to R$. Use the upper eigenstate initially for the calculation. Spin inversion has the same probability from the lower state by two-dimensional unitarity.

Let $U$ be the outward unitary in real orthonormal endpoint eigenbases, upper state first. A product of short evolutions by real symmetric Hamiltonians has transpose equal to the reversed product, so the return matrix is $U^T$, including the real basis changes. Put $p=|U_{21}|^2$. In the product

```math
 U^T\mathrm{diag}(e^{-i\pi F\tau},e^{i\pi F\tau})U
```

the two terms in the off-diagonal entry both have modulus $\sqrt{p(1-p)}$. Consequently for a fixed calibratable phase $\alpha$,

```math
 P_{\rm flip}(\tau)=V\sin^2(\pi F\tau+\alpha),\qquad V=4p(1-p). \tag{1}
```

The entire interval $[0,V]$ is reached within one dwell period. Balance ($p=1/2$) prepares an equal coherent superposition in the $W$ basis and the return analyzes it. A further half period swaps the bright and dark settings. A single visit gives a continuously tunable polar angle at $R$, and waiting at $R$ gives arbitrary azimuth. When balanced these operations prepare any pure spin state. They also synthesize any one-qubit unitary up to a scalar phase, since diagonal phases before and after a two-dimensional unitary with prescribed transition modulus can set the remaining two Euler angles.

For different outward and inward unitaries with off-diagonal probabilities $p,q$, the extrema are
$(\sqrt{p(1-q)}\pm\sqrt{q(1-p)})^2$.
Independent balance therefore suffices even if transpose symmetry fails.

## 3. Sharp geometric bounds

Let $`\delta=\arccos(\mathbf n_R\cdot\mathbf n_W)`$. For $`b>0`$ the field direction travels along a meridian through exactly $\delta$ on a monotone ramp. The Bloch vector $\mathbf r$ obeys $\dot{\mathbf r}=2\pi\mathbf v\times\mathbf r$. Its angle to the instantaneous axis can change by at most the angular length traveled by that axis. Indeed, differentiating $\mathbf n\cdot\mathbf r$ gives only $\dot{\mathbf n}\cdot\mathbf r$, bounded in modulus by $|\dot{\mathbf n}|\sin\angle(\mathbf n,\mathbf r)$. The angle bound extends through collinear points by continuity or by splitting the path into constant-axis evolutions and applying the spherical triangle inequality. This proves

```math
 2\arcsin\sqrt p\le\delta,\qquad
 \cos\delta=\frac{b^2+c^2-A^2}{GF},\qquad
 \sin\delta=\frac{D}{F}\frac bG. \tag{2}
```

The first bound also holds for monotone jumps by the same triangle inequality. Equality is attained by a sudden switch. At $b=0$ evolution is diagonal in a fixed basis and the endpoint signs determine $p$ directly.

### Below the threshold

Fix $`0<F<D`$. Use the following field curve with dimensionless parameter $x$,

```math
 b=\frac{2Fx}{1+x^2},\qquad c=A-F\frac{1-x^2}{1+x^2},\qquad
 0\le x\le x_*=\sqrt{\frac{D-F}{D+F}}. \tag{3}
```

It fixes the wait frequency exactly. At $x=0$ the endpoint vectors point oppositely and $p=1$. This limiting diagonal trajectory may cross zero gap, but its unitary exists and only endpoint projectors enter $p$. At $`x_*`$ the axes are orthogonal, so (2) implies $p\le1/2$. The propagator is continuous along (3) for any fixed finite waveform, since its change in norm is bounded by $`\pi\int|\Delta\mathbf v|\,dt`$ by variation of constants. The endpoint projectors are continuous too. Thus some $`0<x\le x_*`$ gives $p=1/2$ and has gap at least $`b>0`$ throughout. There is no uniform lower bound on that gap as ramps become arbitrarily slow. In fact for any fixed $`b>0`$ a smoothly slowed ramp can approach adiabatic following.

### Readout and the high-frequency obstruction

Let $\lambda$ multiply $a+a^\dagger$ in the fluctuating junction phase. At $R$ the first derivative of the **spin Hamiltonian** vanishes. The quadratic term in the expansion has spin expectation $\mp h\lambda^2 A(c+A)(a+a^\dagger)^2/(4G)$. Since $\langle n|(a+a^\dagger)^2|n\rangle=2n+1$, the leading separation of the two resonator frequencies is

```math
 S=S_0\,|c+A|/G,\qquad S_0=\lambda^2 A,\qquad
 (S/S_0)^2+(F/D)^2\sin^2\delta=1. \tag{4}
```

A scalar junction shift cancels in the difference. This is the diagonal, weak-fluctuation result away from degeneracies such as a two-photon resonance. It does not bound higher orders or other levels. In particular, at $`F<D`$ one always has $S\ge S_0\sqrt{1-(F/D)^2}$. The lower limit is attained at orthogonal axes. Simultaneous strong readout and vanishing first-order flux sensitivity are thus possible within this model.

For $`F>D`$, $`\mathbf v_R=\mathbf v_W+D\hat z`$ gives $`\mathbf v_R\cdot\mathbf v_W\ge F(F-D)>0`$, so $`\delta<\pi/2`$. From (1)–(4), for $S\ge s$ with $`0\le s<S_0`$,

```math
 V\le\sin^2\delta\le (D/F)^2[1-(s/S_0)^2]. \tag{5}
```

Even unequal monotone ramps have maximal transfer $\le\sin^2\delta$ by the angle bound twice. The bound is sharp as a supremum. Put $m=s/S_0$, choose $\mathbf n_R=(\sqrt{1-m^2},0,m)$ and $G=Dm+\sqrt{F^2-D^2(1-m^2)}$. This gives $|\mathbf v_R-D\hat z|=F$ and equality in the geometric step. Shrinking the ramp times to zero approaches equality in (5) with an optimized dwell. At $F=D$ and nonzero endpoints, $`\mathbf v_R\cdot\mathbf v_W=G^2/2>0`$ still excludes a perfect single visit. The unrestricted supremum there is one as $G\to0$.

**Number of visits.** For fixed reciprocal ramps set $\beta=\arcsin\sqrt V$. One visit takes the north pole at $R$ to any polar angle in $[0,2\beta]$. No input changes its polar angle by more than $2\beta$, since the inverse image of the pole is at most that far from the pole. Intervening waits at $R$ change only azimuth. Conversely, before each visit orient the state on the meridian opposite the inverse image of the pole, so that its polar angle increases by the chosen step until it reaches $\pi$. Hence the exact minimum for inversion is $\lceil\pi/(2\beta)\rceil$ if $`V>0`$, infinite otherwise. This argument counts excursions, allowing arbitrary nonnegative dwell and inter-visit waits. It optimizes neither total time nor decoherence.

For $A=0.694$ GHz and $\lambda=0.13$, $S_0=11.7286$ MHz. At $F=11.5$ GHz the unrestricted $V$ ceiling is $0.01456744\ldots$. With $s=10.2$ MHz it is $0.00354973\ldots$. The minimum counts are respectively **13 and 27** with freely tunable fields and arbitrarily fast finite ramps. The verifier brackets both suprema strictly between successive $\sin^2(\pi/(2n))$ thresholds, so sufficiently fast finite ramps attain these integer counts. The lower bounds hold even with varying monotone ramp speeds by (2). These conclusions are conditional on the extrapolated sine model and phase-only visits. Resonant gate drive, additional harmonics or nonmonotone control can change them.

### A calibration test for a more general Ge Hamiltonian

The cosine spin term in [Michel Pino et al., Eq. (1)](https://arxiv.org/abs/2612.29201v1) can invalidate the meridian argument and the readout formula. There is still a way to use **scalar spectroscopy** to test for finite ramps giving full control. Assume a fixed physical spin frame with

```math
 \mathbf v(\varphi)=\mathbf z+\mathbf a\sin\varphi+\mathbf d\cos\varphi,\qquad
 f(\varphi)=|\mathbf v(\varphi)|,
```

where $\mathbf z,\mathbf d$ vanish at zero field and $\mathbf a$ is field independent. These three frequency vectors need not be coplanar. Take $A=|\mathbf a|$ from zero-field $f(R)$, and take $G,F$ and the remaining spectrum at the working field. Suppose

```math
 F^2+G^2<4A^2,\qquad m=\min_{[W,R]}f>0. \tag{5a}
```

Then for **each direction** of a linear phase ramp there is a finite positive duration giving a balanced splitter. Allow separate durations and choose the dwell for inversion. The endpoints may have different splittings. The test requires control of ramp speed and independent verification of readout in this more general model.

**Proof and explicit bracket.** In the zero-time limit the transition probability is
$`p_0=(1-(F^2+G^2-4A^2)/(2FG))/2>1/2`$ by the endpoint triangle. Let $M=\max_{[W,R]}f$. The rotating Bloch vector moves in Euclidean norm by at most $2\pi MT$ in a time $T$, so $p(T)\ge p_0-\pi MT$. For a long ramp parametrize its field by $u\in[0,1]$ and put $\mathbf n=\mathbf v/f$, $\mathbf B=(\mathbf n\times\mathbf n')/(2\pi f)$, with prime denoting $d/du$. Since $`\mathbf r'=2\pi T f\,\mathbf n\times\mathbf r`$,

```math
 (\mathbf n\cdot\mathbf r)'=\mathbf n'\cdot\mathbf r=\mathbf B\cdot\mathbf r'/T,\qquad
 2p(T)\le\frac{|\mathbf B(0)|+|\mathbf B(1)|+\int_0^1|\mathbf B'|\,du}{T}.
```

The inequality follows by integration by parts with initial alignment. In fact $|\mathbf z|^2=(F^2+G^2)/2-A^2$ and $|\mathbf d|^2=(f(0)^2+f(\pi)^2)/2-|\mathbf z|^2$, where the arguments of $f$ here are phases. Hence $L=\pi\sqrt{A^2+|\mathbf d|^2}$ bounds $|\mathbf v'|$ by Cauchy–Schwarz, and $\pi L$ bounds $|\mathbf v''|$. Differentiating $\mathbf B=\mathbf v\times\mathbf v'/(2\pi f^3)$ shows that the numerator in the last inequality is at most

```math
 K=\frac{(2+\pi)L/m^2+3L\int_0^1 |f'|/f^3\,du}{2\pi}.
```

Here $f'$ differentiates the gap along the ramp. The integral is half the total variation of $f^{-2}$. Thus any $`T_{\rm short}<(p_0-1/2)/(\pi M)`$ and $`T_{\rm long}>K`$ bracket balance by continuity, in either direction. A conservative version replaces the integral by $L/m^3$. For example with mutually orthogonal vectors of lengths $|\mathbf z|=A/2$, $|\mathbf d|=A/4$, $A=0.694$ GHz, one has $p_0=0.8$, $m^2=5A^2/16$, $M=2m$. There is one minimum between equal maxima, so the integral is $1/m^2-1/M^2$. The verifier gives $`p(0.1\,{\rm ns})>0.556`$ and $`K<17.57`$ ns. Both legs can therefore be balanced between 0.1 and 18 ns in this example. The long end of a sufficient bracket may well exceed an actual device's useful coherence window.

**What spectroscopy misses.** With $|\mathbf a|$ fixed, the other two lengths above and the sine, cosine and second sine Fourier coefficients of $f^2$ determine the three mutual dot products. Equality of these Gram matrices gives an isometry between the spans (equal vector combinations have equal squared norm), extendible to an orthogonal map in three dimensions. Proper rotations leave all crossing probabilities invariant. For an improper map $O$, the Bloch generator for $O\mathbf v$ is the negative of the generator for $\mathbf v$ conjugated by $O$, because cross products change orientation. The evolution is therefore the conjugate of the inverse of the **reverse-path** evolution, as seen by reversing a product of short rotations. Taking the endpoint dot product swaps the two crossing probabilities. Thus the unordered pair for a given duration is identifiable in this model. This argument would fail for arbitrary phase-dependent spin-frame rotations, or for terms proportional to the phase velocity. Test the assumed harmonic form and place error margins on (5a) and the bracket before using a fit as a certificate.

## 4. Explicit finite pulses and retuning tolerance

Use (3) at $F=0.684$ GHz and the above $A,\lambda$ as exact design inputs. For a ramp of length $T$, define $u=t/T$ and deliver

```math
 \varphi(t)=\arcsin Q(u),\qquad
 Q(u)=1-70u^4+168u^5-140u^6+40u^7 .
```

Here $Q'=-280u^3(1-u)^3$ and $Q(1-u)=-Q(u)$. The phase itself has zero endpoint velocity because $1-|Q|$ vanishes to fourth order. The return uses $-Q$. Choose the field from the listed **exact** $x$ and use the listed dwell. Other columns are rounded.

| $T$ (ns each way) | $x$ | $b$ (GHz) | $c$ (GHz) | $G$ (GHz) | $p$ | $\tau$ (ns) | $S$ (MHz) | $V$ if left at $`x_*`$ | Visits at $`x_*`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.41120 | 0.481164 | 0.207855 | 1.022184 | 0.499994 | 1.25346 | 10.348 | 0.878439 | 2 |
| 2 | 0.27166 | 0.346090 | 0.104019 | 0.869834 | 0.499995 | 0.44228 | 10.760 | 0.425583 | 3 |
| 5 | 0.15561 | 0.207842 | 0.042342 | 0.765113 | 0.499987 | 1.12969 | 11.288 | 0.011737 | 15 |

The direct round-trip check gives $`P_{\rm flip}>0.999999999`$ in **each retuned row**. The last columns instead allow the best dwell while holding the field at the sudden-switch choice. At 5 ns the latter needs 15 visits for inversion. This is a comparison within one model with identical ramp shapes. A dwell error $\Delta t$ at a true maximum costs $V\sin^2(\pi F\Delta t)\le(\pi F\Delta t)^2$ in probability, so even 5 ps can cost about $1.15\times10^{-4}$. The many digits in the certificate test the computation.

### A calibration guarantee for distorted pulses

Fix the first row's field and allow each ramp duration to vary continuously over $[0.5,2]$ ns. Suppose for each duration the actual frequency vector differs from the nominal one everywhere by at most $\epsilon=0.030$ GHz in Euclidean norm. The errors may be out of plane and different on the two legs. Require reproducible continuous dependence on duration, common actual endpoints independent of direction and duration, and unitary two-level evolution. A bound for the change of either crossing probability is

```math
 |\Delta p|\le \pi T\epsilon+
 \frac\epsilon2\left(\frac{1}{G-\epsilon}+\frac{1}{F-\epsilon}\right). \tag{6}
```

Indeed, a unit vector's change under normalization is at most $\epsilon/(|\mathbf v|-\epsilon)$ by integrating the differential of normalization on the connecting segment. The rank-one projector changes in operator norm by half this, which bounds the probability change for either the final test or the initial pure state (the projector difference has eigenvalues of opposite sign and equal magnitude). The two propagated Bloch vectors from the same input differ by at most $2\pi T\epsilon$ by variation of constants with an orthogonal propagator, contributing half that in probability.

At 0.5 ns, $`p>0.60608`$ and the error is below 0.08518. At 2 ns, $`p<0.26060`$ and the error is below 0.22655. The nominal reverse leg has the same probabilities. Both perturbed legs must therefore cross $1/2$ independently. Recalibrate the phase and dwell frequency after balancing. This permits a changed $F$ if the endpoints shift. It guarantees neither a fixed open-loop timing nor protection against stochastic noise. A direct test is to prepare an eigenstate at one end, ramp once and measure populations at the other end, repeating in both directions. At $W$ the analogous separation is $S_0|c-A|/F$, nonzero for the listed rows.

### How the numerical enclosures work

The accompanying Python verifier uses only integers and rational numbers, including for the evolution. It starts the Bloch equation with the unnormalized vector $\mathbf v_R$ of length $G$. On each cell in a local coordinate $s\in[0,1]$, the equation is $Y'=\Omega(s)\times Y$ with $`\Omega=2\pi\,(\text{cell duration})\,\mathbf v`$. A polynomial $Y$ of degree 27 is built by the coefficient recurrence with rounding down to multiples of $10^{-32}$. End values become the next initial values. **Every** coefficient of the defect $Y'-\Omega\times Y$, including terms above degree 26, is computed exactly for the rational approximation of $\pi$. Orthogonality of the exact propagator makes the accumulated Euclidean error at most the initial rounding plus the sum of the integrated defect norms. Each monomial on $[0,1]$ has integral at most one, so the sum of absolute scalar coefficients suffices. This total is checked below $10^{-19}$ on every trajectory.

For completeness, $16\arctan(1/5)-4\arctan(1/239)=\pi$ follows by the tangent addition law ($\tan(4\arctan(1/5))=120/119$ and the difference angle before multiplying by four lies in $`(0,\pi/2)`$). Alternating sums enclose $\pi$ within $10^{-30}$ of the rational used. Integer square roots round down with error below $10^{-32}$. The sudden-field comparison uses $`c_*=A-F^2/D`$ and $`b_*=\sqrt{A^2-c_*^2}`$. For all the numerically integrated trajectories in the table and perturbation test the duration is under 13 ns, vector lengths below 2 GHz and endpoint lengths above 0.68 GHz. Hence the omitted generator error from $\pi$ and $`b_*`$ contributes less than $2\cdot10^{-28}$ to the propagated vector by the same integral bound. The crossing probability is $(1-Y\cdot\mathbf v_W/(GF))/2$, with $G^2$ and $\mathbf v_R$ replacing $GF$ and $\mathbf v_W$ on return. The square-root and input errors in these expressions are below $10^{-29}$ apart from propagation (each denominator exceeds 0.46 and the squared-length error is below $2\cdot10^{-32}$). Padding each probability by $10^{-16}$ thus suffices. Trigonometric test bounds use alternating Taylor tails. For the noise test the exponential series through degree 32 at arguments in $[0,1]$ has tail at most $`(1/33!)/(1-1/34)<10^{-34}`$. Adding half a period to the first dwell deliberately fails the bright-state test, with $`P_{\rm flip}<10^{-9}`$.

## 5. Initialization and a time-domain readout test

Seek nuclear-spin depletion in the Ge well **and** the barriers, with measured residual isotope fractions. [Enriched Ge/SiGe growth](https://arxiv.org/abs/2306.04052) and [purified planar hole-spin measurements](https://arxiv.org/abs/2606.28695) motivate this choice. A normal hole dot and an odd Andreev doublet can sample different baths. The spectral fit used here does not establish the same parameters after purification.

Identify the odd ground-state valley by tracking the neighboring singlet branches, the spin transition and field/phase dispersion. Check the even and higher-state excitation gaps along the pulse and record leakage under the actual waveform. At $R$ the conditional lower-spin equilibrium probability is $`1/(1+e^{-hG/(k_BT_{\rm eff})})`$, over 0.992 for row 1 **if** $T_{\rm eff}=10$ mK. The constants used are the SI defining values $h=6.62607015\times10^{-34}$ J s and $k_B=1.380649\times10^{-23}$ J/K. This excludes even population. Measure the state distribution, spin lifetime and parity dwell times directly. Herald the lower spin with a first readout, empty the resonator, and use a calibrated bright visit to prepare the opposite spin. Verify both preparations by repeated readout, including a no-pulse control. A dispersive pull does not by itself demonstrate a single shot.

**Conditional detector calculation.** To specify a falsifiable operating target, take an ideal linear one-port readout from vacuum with linewidth $w=\kappa/(2\pi)$ between 4.0 and 4.4 MHz. Assume an even line at the odd midpoint. In the fundamental cosine model the scalar curvatures there vanish. Real higher harmonics, internal loss, and a transmission geometry can invalidate this assumption. This detector is an illustrative design, separate from the reported notch measurement. For a midpoint probe let $d$ be twice the detuning in linewidth units. The three hypotheses give $d=0,\pm S/w$. Normalize the incoming wave to one. In scaled time $u=\kappa t/2$ let $a'=1-(1+id)a$, $a(0)=0$, with reflected wave $1-2a$. Solving and averaging to $y=\pi w t_m$ gives

```math
 r_d=1-\frac{2}{1+id}+\frac{2(1-e^{-(1+id)y})}{y(1+id)^2}.
```

For $t_m=500$ ns, $`y>6.28`$ and the last term has magnitude below $0.32/(1+d^2)$. By (4), $`2.31< S/w<2.94`$. The two steady spin responses are $4|d|/(1+d^2)$ apart, and the spin-to-even distance is $2|d|/\sqrt{1+d^2}$. Subtracting both transient bounds for each pair leaves all three distances above 1.11. For a calibrated complex Gaussian observation of density $(N/\pi)e^{-N|z-r_d|^2}$, projection onto a line joining two means gives pairwise confusion probability at most $\frac12 e^{-N|\Delta r|^2/4}$ (integrate the shifted Gaussian on the positive half-line). The nearest-mean error over two competitors at $N=20$ is therefore below 0.0022 for a static state. Here $N$ is an effective signal-to-noise parameter in this normalization. No photon budget, attainable amplifier efficiency or absence of backaction is inferred. With an exit hazard bounded by $\gamma$ during measurement, add at most $1-e^{-\gamma t_m}$ for trajectories that jump. A measured confusion matrix including jumps, ringing and preparation errors is necessary.

Record the complete time-stamped initial/final three-state histograms. Randomize dwell times, interleave reference preparations, measure the cavity ring-down, and check whether the two spin probabilities oscillate in opposition at the spectroscopic $F$ while the even fraction does not. Vary $F$ to reject an electronics transient. Also test an adiabatic ramp, deliberate randomization of dwell phase, and off-valley pulses. A loss of odd probability alone cannot establish spin control.

## 6. Ramsey time and what a comparison could establish

### Separating spin coherence from parity loss

In the $W$ energy basis let the normalized surviving spin have transverse Bloch component $`r_x+i r_y=C(t)e^{2\pi iFt}`$, choosing the preparation phase as zero. Define $`T_2^*`$ by the first $1/e$ crossing of $|C(t)|/|C(0)|$ for a specified ensemble and acquisition bandwidth. Relaxation of spin coherence is included. If conditioning on no parity loss, report that convention and the unconditional signal separately. An exit followed by re-entry can pass a final odd test. Bound these events with dwell records, avoid assuming equal escape rates for the two spins, and do not identify final odd with uninterrupted survival without validation.

For a balanced analyzer the returned spin difference measures an equatorial projection, independent of longitudinal population. This follows by rotating the readout pole back through the analyzer, which gives polar angle $\pi/2$. To obtain both quadratures, calibrate analyzer axes at $0,\pi/2,\pi,3\pi/2$ in the $W$ frame. The control construction after (1) works with $R,W$ interchanged for additional analyzer rotations. Keep the tested free interval fixed and characterize extra pulse errors. Alternatively a dense dwell sweep directly measures the carrier in (1), but extracting an envelope from one trace then needs a bandwidth or fit assumption.

In an ideal calibrated experiment let $d_\theta$ be the unconditional spin population difference after analysis along azimuth $\theta$, with the even outcome scored zero. If the common final odd weight is $s(t)$ and analysis is loss-free, then

```math
 \frac{d_0-d_\pi+i(d_{\pi/2}-d_{3\pi/2})}{2}
 =s(t)C(t)e^{2\pi iFt}.
```

The two differences reject offsets common to opposite analyzer phases. Invert a validated three-state response matrix before taking differences and propagate its uncertainty. A phase-dependent odd weight or a nearly singular response invalidates this simple estimator. Even with loss the left side yields the unnormalized coherence of the surviving odd block under the stated analyzer model. Report the normalized and unnormalized versions, $T_1$, parity survival and any herald selection. For example, pure erasure at rate $\gamma$ and no dephasing produces an apparent raw time $1/\gamma$ with constant conditional contrast. No spin lifetime follows from a resonator ring-down time.

### A sharp noise budget

Suppose during the dwell $C(0)=1$ and

```math
 C(t)=e^{-\rho t}\,\mathbb E\exp\left(2\pi i\int_0^t X(u)\,du\right),
```

where $\rho\ge0$ includes homogeneous decoherence (e.g. $1/(2T_1)$ for relaxation alone) and $X$ is real classical longitudinal frequency noise in GHz, centered after deterministic phase subtraction, with rms at most $\sigma$ at every time. No assumption on its temporal correlation or Gaussianity is needed. Suppose state preparation and analysis do not select noise realizations. The exact condition guaranteeing $`T_2^*>t_0`$ **for every such process**, for $`\rho t_0<1`$, is

```math
 \sigma<\frac{\arccos\!\left(e^{\rho t_0-1}\right)}{2\pi t_0}. \tag{7}
```

To prove this, put $`Y=2\pi\int_0^t X(u)\,du`$. Cauchy–Schwarz gives $\mathbb E Y^2\le(2\pi\sigma t)^2$. The function $g(z)=\cos\sqrt z$ on $[0,\pi^2]$, continued as $-1$ thereafter, is nonincreasing and convex. Its second derivative in the interior is $(\sin a-a\cos a)/(4a^3)$ with $a=\sqrt z$. The numerator starts at zero and has derivative $a\sin a\ge0$, and the left slope at $\pi^2$ is zero. Thus
$\mathbb E\cos Y\ge\mathbb E g(Y^2)\ge g(\mathbb E Y^2)\ge g((2\pi\sigma t)^2)$.
Under (7) this gives $`|C(t)|>1/e`$ up to and including $t_0$. For necessity choose a constant offset throughout each shot, drawing its sign with equal probabilities and setting its magnitude at the threshold. It gives equality at $t_0$ and is allowed for any larger rms budget. If $\rho t_0\ge1$, zero noise already fails the strict guarantee.

For the illustrative rate $\rho=0.001$/ns the limiting rms is between **17.213 and 17.214 MHz** to exceed 11 ns, **10.494 and 10.495 MHz** to exceed 18 ns and **9.938 and 9.939 MHz** to exceed 19 ns. These are thresholds for a distribution-independent guarantee on the *total* longitudinal noise in the specified model. They are neither estimates of the Ge noise nor confidence limits on the III–V results. This bound concerns phase noise in the dwell. Gate errors correlated with the detuning, transverse noise, and changes in parity need their own tests.

### Why the new linewidths do not decide the question

Even within homogeneous steady-state Bloch theory the full width $w_s$ in cycles per time satisfies
$`\pi w_s T_2=\sqrt{1+\Omega^2 T_1 T_2}`$ for angular drive rate $\Omega$. Indeed, eliminating the transverse components at detuning $\Delta$ in angular units from
$\dot x=-x/T_2-\Delta y$, $\dot y=\Delta x-y/T_2-\Omega z$, $`\dot z=\Omega y-(z-z_{\rm eq})/T_1`$
gives a population change proportional to $`(1+\Delta^2T_2^2+\Omega^2T_1T_2)^{-1}`$. See also [Blais et al., Fig. 24](https://arxiv.org/abs/2005.12667). At the two central widths reported by Shah et al., the zero-power conversions $1/(\pi w_s)$ would be 16.75–16.76 and 19.06–19.07 ns, respectively, ignoring fit uncertainty. They are conditional lower limits **only in this homogeneous model at the respective biases**. For any larger $T_2$ one can choose $`T_1\ge T_2/2`$ and a drive rate satisfying the same linewidth. Slow drift, different averaging windows, probe backaction and non-Lorentzian intrinsic lines introduce further ambiguity. Neither number is a measured Ramsey time for this proposal.

### Identifying a hyperfine effect

A performance comparison requires fresh matched data in purified Ge, natural Ge and a III–V nanowire. Match spin splitting, effective temperature relative to splitting, parity conditioning, drive and readout duty, acquisition bandwidth and relevant gate, field and flux sensitivities as closely as possible. Record residual mismatches, relaxation and leakage. Randomize and replicate across devices and tuning points. A positive Ge versus III–V time difference alone cannot isolate a nuclear cause.

One quantitative control uses independent quasistatic Gaussian frequency shifts, with nuclear variance $v$ in natural Ge and $rv$ in purified Ge, $`0\le r<1`$ known, and other variance $u_j$ for device class $j$. This ratio requires a validated overlap and isotope model. Spinful barrier nuclei, leads and altered wave functions can spoil simple abundance scaling. Evidence for both Ge and Si nuclear contributions in hole dots is given by [Stehouwer et al.](https://arxiv.org/abs/2411.11526). For a centered Gaussian shift of variance $w$, completing the square in its Fourier integral gives $\exp(-2\pi^2 w t^2)$. Multiplying the independent factors yields

```math
 B_j(t)=\frac{-\log |C_j(t)/C_j(0)|-\rho_j t}{2\pi^2t^2},\qquad
 B_N=u_N+v,\quad B_P=u_P+rv .
```

The $B_j$ must be constant over positive delays for this fit. If independent information bounds $`|u_N-u_P|\le d`$, the exact feasible set is

```math
 v\ge0,\qquad v\le B_N,\qquad rv\le B_P,\qquad
 |B_N-B_P-(1-r)v|\le d .
```

Necessity follows by subtraction and sufficiency by setting $`u_N=B_N-v`$, $`u_P=B_P-rv`$. Thus $`B_N-B_P>d`$ forces a nuclear reduction if the set is nonempty. With equal other noise and homogeneous rates, reducing a positive nuclear variance strictly increases the crossing time by pointwise comparison. Without an independent mismatch bound even $v=0$ can explain any nonnegative fitted variances. Apply uncertainty intervals before claiming an effect and use an independent nuclear diagnostic such as isotope-specific echo spectroscopy. Attributing a Ge versus InAs difference additionally requires constraining the InAs bath and nonnuclear terms. No such measurements are present here.

## 7. Reproduction and scope

Run the companion verifier with Python 3.8 or later in the deliverable directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
```

The captured stdout is supplied alongside the verifier. It requires no network or external packages and rejects optimization mode. It checks the finite examples, perturbation brackets, count thresholds, illustrative readout and initialization inequalities, and noise and linewidth arithmetic. It cannot establish that a device obeys the Hamiltonian, that pulses are deliverable, or that spin and parity survive the experiment. The missing result is an actual time-domain demonstration and matched noise comparison on characterized junctions.
