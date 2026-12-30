# Controlling the microwave Stark shift in the positronium 2S spin flip

**PC-8394 (PC-008394) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A magnetic spin flip driven at 25.4 GHz has a companion electric drive. For linear, orthogonal fields the active triplet couples electrically to *two* fine-structure levels with equal weights, and the singlet couples to a third. In a specified decaying $n=2$ model, a residual peak electric field of about 60 V/cm alongside a 5 G magnetic drive gives a two-point frequency crossing **5.60 to 5.65 MHz low**. The result is for annihilation counts, including the counter-rotating drive. A quasienergy shift alone would not establish it.

We derive a four-frequency measurement that cancels the first-order effect of arbitrary local shifts proportional to power in a saturated rate model. We prove its optimality at fixed saturation and a lower bound on statistical noise allowing any finite scan under a stated robustness requirement. We then bound the response of the periodically driven atom including its P states. For an arbitrary common distribution over a specified field region, the four-frequency zero is within **0.028 MHz** of the bare interval in the periodic model with two active five-state blocks. A concrete standing-wave perturbation enlarges this to **0.066 MHz**. Separate bounds apply to a single estimate from four rates and to finite Poisson samples. These are design results for a proposed measurement. No 2S hyperfine events have been acquired here.

## 1. Experimental question and scope

Write $\nu_0=(E_{2^3S_1}-E_{2^1S_0})/h$. The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008394/) asks for direct observation in vacuum and about 0.25 MHz total uncertainty. Its theoretical 25424.67 MHz supplies a convenient reference $\nu_*$ only. We allow the true frequency to vary independently.

The [2018 proposal, Sections 2–3](https://arxiv.org/pdf/1805.05886) uses laser-prepared 2S atoms, a retuned standing microwave field, and the short lifetime and photon multiplicity of the singlet. The [2021 apparatus thesis, Chap. 4](https://www.research-collection.ethz.ch/server/api/core/bitstreams/558f3e19-1633-4998-8ee4-1040f98eac76/content) gives the following useful benchmarks.

* Equation (165) projects 55 triplet 2S atoms/s reaching the resonator. Sections 4.4.1–4.4.3 discuss multi-gauss fields, transit on the scale of 100 ns, locking the mode, and a measured cavity bandwidth around 1 MHz. The atomic line is about 160 MHz wide.
* Section 4.6.1, Eqs. (214)–(228), uses an independent magnetic two-level rate model for the active spin component, initially one third of an unpolarized beam. Equations (229)–(237) and Tables 13–14 project 0.064 signal and 0.014 background events/s at peak, 1.15% signal efficiency, 9.9 ppm statistical sensitivity in 12 weeks and an estimated 2.8 ppm systematic uncertainty. The last estimate uses a comparison to another experiment.

The magnetic model leaves open what the **electric component of the same drive** does to the two-photon frequency discriminator. We test that omission on a specified field distribution. Inferring the effect on the proposed apparatus would require a measured field map and trajectories. The [static-field $n=2$ analysis](https://doi.org/10.1103/PhysRevA.93.012506) and [observed microwave fine-structure asymmetries](https://doi.org/10.1103/PhysRevA.103.042805) provide related precedents. [Power-modulated combined error signals, Section III](https://tf.nist.gov/general/pdf/3095.pdf) already cancel light shifts using a calibrated slope scaling. We claim no priority for power modulation, subtraction of error signals, or the dynamic Stark effect. The contributions here are the saturation constraint and statistical limit below, and their quantitative test on this particular hyperfine observable with a uniform error certificate.

**Reading the bounds.** Section 2 specifies the atom and detection model. Section 3 uses a reduced model to design the scan and bound its cost. Sections 4–6 go back to the time-periodic model and do not assume the reduced line shape. Section 7 specifies the extra counting assumptions. Section 8 lists necessary experimental checks. Frequencies throughout are ordinary MHz, fields are peak amplitudes, and time is in microseconds.

## 2. Which states the microwave actually couples

### 2.1 Active subspace

Take $E$ along $x$, $B$ along $y$, zero static fields and a quadrature phase as in a standing wave. A convenient triplet basis is $|T_i\rangle=(\sigma_{e,i}-\sigma_{p,i})|S\rangle/2$ with $S$ the spin singlet. These vectors are orthonormal and transform as a Cartesian vector. The spin difference divided by two interchanges $S$ and $T_i$ and kills the orthogonal triplets for that component. Equal masses and opposite charges cancel the leading internal orbital magnetic moment. We retain electric and spin magnetic dipoles in the fixed $n=2$ manifold.

Use the order

$$
 t=|2S,T_y\rangle,\quad s=|2S,S\rangle,\quad U=|2P_x,T_y\rangle,\quad
 V=|2P_y,T_x\rangle,\quad p=|2P_x,S\rangle .
$$

On triplet P states the scalar, antisymmetric and traceless symmetric tensors have $J=0,1,2$ respectively. $U,V$ are off-diagonal. Their difference and sum give the $J=1,2$ eigenvectors after normalization. There is no $J=0$ component. The orbital dipole along $x$ preserves spin, with equal $tU,sp$ matrix elements. The spin dipole along $y$ preserves the orbital and connects $ts,Up$. These operations and the free Hamiltonian leave this block invariant. Hermiticity prevents the orthogonal complement from feeding either $s$ or $p$ in this block. This reduction would need to be redone for general polarizations.

In units of $h$, let $X_{ij}=|i\rangle\langle j|+|j\rangle\langle i|$. Put $d_1=13012.41$, $d_2=8626.71$, $d_p=11185.37$, the triplet S to triplet P$_{1,2}$ and singlet P gaps from the theory column of [Table I of the fine-structure compilation](https://arxiv.org/pdf/1705.10431). Keep those gaps fixed while varying $\nu_0$. Set

$$
 H_0=\operatorname{diag}(0,-\nu_0,-\bar d,-\bar d,-d_p)
          +\tfrac12(d_1-d_2)X_{UV},\qquad \bar d=(d_1+d_2)/2 .
$$

For frequency $f$ and local relative power $q$, write $B$ in G and $E_c=E_{\rm peak}/c_{\rm light}$ in G, both referred to full power. A signed $E_c$ includes a reversal. With phase $\phi=2\pi f t_{\rm lab}+\phi_0$ use

$$
 H(\phi)= H_0+\sqrt q\,[\,2.8 B\cos\phi\,(X_{ts}+X_{Up})
                 +2302 E_c\sin\phi\,(X_{tU}+X_{sp})\,]. \tag{1}
$$

The amplitudes are rounded model inputs. To check the electric scale, put $a_{\rm Ps}=2a_0$. In the relative coordinate the charge dipole has magnitude coefficient $e_{\rm el}$, and $\langle 2P_x|x|2S\rangle=-3a_{\rm Ps}$ up to phase. Indeed the dimensionless radial functions are $(2-r)e^{-r/2}/(2\sqrt2)$ and $r e^{-r/2}/(2\sqrt6)$, and the angular factor is $1/\sqrt3$. Integration gives $(2\cdot4!-5!)/24=-3$. Thus $6 e_{\rm el} a_0 c_{\rm light}10^{-10}/h$ lies between 2301.58 and 2301.59 MHz/G with [2022 constants, p. 1](https://physics.nist.gov/cuu/pdf/all.pdf). The spin coefficient is about $2\mu_B/h$ in corresponding units. The quoted bounds treat (1) as exact. Common changes in either coupling can equally be absorbed into a calibration of its field coordinate.

For an unpolarized beam one other entry state can feed a *different* singlet P cascade. The second block in order $|2S,T_x\rangle,P_{xx},P_{yy},P_{zz},|2P_y,S\rangle$ uses $P_{ij}=|2P_i,T_j\rangle$. On the three central states $H_0=-d_2 I-(18498.25-d_2)\mathbf 1\mathbf 1^t/3$ from the trace and traceless projectors, with the $J=0$ gap from the same Table I. Other diagonal energies are $0,-d_p$. The only electric link is the first to second state and the only magnetic link is the third to fifth, with coefficients as in (1). Entry with $T_z$ stays in $|2S,T_z\rangle,P_{xz},P_{zx}$ and feeds neither singlet. Together the three invariant subspaces exhaust all entry channels. We take the incident triplet density to be unpolarized and normalize yields per incident bright atom, so a second-block contribution is added with unit weight. Pure bright input also works. Other polarization fractions would need appropriate rescaling.

### 2.2 Size and sign before counting

Turn off the magnetic coupling and damping for this diagnostic only. Standard second-order perturbation in the two Fourier sidebands gives an energy correction $1151^2 E_c^2 F_f(d)$ for a signed gap $d$ and unit oscillator weight, where

$$
 F_f(d)=(d-f)^{-1}+(d+f)^{-1}.
$$

This follows by coupling the unperturbed vector to replicas at energies shifted by $\pm f$ with matrix element modulus $1151|E_c|$. The spin sectors decouple even at a spin crossing. At $f=\nu_0=\nu_*$ the singlet S is **below** the singlet P, so the triplet-minus-singlet coefficient is

$$
 C_E=1151^2\left[\tfrac12 F_f(d_1)+\tfrac12 F_f(d_2)+F_f(\nu_*-d_p)\right]
 \in[-141.153580,-141.153579]\ {\rm MHz/G^2}. \tag{2}
$$

The two contributions add. At $E_c=0.2$ G this term alone is about $-5.646$ MHz. Even at the electric node one must check how far the detected atoms stray from it. A local estimate based solely on $|C_E|E_c^2<0.25$ would require $|E_c|<0.043$ G (rounded up).

For scale, within nonrelativistic Coulomb theory the entire *other* P spectrum, continuum included, has small second-order weight at these frequencies. The same radial functions give $\langle x^2\rangle=(6!-4\cdot5!+4\cdot4!)/24=14$ in $a_{\rm Ps}^2$. Closure leaves $14-9=5$ after subtracting 2P. There is no 1P state. Even subtracting 30000 MHz from the $2\to3$ gap $(c_{\rm light}R_\infty/2)(1/4-1/9)$ leaves over $2.2\cdot10^8$ MHz. At 0.2 G an absolute two-level-difference bound for these remote terms is $4(5/9)(1151\cdot0.2)^2/(2.2\cdot10^8)<0.00054$ MHz. This auxiliary estimate bounds one perturbation coefficient only. It gives no all-orders truncation error for an atom outside (1).

### 2.3 Observable and loss convention

Use the full population rates divided by $2\pi$,

$$
 G=\operatorname{diag}(1.74,161.6,51.6,51.6,51.6).
$$

These include common removal 1.6 (mean residence 99.5 ns), intrinsic triplet and singlet annihilation 0.14 and 160, and P decay 50. They represent the roughly $1.14\,\mu$s, 1 ns and 3.2 ns scales in the [proposal, Fig. 1](https://arxiv.org/pdf/1805.05886) and [thesis, Sections 4.2 and 4.6](https://www.research-collection.ethz.ch/server/api/core/bitstreams/558f3e19-1633-4998-8ee4-1040f98eac76/content). All five rates, including the common removal law, are stipulated here. At entry the bright component is pure $t$ and the phase is uniform. Within a class the fields are constant in space along the flight. Removal ends acceptance, with no population returning to the block. The exit time has an independent exponential law.

Let $\rho$ start at $|t\rangle\langle t|$ and evolve as $\dot\rho=-2\pi(i[H,\rho]+\{G,\rho\}/2)$. Define $Y$ as the phase average of $2\pi\int_0^\infty(160\rho_{ss}+50\alpha\rho_{pp})\,dt_{\rm lab}$. Here $0\le\alpha\le1$ allows any fixed relative acceptance of the singlet P cascade via 1S. Other products are lost or part of the separately specified background. In particular, variable misidentification of three-photon events is not predicted by this definition.

Equivalently solve the periodic source equation

$$
 \mathcal A Z=f\partial_\phi Z+i[H(\phi),Z]+\tfrac12\{G,Z\}=|t\rangle\langle t|,
 \qquad Y=160(Z_0)_{ss}+50\alpha(Z_0)_{pp}, \tag{3}
$$

where the subscript 0 denotes the constant Fourier component. Integrate the propagated source from all earlier times to the current phase with measure $2\pi\,dt_{\rm lab}$. The homogeneous propagator contracts in Hilbert–Schmidt norm at rate at least $2\pi\min G$, so the integral converges and is the unique periodic solution by variation of constants. Averaging the current phase makes the injection phase uniform for every elapsed time. This proves (3) and continuity under changes of the parameters. For the second block use the same equation with its own Hamiltonian, source on its first state, loss rates $(1.74,51.6,51.6,51.6,51.6)$ and observable $50\alpha_y (Z_0)_{55}$ in one-based indexing. We allow $0\le\alpha_y\le1$. Below we absorb its small contribution into an explicit uniform error allowance.


## 3. A constraint on shift cancellation, and its statistical price

### 3.1 Design model and theorem

For this section alone remove P states, keep the resonant magnetic Fourier component, and allow a small unknown local displacement $q\lambda$ of the resonance. The shift per unit power can be different for every class of atoms. Let

$$
 A=(G_t+G_s)/2=81.67,\quad z=B^2,\quad
 M=\frac{160}{G_s}\frac{2(1.4)^2}{A G_t},\quad D=M\frac{G_t+G_s}{160}.
$$

At a signed detuning $At$ from resonance, elimination of the rotating-frame coherence gives the transfer coefficient $R=2(1.4)^2zq/[A(1+t^2)]$. Indeed the off-diagonal equation divides the population difference times the imaginary coupling by $A\pm iAt$. The two integrated populations solve $(G_t+R)a-Rb=1$, $-Ra+(G_s+R)b=0$. Thus the yield is

$$
 Y=160b=\frac{M v}{1+D v},\qquad v=z\,\frac{q}{1+t^2} . \tag{4}
$$

For a scan of any finite number of tones let $q_i\in(0,1]$ and let $At_i$ be their signed offsets from a trial center $C$. Use linear weights $w_i$ on their rates after normalizing for time and flux. Write $\delta=C-\nu_0$. The argument is $t_i+(\delta-q_i\lambda)/A$. We require first-order rejection of $\lambda$ at $\delta=\lambda=0$ for **every** $z$ in an interval, with the same weights. No condition of symmetry is required.

**Theorem 1.** Group tones by their common value $c^2=q_i/(1+t_i^2)$. Universal rejection holds if and only if

$$
 \sum_{i\ {\rm in\ group}} w_i t_i=0
 \quad\text{in each group}. \tag{5}
$$

Within a group the largest magnitude of the frequency derivative per unit $\sum|w_i|$ is

$$
 S(c,z)=\frac{Mzc^2}{A(1+Dzc^2)^2}\,(1-c)\sqrt{1-c^2}. \tag{6}
$$

For $0<c<1$ this is achieved with two pairs at $\pm s,\pm T$, where

$$
 T=\sqrt{1-c^2}/c,\qquad s=\sqrt{1-c^2}/(1+c).
$$

In order $(-s,s,-T,T)$ choose $(1,-1,-s/T,s/T)$ and powers $(c^2(1+s^2),c^2(1+s^2),1,1)$.

**Proof.** Let $h(t)=t/(1+t^2)$. Differentiating (4) in $\delta$ gives $-2Mzc^2 h(t_i)/[A(1+Dzc^2)^2]$. Differentiating in the shift multiplies this by $-q_i$. Since $q_i h(t_i)=c^2 t_i$, divide by $2Mz/A$. The result is a sum over groups of $c^4\sum w_i t_i/(1+Dzc^2)^2$. Clear denominators. A polynomial vanishing on an interval is zero everywhere. Evaluating at each distinct $z=-1/(Dc^2)$ proves necessity, and substitution proves sufficiency. The same argument works if a common set of weights cancels arbitrary class shifts almost everywhere for a distribution with infinite support in a compact positive interval.

The power bound implies $|t_i|\le T$. Subtract $a t$ from $h(t)$ where $a=c(1+c)/2$. Here $h'(t)=(1-t^2)/(1+t^2)^2$ decreases from 1 to 0 on $[0,1]$ and is nonpositive beyond 1. It equals $a$ at $s$. The error $h(t)-a t$ reaches $(1-c)\sqrt{1-c^2}/2$ at $s$ and its negative at $T$. By oddness its absolute value is bounded by this number on the entire interval. Equation (5) annihilates the subtracted line. The proposed weights have the signs that attain the bound and satisfy (5). The $c=1$ group has zero sensitivity. $\square$

In particular, repeating one fixed positive offset pair at different powers cannot provide both a nonzero slope and this form of universal rejection. Each power has a distinct saturation denominator, and cancellation in each group kills its slope. This is the reason to vary the detuning as well as the power.

### 3.2 Shot noise for arbitrary finite designs in this class

Assume stationary independent Poisson counts with rate $r_0(\bar Y_i+\beta)$, where a bar denotes a common mixture in $4\le B\le6$. Give the design the benefit of a known background. Set

$$
 r_0=\frac{55}{3}\,0.0115\ {\rm s}^{-1},\qquad
 \beta=\frac{0.014}{r_0}.
$$

These figures borrow the projected incident flux, bright fraction, efficiency and background in Section 1. Keeping that entire flux after any new spatial selection is optimistic. Equation (4) supplies the signal probabilities for this calculation.

For total live time $\mathcal T$ and fractions $p_i>0$ summing to 1, the variance of a linear contrast of estimated normalized rates is $\sum w_i^2(\bar Y_i+\beta)/(r_0\mathcal T p_i)$. Cauchy–Schwarz bounds its standard deviation from below by $\sum |w_i|\sqrt{\bar Y_i+\beta}/\sqrt{r_0\mathcal T}$. Define

$$
 J(c,z)^2=\frac{S(c,z)^2}{Y(zc^2)+\beta}
 =\frac{(Mzc^2)^2(1-c)^2(1-c^2)}
 {A^2(1+Dzc^2)^3[\beta+(M+\beta D)zc^2]} , \tag{7}
$$

where $Y(v)=Mv/(1+Dv)$. If $J\le j_*$ everywhere, the expected slope in each group is at most $\sum_{\rm group}|w_i|\,j_*\,\sqrt{\bar Y_i+\beta}$ in magnitude. This uses (6) before integration and concavity of square root. Summing proves a lower bound $1/(j_*\sqrt{r_0\mathcal T})$ on standard deviation divided by absolute slope. Zero-power reference counts have zero slope and cannot improve the bound. For a single group and fixed $z$, the optimal pairs with $p_i\propto|w_i|$ attain $1/(J\sqrt{r_0\mathcal T})$.

This is also a local standard deviation bound for a statistic with finite variance, unit mean derivative in $\delta$ and zero derivative against the stipulated shifts, when its mean gradient in normalized rates satisfies (5). To see this, if $N_i$ has mean $\mu_i=r_0\mathcal T p_i(\bar Y_i+\beta)$, the derivative in rate $i$ is $w_i=\operatorname{Cov}(\widehat\delta,N_i)/(\bar Y_i+\beta)$ by the Poisson score identity. The identity follows by differentiating the likelihood ratio at the operating point in mean square, permissible since Poisson counts have finite exponential moments. Projection on the orthogonal centered counts gives variance at least $\sum_i\operatorname{Cov}(\widehat\delta,N_i)^2/\mu_i$. The same proof applies. Finite-support beam laws known in advance, or estimators that learn a particular spatial model and need not obey (5), can evade this restriction.

**Certified cost.** The checker clears the positive denominator in (7). On $[0,1]\times[16,36]$ it proves $J<0.001750$ by positive Bernstein coefficients after subdivision. At $z=25$ it proves $J<0.001479$, while $c=8/17$ gives $J>0.001460$. Hence at 5 G that choice attains more than 98.7% of the maximum slope-to-noise ratio. The shot-noise scale for the nominal 5 G design in 12 weeks is in $(0.553,0.554)$ MHz. For **all** mixtures and universally cancelling designs as above the scale exceeds **0.4619 MHz**. Reaching 0.25 MHz takes more than **3.41 times** the 12-week live exposure under these assumptions, before spending any uncertainty on other systematics. This does not contradict a 21-point fit that assumes a particular line shape without requiring (5). Nor is it a bound on every protocol for the actual atom.

## 4. The four rates and the certificate for the periodic model

Set $c=8/17$ in Theorem 1. Then $s=3/5$, $T=15/8$. In each cycle use the following four settings, with the same intensity calibration on both sides. Interleave them to reduce sensitivity to drift.

| Tone $i$ | $f_i-C$ (MHz) | Power $q_i$ | $w_i$ | Fraction of on time $p_i$ |
|---|---:|---:|---:|---:|
| 1 | $-49.002$ | $128/425$ | $1$ | $25/66$ |
| 2 | $+49.002$ | $128/425$ | $-1$ | $25/66$ |
| 3 | $-153.13125$ | $1$ | $-8/25$ | $8/66$ |
| 4 | $+153.13125$ | $1$ | $8/25$ | $8/66$ |

Take $\nu_*=25424.67$, $C=\nu_*+2r$, $\delta=C-\nu_0=2x$ with $|x|,|r|\le1$. In particular $x,r$ can vary independently. For class parameters $|b|,|e|,|u|\le1$, use (1)–(3) at each tone with

$$
 B=5+b,\qquad E_{c,i}=0.2\,e\,(1+u(f_i-C)/\nu_*). \tag{8}
$$

This allows a correlated linear change of the electric profile with frequency. There is no claim to cover arbitrary scan-dependent fields. The distribution of $(b,e,u,\alpha)$ is common to the four settings and otherwise arbitrary, including point masses. Write $Y_i$ for the resulting mixture of the yields in (3), and

$$
 F=\sum_i w_i Y_i,\qquad D_m=\tfrac14\sum_iY_i,\qquad
 \kappa=0.013\ {\rm MHz}^{-1}.
$$

**Theorem 2.** In this box the following inequalities hold simultaneously.

$$
 \begin{aligned}
 0.081&<Y_i<0.189,\quad 0.087<D_m<0.179,\quad \sum_i p_iY_i<1.03D_m,\\
 \left|F/(\kappa D_m)-\delta\right|&\le 0.026+0.066|\delta|\quad{\rm (MHz)}.
 \end{aligned} \tag{9}
$$

Thus a single noiseless estimate $C-F/(\kappa D_m)$ has error at most **0.059 MHz** if the center is initially within 0.5 MHz. The root measurement uses only $F$. Every zero in the tested box satisfies $|\delta|\le0.026/(1-0.066)<0.028$ MHz. Whenever the interval $[\nu_0-0.028,\nu_0+0.028]$ is available inside the box and the yields depend continuously on $C$, the signs at the two ends are opposite, hence a zero exists. No uniqueness assumption is needed. For positive measures of unknown total weight, normalize to unit mass for the absolute yield bounds. The ratio and zero are unchanged by a common positive scale.

**Counterexample to ignoring the electric drive.** For $|e|=1$, the outer pair alone has $Y_3-Y_4>0.0058$ throughout $|\delta|\le2$ in the certified box. For $b=0$, $e=1$, $u=0$, $\nu_0=\nu_*$, the independent point checks below extend outside the box. The table gives the bright block alone. The other block changes either difference by less than $4\cdot10^{-9}$, preserving the signs. The signs bracket an outer-pair zero between $-5.65$ and $-5.60$ MHz relative to $\nu_0$.

| $\delta$ (MHz) | $Y_3-Y_4$, $\alpha=0$ | $Y_3-Y_4$, $\alpha=1$ |
|---:|---:|---:|
| $-5.65$ | $[-0.000049787,-0.000049776]$ | $[-0.000048985,-0.000048974]$ |
| $-5.60$ | $[0.000064854,0.000064865]$ | $[0.000065672,0.000065683]$ |

Continuity and affinity in $\alpha$ suffice. This concerns a specified raw frequency discriminator. A fitted Lorentzian center, a peak, and a pole are distinct observables. We do not assign any of those other observables this displacement.


## 5. Proof of Theorem 2

### 5.1 An infinite-system error bound from a finite residual

Give matrix-valued periodic functions the Hilbert–Schmidt inner product averaged over phase. For any trigonometric polynomial $\widetilde Z$ put $R=|t\rangle\langle t|-\mathcal A\widetilde Z$ and $W_0=Z-\widetilde Z$ (here $W_0$ denotes the entire error function). The periodic derivative and $i[H,\cdot]$ are skew-adjoint. With $g_{ij}=(G_i+G_j)/2$,

$$
 \|W_0\|_g^2:=\sum_{ij}g_{ij}\langle |(W_0)_{ij}|^2\rangle
 =\operatorname{Re}(W_0,R)
 \le \|W_0\|_g\,\|R\|/\sqrt{\min G}.
$$

A second Cauchy–Schwarz inequality on the observable gives

$$
 |Y-\widetilde Y|\le
 \sqrt{\frac{160^2/G_s+50^2/G_p}{\min G}}\ \|R\| <12\|R\| \tag{10}
$$

for nonzero residual and with equality of the two yields at zero residual. Use the real part for the trial yield. The same weak bound with factor 12 holds for the second block by dropping the 160 term. This avoids assuming convergence of a formal expansion or estimating how far a *truncated* eigenvalue moved.

### 5.2 Reconstructing the numerical witness

The standalone `verify_all.py` builds the witness, without a cached matrix, numerical library or random input. Here is the specification to reproduce or audit it.

1. Expand $Z=\sum_n Z_n e^{in\phi}$. The diagonal part of (3) acting on entry $ij$ is $g_{ij}+i(H_{0,ii}-H_{0,jj}+nf)$. Static off-diagonal commutators preserve $n$. A magnetic link contributes $i$ times half the peak coefficient, and an electric link contributes $\sigma$ times half the peak coefficient, to row $n+\sigma$, $\sigma=\pm1$, with left and right multiplications of opposite signs. This sign follows from $i\sin\phi=(e^{i\phi}-e^{-i\phi})/2$. In the active block the diagonal derivatives in $(x,r)$ are $2i(\Delta_s,n-\Delta_s)$, where $\Delta_s=1_{i=s}-1_{j=s}$.
2. For both blocks let $\pi=(0,1,1,1,0)$. Retain only $n+\pi_i+\pi_j$ even. Static links preserve the parity and drive links flip both factors, so all omitted parity rows have zero residual. Write $Z_n=\sqrt q\,V_n$ for odd $n$, $Z_n=V_n$ otherwise, and divide odd rows by $\sqrt q$. Then transitions out of odd harmonics carry $q$, others 1. Undoing the row scaling can only shrink residuals. Multiplying by $1275\cdot10^6$ clears denominators, including the trace projector in the second block. Real and imaginary parts are separate integers.
3. For each active tone first use $E_c=0.2e'$ with $|e'|\le1.01$. The scaled matrix is affine in $(b,e',x,r)$. Seek a polynomial in these four variables of weighted degree at most 17 with weights $(1,1,2,4)$ and $|n|\le6$. At each monomial, solve the constant matrix against the source minus previously generated contributions. Sparse elimination uses fixed-point integers on a $2^{-144}$ grid. Its accuracy is immaterial to validity. The trial vectors are integers divided by $2^{144}$.
4. For every trial coefficient subtract its **exact** product with each of the five integer matrices in the corresponding monomial row, including rows at $n=\pm7$ and weighted degrees above 17. These are all possible residuals because the drive has only first harmonics and the equation is affine. The array `pending` accumulates the source minus these products. Once a row's own constant-matrix product is subtracted its residual cannot be modified by higher degrees. Sum absolute values of all real and imaginary parts. Divide by $1275\cdot10^6\cdot2^{144}$ and multiply by $(101/100)^{18}$, since the electric exponent is at most 18. Triangle inequality bounds the entire residual norm. Apply (10).
5. The second block is checked once on a larger box. Set $q=1$, allow $|B|\le6$, $|E_c|\le0.202$ and $|f-\nu_*|\le160$, absorbing the actual $\sqrt q$ into the fields. The normalized variables multiply 6, 0.2 and 160, respectively, with the electric variable extended to 1.01. There is no $x$ dependence. Use degree 23 with weights $(2,1,2)$ and exponent 24 in the residual bound. The sum of absolute coefficients of $50(Z_0)_{55}$ weighted by $1.01$ to the electric degree, plus (10), is below $2\cdot10^{-9}$. This covers the independent point checks too.
6. Substitute $e'=e(1+u(f_i-C)/\nu_*)$ exactly by the binomial theorem in each trial yield. Evaluate $\alpha=0,1$ separately. For every tone the active error plus the second-block allowance is below $\epsilon=4.1\cdot10^{-8}$. The point brackets use direct fixed-parameter solves with the same residual rule, at true interval $\nu_*$ and trial center $\nu_*+\delta$, without a series in $x$.

### 5.3 Inequalities over a continuum

For each resulting yield polynomial the verifier computes lower bounds as follows. Terms containing $r,u$, powers $x^k$ with $k>1$, or odd powers of $e$, cost their absolute coefficient in a uniform remainder. Evaluate the retained expression at $x=\pm1$ since it is affine in $x$. Use $b=\pm y$ and $e^2=v$ with $0\le y,v\le1$. For the raw-pair check fix $v=1$. For degree $m$ the Bernstein coefficient of $y^a$ at index $j$ is $\binom ja/\binom ma$, zero for $j<a$. This follows from the binomial theorem. Apply the rule on each axis. The basis is nonnegative and sums to one, so the minimum coefficient minus the remainder is a lower bound. In Section 3 the same rule uses bidegree $(8,4)$ after mapping $z$ to the unit interval. Midpoint subdivision uses the binomial identity for Bernstein polynomials, repeatedly averaging adjacent coefficients. Every leaf must have strictly positive coefficients.

Put tildes on $F,D_m$ for the trial polynomials and split exactly $\widetilde F=Z_*+2xJ_*$, where $Z_*$ is the constant term in $x$. For both signs the code proves

$$
 0.026\kappa\widetilde D_m\pm Z_*>3\epsilon,\qquad
 0.066\kappa\widetilde D_m\pm(J_*-\kappa\widetilde D_m)>0 .
$$

Multiplying the second inequality in absolute-value form by $|2x|$ and adding bounds the absolute contrast error about $\kappa\delta\widetilde D_m$. Going from the trial to the true quantities costs at most

$$
 [\|w\|_1+\kappa(2+0.026+2\cdot0.066)]\epsilon <3\epsilon .
$$

The other lines of (9) are direct checks with margins $\epsilon$ for a mean, $3\epsilon$ for the variance envelope and $2\epsilon$ for the raw contrast. Before division all inequalities are linear in yields. They survive interpolation in $\alpha$ and integration over any common class distribution. This proves Theorem 2.

## 6. A frequency-dependent standing wave

It matters how the cavity is retuned. Let actual normalized yields be $Y_i+\eta_i$ with $|\eta_i|\le a_*=0.000015$. Equation (9) implies that every actual contrast zero satisfies

$$
 (1-0.066)|\delta|\le 0.026+\frac{2.64a_*}{0.087\kappa},
 \qquad |\delta|<0.066\ {\rm MHz}. \tag{11}
$$

As before, existence follows from opposing signs at $\pm0.066$ if accessible and continuous. The noiseless single estimate for $|\delta|\le0.5$ has error at most
$(0.059D_m+(2.64/\kappa+0.5)a_*)/(D_m-a_*)<0.095$ MHz.

**One sufficient geometry.** Use a stationary node with peak scale $B_a\le6$ G independent of the setting before power scaling. At a fixed axial position let $\theta=2\pi C z_{\rm ax}/c_{\rm light}$ in consistent units, $|\theta|\le0.05$, $4\le B_a\cos\theta\le6$ and $|B_a\sin\theta|\le0.2$. This is a thin accepted region, at most about $94\,\mu$m from a node, with the last inequality often stricter. The atom travels parallel to a node plane in a constant envelope. Actual magnetic and electric coordinates are $B_a\cos[(1+t)\theta]$ and $B_a\sin[(1+t)\theta]$ with $t=(f_i-C)/C$. In (8) use $B=B_a\cos\theta$, $e=B_a\sin\theta/0.2$, $u=1$.

Let $r_f=153.13125/(\nu_*-2)<0.0061$. The magnetic change in $b$ is at most $6r_f(1+r_f)\theta^2<0.0001$ by the mean-value theorem. The field stays in the magnetic box provided the **actual** $B$ is also at least 4 G at all tones, which we require. At $\theta\ne0$,

$$
 \left|\frac{d}{dt}\frac{\sin[(1+t)\theta]}{\sin\theta}-1\right|
 \le \frac{\theta^2((1+r_f)^2/2+1/6)}{1-\theta^2/6}.
$$

Use $|\cos y-1|\le y^2/2$ and $|\sin y-y|\le|y|^3/6$. The additional replacement of $C$ by $\nu_*$ in the fractional offset costs at most $2r_f/\nu_*$. Together the change in $e'$ is below $0.0004$, also true at $\theta=0$. The actual and ideal $|e'|$ stay below 1.01. By summing derivative coefficient magnitudes on the extended box the checker bounds the *trial* yield sensitivities in $b,e'$ by 0.0541 and 0.022. The exact yield change is at most

$$
 0.0541(0.0001)+0.022(0.0004)+2\epsilon< a_*.
$$

The two residuals avoid differentiating a numerical error bound. A translation of the node with tuning, changes in the incident beam distribution, or flight across multiple antinodes would require a separate analysis.


## 7. What would be needed from actual counts

This section gives finite-sample **sufficient**, very conservative exposures. It also states how a future experiment could compute a frequency without knowing the flux or the distribution of microwave amplitudes. All coverage guarantees are conditional on the stated sampling model.

### 7.1 Statistic

Let $n$ be the total on-time exposure in units of bright entries times common two-photon detection efficiency. Take on counts $N_i$ and one independent microwave-off count $N_0$ distributed as

$$
 N_i\sim{\rm Pois}(np_i[Y_i+\eta_i+\beta]),\qquad
 N_0\sim{\rm Pois}(n\beta/20).
$$

Assume independent increments, known relative exposures, $0\le\beta\le0.07$ common to all settings including off, and $|\eta_i|\le a$, with $a=0$ or $0.000015$. The background must include any accepted non-signal events under the same timing and multiplicity cuts. Define

$$
 \widehat F=\sum w_i N_i/(np_i),\qquad
 \widehat D=\tfrac14\sum N_i/(np_i)-20N_0/n,\qquad
 \widehat\nu=C-\widehat F/(\kappa\widehat D). \tag{12}
$$

If $\widehat D\le0$ declare failure. The common $n$ cancels from (12), although certifying the planned exposure still requires a flux bound. Here $p_i$ are the time fractions in Section 4, and off time adds 5% to the total on time.

### 7.2 Proof of coverage

Suppose $|\delta|\le h_0$ and target radius $g$. It suffices that both signed linear margins are positive,

$$
 L_\pm=\kappa g\widehat D\pm(\widehat F-\kappa\delta\widehat D)>0.
$$

Their sum certifies a positive denominator. Put $k=\kappa(g+h_0)$. By (9) and $\sum w_i=0$ each expectation is at least

$$
 m(D_m)=\kappa D_m(g-0.026-0.066 h_0)-(2.64+k)a.
$$

In $nL_\pm$ a jump from channel $i$ has magnitude at most $(|w_i|+k/4)/p_i$ and one from off at most $20k$. Bound these by $j=2.661$ for $(h_0,g)=(0.5,0.25)$ or $2.708$ for $(2,0.5)$. The variance of $nL_\pm$ is at most $nV(D_m)$ with

$$
 V(D_m)=j^2(1.03D_m+0.07+a)+20k^2\,0.07.
$$

For independent Poisson variables of means $\mu_l$ and signed coefficients $a_l$ of modulus at most $j$, the log moment-generating function of the centered sum at $-s$ is $\sum_l\mu_l(e^{-s a_l}-1+s a_l)$. For $0<s<3/j$ the exponential series bounds this by $s^2\sum_l\mu_l a_l^2/[2(1-sj/3)]$, using $r!\ge2\cdot3^{r-2}$ for integers $r\ge2$. Apply Markov's inequality with $s=m/(V+jm/3)$ and sum the two tails. Failure or error at least $g$ has probability at most

$$
 2\exp\!\left[-\frac{n\,m(D_m)^2}{2(V(D_m)+jm(D_m)/3)}\right]. \tag{13}
$$

Here $m>0$ in all rows below. The exponent is increasing in $D_m$ since it is proportional to $(a_1D_m-a_2)^2/(a_3D_m+a_4)$ with positive $a_1,a_3,a_4$ and nonnegative $a_2$. The checker uses $D_m=0.087$ and lower Taylor sums for the exponential. It verifies exponents above 3.7 for one stage and above 4.4 per stage in the two-stage protocol. The table rounds down the tighter values in the transcript.

| Protocol | Per-tone allowance $a$ | First $n$ | Final $n$ | Minimum exponent in (13) |
|---|---:|---:|---:|---:|
| Within 0.5 MHz initially | 0 | — | 185 million | $>3.81$ |
| Within 0.5 MHz initially | 0.000015 | — | 300 million | $>4.12$ |
| Two stages | 0 | 75 million | 220 million | $>4.5$ |
| Two stages | 0.000015 | 100 million | 350 million | $>4.8$ |

For the first two rows take a center satisfying Section 4 and the indicated initial tolerance. In the last two rows start at $\nu_*$ with $|\nu_0-\nu_*|\le2$ MHz, use $(h_0,g)=(2,0.5)$ and clip the first estimate to $[\nu_*-2,\nu_*+2]$. Clipping cannot increase distance from $\nu_0$. Use it as $C$ with fresh counts in the final stage targeting 0.25 MHz. All guarantees must hold conditionally for the second scan, including the field and background requirements at its new center. Sum the first-stage risk and the conditional risk after first-stage success. Since $\exp(3.7)>40$ and $\exp(4.4)>80$, each row yields at least **95% coverage within 0.25 MHz**, counting failed denominators as misses.

At $r_0=55(0.0115)/3$ per second, even the first row corresponds to about **29 years** including off time. This figure illustrates the cost of a worst-case guarantee at 95%. The model-specific lower bound in Section 3 is at one local standard deviation. Neither calculation supports a claim to have reached the target on the existing apparatus.

## 8. Falsifiable predictions, dependencies and remaining work

* A useful control would vary the accepted distance from a magnetic antinode, with microwave-off and laser-off timing spectra and a calibrated field map. In the specific example of Section 4 the raw outer crossing should move several MHz down while the combined crossing stays near the bare interval. Reversing axial position tests an even electric displacement against odd field gradients or a traveling-wave contribution. A detector-independent node scan would also test the field calibration.
* At 25.4 GHz the chosen outer pair requires a roughly 306 MHz total tuning range. Actual locking, residual standing-wave phase, polarization, relative intensity and stability of the accepted ensemble at all four frequencies must be measured. The allowance in Section 6 is small. For scale, independent errors bounded only by fractional changes of the signal at the largest yield 0.189 would need about $0.000015/0.189\simeq8\cdot10^{-5}$ if they alone used this allowance. The proof does not infer such stability from a cavity quality factor.
* Real trajectories, entrance switching, the velocity distribution, time cuts, non-exponential residence, Doppler and motional fields, static field maps, quenching, wall interactions, and the preparation density matrix can change the response. A distribution over constant trajectories is not a theorem for time-varying fields along individual paths. Selecting a narrow layer can further reduce the assumed flux. The equality of the two effective coupling profiles between powers is especially important.
* The five-state blocks use leading dipoles and rounded gaps and rates. Remote states beyond the limited check in Section 2, higher-order corrections, and uncertainties of the atomic inputs have not been propagated into a full theory or experimental uncertainty budget. Three-photon leakage, pileup, common-mode drift, and microwave-dependent backgrounds require measured bounds. A timing cut that depends on the pathway beyond the scalar acceptances would also require a new model.
* Dependencies are the cited physical inputs, the specified Hamiltonian and loss model, elementary angular-momentum decomposition and Coulomb spectral closure for the auxiliary estimate. The proof uses linear ODE propagation, Cauchy–Schwarz, polynomial identities and elementary Poisson bounds. The accompanying program checks the finite arithmetic. The empirical assumptions and symbolic arguments require separate review. Its fixed-point solves only find witnesses. Integer residuals and rational sign tests carry the numerical claims.

No data establishing a driven 2S singlet signal were located in the material reviewed. The experiment still needs that observation, the calibrated extrapolation to zero external field and a measured uncertainty budget. **PC-008394 remains open.**

