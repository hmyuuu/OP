# Which holes break Hund-mediated pairs in a bilayer?

**Partial Result for [PC-8364 (PC-008364)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008364/)** · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

The average occupancy of the out-of-plane orbital leaves out a variable that can change the conclusion of a pairing calculation. A missing electron on each of two different bilayer rungs leaves two spins. Removing both electrons from one rung leaves none. In a projected dimer model coupled by local Hund exchange to two itinerant parity bands, I prove that the one-electron rung contributes a **negative definite** term to the linearized even-frequency singlet instability, even though it has an inelastic odd spin resonance. Empty rungs simply dilute the two-electron term. A spectral bound generalizes the cancellation to continuous spin spectra. It depends on the largest cumulative excess of layer-odd over lower-energy layer-even spin weight. I give an independent all-temperature exclusion test using the normal self-energy.

Applied conditionally to a strained Sr series, a half-filled starting orbital and common dimer gap require a greater than 2% increase in the effective coupling to reach the second onset. A partially depleted starting orbital allows a different explanation. Explicit distributions with increasing hole density and constant coupling give all three reported onsets to the displayed experimental precision and no instability for the fourth composition. The examples use populations chosen to fit the onsets. In an equilibrium $t$-$J$ model with the specific splitting $b = 400$ meV and those three constructed populations, additional empty-rung stabilization exceeding 0.32 eV would be required; this $>0.32$ eV figure is specific to our constructed populations at $b = 400$ meV and does not lower-bound all allowed choices of $b$ and populations (for instance, $b = 100$ meV with $G = 26$ meV, $J = 88.8$ meV, $h = 0.05, 0.06, 0.07$, and $p_1 = 0.0290, 0.0164, 0.0511$ reproduces the three onsets with an empty-rung lowering of only $\approx 24$–$37$ meV by Eq. (13)). Establishing the actual distributions, vertex and transition mechanism remains open.

## 1. Scope and comparison with prior work

Write $x=d_{x^2-y^2}$ and $z=d_{z^2}$. The target here is the intrinsic, interlayer $x$ singlet instability. The [diagonal-gap test, v4](https://arxiv.org/abs/2606.29470v4) already distinguishes an intrinsic $x$ pair field from a gap inherited solely through mirror-forbidden diagonal mixing under its symmetry assumptions. It does not assign the interaction producing that field. [Triplon exchange in the nickelates](https://arxiv.org/abs/2602.23989v4) already gives sign-changing interband pairing. [A reduced filling and exchange model](https://arxiv.org/abs/2603.14519v5) studies variation of $x$ occupation and interlayer exchange. [A two-orbital tensor-network study](https://arxiv.org/abs/2311.12769v3) finds regimes with both Hund exchange and hybridization active. The [interlayer-pairing review](https://arxiv.org/abs/2606.15298v2) describes the roles of local binding and phase coherence.

The question addressed here is narrower. **How much of a local spin spectrum can drive that itinerant instability when $z$ holes change its parity content?** The results concern a specified linearized theory. They do not assume a scalar effective exchange inferred from a zero-frequency susceptibility. The use of a variational Matsubara operator has precedents in [Einstein phonon bounds](https://doi.org/10.1007/s10955-025-03469-y) and [bounds at fixed spectral moments](https://arxiv.org/abs/2611.20496). In particular, a phonon spectral-area constant near 0.231 is known. The work here concerns signed parity channels, **equal-time** spin weights including thermal and elastic contributions, a charge-sector obstruction, and quantitative tests on a film series. No phonon bound, monotonicity conjecture or numerical eigensolver result is assumed.

## 2. Model and normalization

Let $\theta=k_BT>0$, in energy units. Each in-plane unit cell contains one bilayer rung. Take parity eigenbands $a=\pm$ of $x$, with momentum-independent gaps on each sheet, densities of states $N_a>0$ **per spin, per rung, per unit energy**, and the wide flat band approximation. The two bands need not have the same dispersion. Assume equivalent layers, spin rotation invariance, a paramagnetic normal state, no spin-orbit mixing, and a local, parity-diagonal spin bath of $z$. Keep the second-order Hund kernel and its linearized normal counterpart, with the same vertex. Neglect feedback, higher vertex corrections, interband anomalous propagators and any additional pairing or depairing terms unless explicitly indicated. There is no control here of the errors made by this reduction for a real nickelate.

The convention is

$$
 H_H=-J_H\sum_{\ell=1,2}\mathbf s^x_\ell\cdot\mathbf S^z_\ell,
 \qquad \mathbf s^x_\ell=c^\dagger_\ell\boldsymbol\sigma c_\ell/2 .
$$

Suppress the orbital superscript on the local spin. For one Cartesian component use $S_e=S_1^3+S_2^3,\ S_o=S_1^3-S_2^3$, without a square-root normalization. Parity rotation gives vertices $-J_H\boldsymbol\sigma/4$ multiplying the sum for intraband and the difference for interband scattering. The normal trace $\sum_i\sigma_i^2=3I$ and $\sum_i\sigma_i(i\sigma_y)\sigma_i^t=-3i\sigma_y$ give the common magnitude $g=3J_H^2/16$ and singlet repulsion. Thus the sign of the microscopic local spin vertex itself cannot be inferred at this order.

### Equal-time spectral convention

For $s=e,o$ let $\mu_s$ be a positive finite measure of excitation energy $E\ge0$. Its mass is $\langle S_s^2\rangle$, including any time-independent connected spin correlation. Define $\chi_s$ by the imaginary-time integral on $[0,1/\theta]$. The convention gives

$$
 \theta\chi_s(i2\pi l\theta)=\int f_l(E/\theta)\,d\mu_s(E),\qquad
 f_l(y)=\frac{2y\tanh(y/2)}{y^2+4\pi^2l^2},\quad
 f_l(0)=\mathbf{1}_{l=0}.                                      \tag{1}
$$

Indeed a pair of levels separated by $E>0$ has weight equal to the sum of their Gibbs probabilities times the squared matrix element. Its normalized correlation at fractional imaginary time $u\in[0,1]$ is

$$
 L_y(u)=\frac{\cosh(y(1/2-u))}{\cosh(y/2)} .
$$

Fourier integration gives (1). Degenerate matrix elements give the constant function. Thus these are symmetrized equal-time weights, with detailed balance included. A raw positive-loss intensity is insufficient. In particular a conserved spin can have finite zero-Matsubara weight even when the dissipative commutator gives no finite-frequency line.

Use $n,m\ge0,\ D_n=2n+1$, and define

$$
 F(y)_{nm}=f_{|n-m|}(y)+f_{n+m+1}(y),\qquad
 R(y)_{nn}=f_0(y)+2\sum_{l=1}^n f_l(y),\quad B(y)=F(y)-R(y).  \tag{2}
$$

Here $D,R$ are diagonal matrices. Write $F_s,R_s$ for the corresponding integrals against $\mu_s$. The full-integer convolution by $f_l$ compressed to reflection-even sequences $v_{-1-n}=v_n$ gives $F$, using $v_n/\sqrt2$ on each reflected half for the isometry. Its Fourier multiplier is $L_y$. Consequently

$$
 \operatorname{sech}(y/2) I\preceq F(y)\preceq I,\quad
 F(y')\preceq F(y)\ \ (y'\ge y),\quad
 f_0(y) I\preceq R(y)\preceq I.                              \tag{3}
$$

The order follows by differentiating $\log L_y$, since $t\tanh(yt)$ increases for $t\ge0$. Each row of $F$ sums to one by the absolutely convergent Fourier series at $u=0$. Summing with the sign of the internal fermionic frequency instead gives $\sum_{m\ge0}(f_{|n-m|}-f_{n+m+1})=R_{nn}$. These identities include $F(0)=R(0)=I$.

### Linearized equation

Let $s(a,b)=e$ for $a=b$, $o$ otherwise. In the stated approximation the positive-frequency equations are

$$
 \begin{aligned}
 Z_{an}&=1+\frac g{\theta D_n}\sum_b N_b(R_{s(a,b)})_{nn},\\
 Z_{an}\Delta_{an}
 &=-\frac g\theta\sum_{b,m}N_b(F_{s(a,b)})_{nm}\Delta_{bm}/D_m .
 \end{aligned}                                                   \tag{4}
$$

The energy integral producing $1/D_m$ is $\pi\theta/|\omega_m|$, with $\omega_m=\pi\theta D_m$. Equation (4) specifies the model also at couplings where a controlled microscopic derivation is unavailable.

Put $v_{an}=a\sqrt{N_a}\Delta_{an}/D_n$, treating the parity label as a sign. The sign change is an invertible basis choice. The instability condition is a nonnegative direction of $g\mathcal K-\theta D$, with $D$ repeated on each band and

$$
 \mathcal K_{aa}=-N_a(F_e+R_e)-N_{-a}R_o,\qquad
 \mathcal K_{a,-a}=\sqrt{N_aN_{-a}}F_o .                       \tag{5}
$$

In particular for $N_a=N$, set $G=gN$ in meV. The symmetric $v$ sector (opposite physical gaps) has

$$
 K=F_o-R_o-F_e-R_e,\quad
 \Lambda(K)=\sup_{v\ne0}\frac{\langle v,Kv\rangle}{\langle v,Dv\rangle},
 \qquad G\Lambda(K)\ge\theta .                                 \tag{6}
$$

The other sector has $-F_o-R_o-F_e-R_e\preceq0$. The supremum can be taken on finitely supported vectors by truncation. All kernels are bounded by (3), and $D^{-1/2}KD^{-1/2}$ is compact by finite-rank approximation of $D^{-1/2}$. Any positive supremum is attained. Equality at a positive transition is a linearized marginality condition. Below, “unstable” means strict inequality, “excluded” means strict failure. For continuous fixed-population examples, the highest temperature satisfying (6) defines $T_{\rm pair}$. No single-crossing assumption is used.

## 3. How much odd spin weight can help?

**Theorem 1.** At the temperature being tested let

$$
 \delta=\sup_{E\ge0}\big[\mu_o((0,E])-\mu_e([0,E])\big]_+,
 \quad C_*=\sup_{y\ge0}\Lambda(B(y)).
$$

Then

$$
 0.23063<C_*<0.23070,\qquad
 \boxed{\quad \theta\le g\,\max_a N_a\, C_*\,\delta\quad}       \tag{7}
$$

is necessary for (5) to produce a singlet instability. Thus even weight at low energy can remove higher odd weight from this upper bound. No sharp optical mode is required.

**Proof.** A static odd atom alone gives a negative semidefinite form in (5), by completing a square. Drop it. Match an odd unit at energy $E_o$ to an even unit at $E_e\le E_o$. Write $v_+=u,v_-=w$, $N_+=A,N_-=B_d$. By (3) and the squared norm with $F(E_o/\theta)^{1/2}$,

$$
 2\sqrt{AB_d}\operatorname{Re}\langle u,F(E_o/\theta)w\rangle
 \le A\langle u,F(E_e/\theta)u\rangle+
 B_d\langle w,F(E_e/\theta)w\rangle .
$$

This cancels the entire possible positive paired contribution. All normal terms are nonpositive. Extra even weight is harmless for an upper bound.

Exactly $\delta$ odd mass can be left unmatched. Any prefix excess requires at least this much. Remove the lowest $\delta$ odd mass, splitting an atom if necessary. The remaining odd cumulative function is $[\mu_o((0,E])-\delta]_+$, everywhere bounded by the even cumulative function. Pair the retained odd quantiles with the same mass quantiles of the even measure starting from zero. The generalized inverse for even energy is no larger, proving existence also for continuous measures.

For an unmatched odd unit use the same squared-norm inequality with coefficients $B_d,A$ in that order. After subtracting its normal terms, the result is at most

$$
 B_d\langle u,B(E_o/\theta)u\rangle
 +A\langle w,B(E_o/\theta)w\rangle.
$$

Integrate and use the definition of $C_*$. Section 8 certifies the two numerical bounds. The constant is optimal for the unrestricted positive-measure problem with equal densities, since a single odd unit and zero even weight realize each single-line quotient. Additional microscopic moment constraints can strengthen (7). $\square$

**Test of dominance.** For an additive Hermitian remainder $H$ in the same equation, normalize the critical vector by $\langle v,Dv\rangle=1$. Then

$$
 \langle v,Hv\rangle\ge\theta-0.23070\,g\max N_a\,\delta .     \tag{8}
$$

With a right side above $\theta/2$, the net local Hund contribution accounts for less than half the required quadratic form on that vector. This is one explicit definition of dominance, including the normal term. The bound cannot partition interfering vertices or attribute the remainder to a particular microscopic process. For binned data an upper bound for $\delta$ uses odd cumulative upper limits through the **end** of each bin and even cumulative lower limits strictly **before** it, accounting for unobserved tails. Comparing only bin endpoints after subtracting both full bins can underestimate $\delta$.

## 4. The filling variable that changes the sign

Specialize to independent $z$ dimers without double occupation of a single $z$ orbital. Use a homogeneous average of the local susceptibilities with probabilities $p_i$ of $i=0,1,2$ electrons per rung, Gibbs distributed **within** each sector. This is a model of a local bath. It ignores spatial correlations of rung charges and any in-plane propagation of an unpaired $z$ spin. Define

$$
 n_z=1-h=p_2+p_1/2,\qquad p=p_1,\quad
 p_0=h-p/2,\quad p_2=1-h-p/2,\quad 0\le p\le2\min(h,1-h).
$$

The $z$ hole count $h$ is per Ni relative to one electron. At $h\le1/2$, “empty” means $p=0$ with both holes on the same depleted rung, and “split” means $p=2h$ with all holes on singly depleted rungs. A rung with two electrons has antiferromagnetic exchange $J>0$ and singlet-triplet gap $J$. A one-electron rung has interlayer hopping of magnitude $b/2$, hence bonding-antibonding splitting $b>0$. Take

$$
 t=\frac{e^{-J/\theta}}{1+3e^{-J/\theta}}
$$

for the probability of **each** triplet sublevel conditional on two electrons. With $\delta_E$ a unit point mass, the conditional measures are

| electrons | even | odd |
|---|---|---|
| 2 | $2t\,\delta_0$ | $(1-2t)\,\delta_J$ |
| 1 | $\delta_0/4$ | $\delta_b/4$ |
| 0 | 0 | 0 |

For two spins the difference of the third components takes the singlet to the zero-projection triplet with matrix element one. Their probabilities add to $1-2t$. The sum has eigenvalues $\pm1$ on the remaining triplets. For one electron the sum is the conserved spin projection $\pm1/2$, while the difference exchanges bonding and antibonding states with amplitude $\pm1/2$. This explains both the equal weights and the different energies in that row.

The masses satisfy $M_o+M_e=n_z$, where $M_s=\int d\mu_s$. Within this model

$$
 M_e=2t(1-h)+(1/4-t)p,\qquad
 p=\frac{4[M_e-2t(1-h)]}{1-4t}.                              \tag{9}
$$

This furnishes a second measurement besides $n_z$. It becomes ill-conditioned at high temperature. A violation of the charge simplex by the inversion would challenge the bath model or the normalization.

**Theorem 2.** With equal band densities, the two occupied sectors give

$$
 K=p_2 K_2+p K_1,\qquad
 K_2=(1-2t)B(J/\theta)-4tI,\qquad
 K_1=\tfrac14[B(b/\theta)-2I]\preceq-\tfrac14 I.              \tag{10}
$$

Hence at fixed $h$ the empty limit maximizes the possibility of pairing and the split limit minimizes it for $h\le1/2$. At a common temperature and fixed $J,b,G$, increasing $h$ and not decreasing $p$ cannot create an instability that was absent. If these orderings hold at each temperature the set of unstable temperatures can only shrink.

**Proof.** Insert the table in (6). Use $F(0)+R(0)=2I$ and $B(y)\preceq I$. Any direction reaching the threshold must have positive $K_2$ expectation. On this direction lowering $p$ at fixed $h$ raises $p_2$ and removes a loss. More generally, reducing $h,p$ weakly raises the form on that direction, strictly for any actual decrease. This argument requires no assumption that $K_2$ is positive on the whole space. The same reasoning holds at unequal densities because the one-electron even and odd masses match in Theorem 1, leaving at least the negative even normal term $-\operatorname{diag}(N_+,N_-)/4$ per such rung. The ordering applies specifically to the **instability criterion**. $\square$

There is a stronger robustness check for the first inequality in (10). Preserve both one-electron masses of $1/4$, allow arbitrary odd line shape and require only 80% of its **even** counterpart below or at $2\theta$. Equations (2)–(3) give

$$
 K_1\preceq \tfrac14[1-0.8(\operatorname{sech}1+\tanh 1)] I
 \preceq-I/40 .
$$

Here $f_0(y)=\tanh(y/2)/(y/2)$ decreases by concavity of $\tanh$. This relaxed bound concerns equal densities. The stronger $-I/4$ and the following dimer numbers use the conserved even spin.

**Fixed local Hamiltonian.** If one also equilibrates charges with one chemical potential and fixed sector partition functions $Z_i(T)>0$ before fugacity factors, then

$$
 \frac{p^2}{(h-p/2)(1-h-p/2)}=\frac{Z_1^2}{Z_0 Z_2}.
$$

The denominator equals $h(1-h)-p/2+p^2/4$. It increases with $h\le1/2$ at fixed $p$ and decreases with $p$ in the interior. Thus $p$ increases with $h$ at each fixed temperature. A filling-only change of this type cannot generate an initial rise of $T_{\rm pair}$ on the hole side. The more general fixed-population examples in Section 7 deliberately relax charge equilibrium. A rise then requires redistribution or a change in a different input. This distinction is important for interpreting a film made by changing composition.

## 5. Excluding an instability at every positive temperature

A large static even contribution can entirely prevent a transition, including one too low to see in a temperature scan. The following sufficient condition uses the frequency dependence of the normal self-energy.

**Theorem 3.** For (6), suppose the dynamic odd measure has total mass at most $M$ and inverse energy moment at most $I_1>0$. Suppose the static even mass is at least $\eta/2>0$. If

$$
 c=1+\frac{1}{2G I_1},\qquad
 \frac{\log(1+cM/\eta)}{c}<1,                                \tag{11}
$$

there is no instability. Bounds uniform in temperature give exclusion for all $T>0$. For the dimer take

$$
 M=p_2+p/4,\quad I_1=p_2/J+p/(4b),\qquad \eta=p/2 .
$$

**Proof.** Drop negative even dynamic terms and the identically zero static odd term. Set $a_j=\int_{E>0} f_j(E/\theta)d\mu_o(E)$ for $j\ge0$. This decreasing sequence generates the remaining $F,R$ as in (2). Let

$$
 d_m=\theta D_m/G+\eta+R_{mm},\quad w_m=F_{0m}=a_m+a_{m+1},
 \quad U_m=\sum_{j<m}w_j .
$$

The positive test sequence $v_m=1/d_m$ decreases. Each prefix sum of row $n$ of $F$ is at most the corresponding sum for row zero. In fact the prefix ending at $r$ sums $a_{|l|}$ from $l=n-r$ to $n+r+1$, maximized at $n=0$ by sliding this interval. Summation by parts gives $(Fv)_n\le\sum_m w_m/d_m$.

Two inequalities interact. First
$R_{mm}-(U_m+w_m/2)=(a_m-a_{m+1})/2\ge0$.
Second, $w_m\le4\theta I_1$ from (1), so
$U_m+w_m/2\le2\theta I_1D_m$.
Together $d_m\ge\eta+c(U_m+w_m/2)$. Apply the convex midpoint bound on consecutive intervals of lengths $w_m$, whose sum is at most $M$. This gives

$$
 (Fv)_n\le\sum_m\frac{w_m}{\eta+c(U_m+w_m/2)}
 \le\int_0^M\frac{ds}{\eta+cs}=\frac{\log(1+cM/\eta)}c.
$$

Since $d_mv_m=1$, the symmetric weighted row test implies $F\preceq [\log(1+cM/\eta)/c]\operatorname{diag}(d_m)$. To see the test directly, bound $2|u_i u_j|$ by $|u_i|^2v_j/v_i+|u_j|^2v_i/v_j$ for finitely supported $u$ and sum with the nonnegative symmetric off-diagonal entries. This proves (11). The $1$ in $c$ comes from retaining $R$. $\square$

## 6. What the strained films test

The external observations used numerically come from the [Sr series, v2, Fig. 1g–h and caption, text around Fig. 4a–c](https://arxiv.org/pdf/2603.01120v2). The material is $\mathrm{La}_{3-s}\mathrm{Sr}_s\mathrm{Ni}_2\mathrm O_7$ on $\mathrm{SrLaAlO}_4$. The 98% resistive onsets for $s=0,0.09,0.21$ are $43.2,45.3,35.3$ K. The $s=0.38$ film shows an upturn and no reported superconducting transition. The collective spin fits have $S J_z\simeq44.4$ meV for the first three and a much less constrained $35.2$ meV for the last. Strong damping at the last composition limits that interpretation.

The paper reports a **spin-wave exchange product**. It does not measure our isolated dimer gap $J$. I use a shared sensitivity range $[44.4,88.8]$ meV, spanning using the product itself and dividing by $1/2$. This is a chosen range, not a statistical confidence interval. In a second calculation I use twice the fitted products for a concrete scale comparison. In particular neither the damped fourth spectrum nor the measured dispersion is modeled by a sharp line with guaranteed accuracy.

Other series associate superconductivity with [interlayer coherence in capped films](https://www.nature.com/articles/s41563-026-02750-z) and show that [annealing and substitution change competing orders and the Fermi surface](https://arxiv.org/abs/2610.01757). Such changes can affect $G$, $J$, momentum structure and phase stiffness together. No orbital occupations or parity-resolved absolute moments are imported from these different samples.

### Direct spectral requirement

If each onset is identified with the pairing instability, (7) requires $g\max N_a\,\delta$ above **16.136, 16.920, 13.185 meV** respectively (rounded down). Half these values give conservative tests of majority contribution in (8). The required measurements include the absolute orbital-resolved parity spectra near the transition, their low-frequency part, the effective local vertex and the two densities. A momentum cut, a collective-mode energy or integrated intensity in arbitrary units does not supply them.

### Calibration with a half-filled parent

Next impose equal densities, a fully occupied projected $z$ sector at $s=0$ ($p_2=1$), the dimer lines of Section 4 and marginality at each stated onset. Denote the three temperatures by $T_i$ in order. For a common $J$, write

$$
 G_i^*(J)=k_BT_i/\Lambda(K_2(T_i,J)).
$$

These are coupling requirements for *no* $z$ holes at the respective temperatures. Set $G_0=G_0^*$. At another onset any admissible populations require $G_i\ge G_i^*/p_2$ by (10), interpreted as impossible for $p_2=0$. In the empty limit at $T_2$, $h=1-G_2^*/G_0$ gives marginality for unchanged $G_0$. In the split limit the marginal hole fraction is the crossing of (6) along $p=2h$. Theorem 2 makes this crossing unique when bracketed, since any attaining vector has strictly positive $K_2$ expectation. Norm continuity follows from affine dependence on $h$.

| $J$ (meV) | $G_0^*$ (meV) | $G_1^*/G_0^*$ | $h$ at 35.3 K, empty | $h$ at 35.3 K, split with $b=400$ meV |
|---:|---:|---:|---:|---:|
|44.4|[17.2475, 17.2477]|[1.03558, 1.03562]|[0.12813, 0.12816]|[0.02253, 0.02255]|
|60|[19.1118, 19.1121]|[1.02932, 1.02936]|[0.10849, 0.10854]|[0.01821, 0.01823]|
|88.8|[22.8678, 22.8690]|[1.02379, 1.02390]|[0.09032, 0.09047]|[0.01397, 0.01401]|

These are intervals for marginality at a specified temperature, without a uniqueness assumption about temperature sweeps. The value $b=400$ meV is illustrative. There is no identification of a particular experimental loss peak with this one-electron splitting.

Over the **whole shared interval** of $J$, the verifier proves

$$
 G_1/G_0>1.020,\qquad
 G_2=G_0\ \Longrightarrow\ h_2<0.130,\quad
 \text{and if split, }h_2<0.034\ \text{for every }b>0.        \tag{12}
$$

For the last statement replace $K_1$ by its upper bound $-I/4$. The inequality at $h=0.034$ then excludes all larger split fillings by the same ordering argument. The two later tests in (12) are separate comparisons to the parent. The first already prevents fitting all three onsets with a single $G$ in this calibration. If each Sr contributed one hole and **all** went to $z$, the nominal change at $s=0.21$ would be 0.105 hole per Ni. The split bound would permit less than $0.034/0.105<0.324$ of that nominal change. Counting Sr this way is a counterfactual for interpretation. The films need not realize this charge partition.

The small rise at the second composition is used literally. No uncertainty in sample reproducibility, onset definition, exchange fits or stiffness is included in (12). A 2% bound on $G\propto N J_H^2$ is not a 2% bound on $J_H$.

## 7. An inverse construction and two false diagnostics

Relax the half-filled parent assumption. Use $G=26$ meV, $b=400$ meV and the same $J=88.8$ meV for the three superconducting compositions. At $s=0.38$ set $J=70.4$ meV. Choose the following distributions, constant with temperature for each sample. Only the conditional spin populations are thermal.

| $s$ | $h$ | $p_1$ | $p_0=h-p_1/2$ | certified $T_{\rm pair}$ (K) | observed 98% onset (K) |
|---:|---:|---:|---:|---:|---:|
|0|0.05|0.027295|0.0363525|[43.16, 43.24]|43.2|
|0.09|0.06|0.015406|0.052297|[45.26, 45.34]|45.3|
|0.21|0.07|0.048157|0.0459215|[35.26, 35.34]|35.3|
|0.38|0.15|0.300000|0|excluded for all $T>0$|none reported|

**How this was constructed.** I chose the energy scales and increasing mean hole counts, then adjusted $p_1$ separately to put each of the first three instabilities at the reported temperature. At each mean filling the verifier shows that the empty and split endpoints straddle marginality at the target. For the indicated intermediate values, it proves strict instability at the lower temperature endpoint and exclusion on the entire interval from the upper endpoint through 70 K. Above 70 K, use $\delta\le M_o\le 1$ and (7). Continuity on $T>0$ follows from (1) by locally uniform summability of the Fourier coefficients and continuity of the populations. Hence these are brackets on the **highest** instability temperatures, even in the presence of possible reentrance. The study did not measure those charge probabilities. In particular the large empty-rung fractions at the first three compositions would need a physical explanation.

For the last row (11) has $M=0.775$, $\eta=0.15$, $I_1=0.70/70.4+0.075/400$ in inverse meV, and the resulting row bound is below 0.957. At the **same** $h=0.15,J=70.4,G=26,b=400$, set $p_1=0$ instead. The verifier gives strict instability at 40 K. Thus the absence of pairing is not forced by that mean occupancy or the smaller $J$. Only the distribution of holes across rungs changes in this comparison.

There are two pitfalls in reading such data.

1. **The sign of the filling slope.** The first two rows have more holes but fewer spinful one-electron rungs at the larger $s$. The thermal spin response can therefore produce an increase in $T_{\rm pair}$ at constant $G,J,b$. The fixed-Hamiltonian charge-equilibrium result in Section 4 rules out this explanation in that more restrictive ensemble. Observing the rise alone cannot identify either enhanced phase coherence or enhanced interaction.
2. **The sign of the static interlayer interaction.** Define $d=\theta[\chi_o(0)-\chi_e(0)]$ at zero Matsubara transfer. The last row has $d\in[0.0040932,0.0040933]$ at 45.3 K yet fails to pair at every temperature. Conversely take $h=0.035,p=0.07,J=88.8,b=400,G=26$ in the same units. At 6 K, $d\in[-0.0066249,-0.0066248]$ but the normal state is linearly unstable. The values follow from

$$
 d=p_2[(1-2t)f_0(J/\theta)-2t]+(p/4)[f_0(b/\theta)-1].
$$

The second example concerns the instability at a specified temperature, without identifying that temperature with its upper transition. The nonzero frequency transfers in (2) matter even for the sign test.

### An equilibrium check on the inverse construction

The freedom to choose charge fractions has a calculable price. Use a projected $t$-$J$ rung whose exchange is $J(\mathbf S_1\cdot\mathbf S_2-n_1n_2/4)$. Take the empty energy to be zero, the one-electron energies to be $\pm b/2$ with spin degeneracy two, and the singlet and triplet energies to be $-J,0$. A term linear in electron number can be absorbed into the chemical potential. Write $a=e^{-J/\theta}$ and $d_b=e^{-b/\theta}$. The charge-equilibrium identity in Section 4 gives

$$
 \rho(h,p)=\frac{(h-p/2)(1-h-p/2)}{p^2}
 =\frac{Z_0 Z_2}{Z_1^2}
 =e^{-(b-J)/\theta}\frac{1+3a}{4(1+d_b)^2}.                  \tag{13}
$$

For $b\ge J$, $d_b\le a$ and $d_b/(1+d_b)^2$ is increasing up to one. Thus $\rho\le (1+3a)/[4(1+a)^2]\le9/32$, the maximum occurring at $a=1/3$. Yet $\rho(0.0355,0.068)>9/32$. For $0.0355\le h\le1/2$, equilibrium therefore requires $p>0.068$ by the monotonicities in Section 4. Larger $h$ than $1/2$ is already excluded by (12). The split exclusion point $h=0.034,p=0.068$ in Section 6 and Theorem 2 now imply a stronger physical restriction in the half-filled parent test,

$$
 \boxed{G_2=G_0,\quad b\ge J,\quad\text{equilibrium as in (13)}
         \quad\Longrightarrow\quad h_2<0.0355 .}
$$

Here holes need not be forced onto distinct rungs. In this equilibrium limit, putting all the nominal $s=0.21$ holes into $z$ would be inconsistent with the observed third onset under the calibration assumptions.

Next lower the empty energy by $U_{\rm empty}$ while keeping the occupied spin spectra fixed. This multiplies (13) by $e^{U_{\rm empty}/\theta}$. At the three reported temperatures the **specific constructed populations** would require, in order,

$$
 U_{\rm empty}= b-J+\theta\log\frac{4\rho(h,p)(1+d_b)^2}{1+3a}
 \quad\in\quad (330,331),\ (337,338),\ (324,325)\ {\rm meV}.
$$

The verifier compares exponentials to bound these offsets. They refer to individual equilibrium snapshots at the targets. A common offset cannot give all three. This calculation neither measures a binding energy nor puts a lower bound on other models of charge redistribution. It makes the extra physics implicit in this particular fit quantifiable.

The fourth composition also admits a test without frozen populations. With $U_{\rm empty}=0,h=0.15,b=400,J=70.4$ and $T\le70$ K, the right hand side of (13) is at most $\exp[-(b-J)/(70k_B)]<\rho(0.15,0.29)$, so $p>0.29$. Already at $p=0.29,p_2=0.705$, (11) is below 0.99 with $G=26$. By Theorem 2 pairing is excluded throughout that range, and above it by (7). This is an equilibrium example of complete suppression at the chosen mean filling.

## 8. Reproducible certificate

The companion `verify_all.py` is a proof checker for the numerical assertions, with deterministic witness generation. Its only imports are `fractions.Fraction` and `functools.lru_cache`. No input data files are required. All displayed decimal inputs in the calculations are exact rationals. The SI conversion used is $k_B=138064900/1602176634$ meV/K. Exactness here refers to computation conditional on the inputs.

### Enclosures

The code uses integers in units $10^{-16}$ with directed rounding and exact rational endpoints for parameter subdivision. It checks the enclosure of $\pi$ via $16\arctan(1/5)-4\arctan(1/239)$ and alternating remainders. This identity follows from the tangent addition law, selecting the angle in the first quadrant for $\pi/4$. For $0\le y\le48$ the positive exponential series through term 160 has a remainder smaller than its last term, by the geometric ratio bound $48/161<1/2$. The reciprocal encloses $e^{-y}$. For larger $y$ monotonicity and zero give safe bounds. This yields the triplet and $\tanh$ intervals. For $l>0$, the rational factor $2y/(y^2+z^2)$ decreases with $z=2\pi l$ and peaks in $y$ at $z$. Use endpoint minima and a clamped peak for the maximum, together with monotonicity of the thermal factor. The special $l=0$ limit is handled separately.

### Lower witnesses and upper bounds without a frequency cutoff

All comparisons in the numerical part have the form $K=\sum_i a_i B(y_i)-qI$, $a_i,q\ge0$. Put $W=\sum a_i$ and $F^\Sigma=\sum a_iF(y_i)$. In the diagonal of $B$ cancel $f_0$ algebraically to obtain $f_{2n+1}-2\sum_{l=1}^n f_l$. Off-diagonal entries are nonnegative. For a lower bound use a nonnegative vector supported on the first $m$ coordinates and evaluate the quadratic form with entrywise lower bounds. A positive diagonal of $K-cD$ alone also suffices. The vector iteration is only a search. Failure of a numerical iteration to converge would not prove any bound.

For an upper comparison at $c>0$, use a positive head $v_0,\ldots,v_{m-1}$ and a constant tail $v_n=z>0$ for $n\ge m$. With bars denoting upper bounds and underlines lower bounds, the verifier requires

$$
 \begin{aligned}
 \sum_{j<m}\overline K_{nj}v_j+
 \left(\overline W-\sum_{j<m}\underline F^\Sigma_{nj}\right)z
 &<cD_nv_n,\qquad n<m,\\
 \sum_{j<m}\overline F^\Sigma_{mj}v_j+
 (\overline W-\underline q)z &<c(2m+1)z .
 \end{aligned}                                                   \tag{14}
$$

The first line bounds the full tail by the row sum. The second works for every tail index since both frequency distances to a head column grow, $R\ge0$, and the tail-to-tail row sum is at most $W$. Use the weighted row argument of Section 5 on the off-diagonal, with the actual diagonal left unchanged. The constant tail need not be square summable. The test applies to finitely supported trial vectors and gives a uniform strict gap relative to $D$ by the finite head and increasing tail denominator. Thus $\Lambda(K)<c$. A bound on a whole closed input interval uses the same witness for every point in it.

For (7), 84 closed subintervals cover $0\le y\le64$ with $m=24$. The lower witness uses $y=7.65$. For $y\ge64$ use $v_n=\max(1/D_n,1/33)$. Every $F_{nm}\le4/y$, the row mass is one, and $D_nv_n\ge1$. The bound

$$
 \frac4{64}\sum_{j=0}^{15}\frac{1}{2j+1}+\frac1{33}<0.23070
$$

therefore suffices after dropping $R$. This proves the strict upper bound on the supremum without sampling an unbounded interval.

The offset and equilibrium checks use (13) with the same exponential enclosures. For the pointwise calibration, $m=48$ and testing both ends of each reported $G$ bracket encloses the ratio $\theta/\Lambda$. For the continuous $J$ test, 108 closed cells and $m=28$ suffice. A positive lower Rayleigh quotient for the parent throughout a cell gives an upper bound on $G_0$. With that worst case, test the second onset at $1.020 G_0$ and the third at $G_0$, using the same cell for $J$. All cell splits are exact bisections. For the constructed transitions $m=48$, the tests use the minimum $\theta/G$ on each temperature interval and enclose every coefficient on that interval. The 6 K witness uses $m=80$. To verify (11) against 0.957 the code lower-bounds $\exp(0.957c)$ by its positive polynomial through degree 23 and compares with $1+cM/\eta$.

Seven negative controls demand strict refutations of changed statements. They alter the constant, remove the odd normal term, remove the one-electron even term, exchange a sample population, relax the all-temperature example's spinful fraction, change the calibration gap, and impose the unchanged parent coupling at 45.3 K. A rejected mutation has an opposite inequality certificate. The code does not count a timeout, iteration failure or malformed input as a successful control.

## 9. Remaining experiment and limitations

For a controlled comparison, measure the two parity-resolved $z$ spin spectra on the same samples near onset, including the quasielastic response, with the momentum average and absolute per-rung normalization appropriate to the local model. Determine $N_\pm$, constrain the low-energy spin vertex independently, and measure $n_z$ with a stated orbital convention. Use (7)–(8) before assuming sharp dimers. If justified, compare (9) with an independent rung charge correlation, and then use (10). A rise in pairing temperature under confirmed increasing $h,p$ at fixed spin lines, densities and vertex would falsify that restricted driver. Comparing the gap-opening and phase-ordering temperatures separately is essential for testing the coherence scenario.

The current data used here do not supply that set of inputs. A fluctuating itinerant $z$ sector can redistribute the even spin line, and oxygen and charge-transfer states can change the projected moment sum. Spatially dispersive pairing, momentum-dependent Hund or Kondo vertices, direct $x$ spin fluctuations, charge hybridization, competing order and disorder can all change the kernel. A two-dimensional phase-ordering transition can occur below its pairing scale. Neither the inverse construction nor the exclusion of one calibration identifies the dominant microscopic interaction in the films. The result is a conditional mechanism test and a demonstrated failure of using the mean occupation or the static transfer alone.
