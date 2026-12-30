# How many exposed moments would the bilayer nickelate upturn require?

**PC-8368 (PC-008368) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A fit can pass a line-shape test and fail a spin count. I give two bounds on the amount of magnetic scattering needed to reverse the temperature coefficient of resistivity. Both allow an arbitrary distribution of Kondo scales. One treats thermally activated moments and requires only a metallic background. The other uses curvature in $T^2$ to account for the metallic resistance hidden under the upturn. Both allow current redistribution in a passive network. I couple the curvature bound to a parallel correction in conductance and derive a separate, sharp local spin-count test on a projected bilayer rung.

Applied to the deposited pressure data and a high-Sr transport trace, the tests give different constraints. At 13 GPa a fixed-population Hamann explanation needs a saturation amplitude of at least 0.459 mΩ cm under the specified background and error assumptions. In the $x_{\rm Sr}=0.38$ film a simple logarithm fails in both resistance and conductance under explicit shape conditions. A thermally activated dimer model with all gaps at least 3 K also fails there. With a low-temperature cutoff, three quite different transport models reproduce both routes. An independent check on the $x_{\rm Sr}=0.21$ oxygen series rules out a particular one-moment-per-singly-occupied-rung implementation under a specified carrier count. The constraints do not select the microscopic source of the upturn.

## 1. What is being tested

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008368/) asks whether the same loss of interlayer singlets can account for two tuning routes. The [review, Sec. on normal state properties and Fig. 6](https://arxiv.org/pdf/2606.15298v2) and the [two-component calculation, pp. 3–5 and Fig. 3](https://arxiv.org/pdf/2606.04821v2) distinguish an orbital-doping-dependent scattering rate in the stoichiometric model from explicitly broken bonds at defects. The former calculation also allows thermal loss of singlets and changes of the single-particle spectra. A logarithmic single-particle self-energy is insufficient to fix electrical transport in a multiband film. The current vertices, momentum relaxation, parallel bands and their weights matter.

Here the proposed mechanism is tested at three levels.

1. Can a thermally released population, multiplied by a bounded Kondo crossover, even give the observed **sign and size** of the upturn?
2. If the moments persist through the window, how large must their scattering be? What would a quantum correction in conductance have to supply instead, or in combination?
3. In a specified microscopic limit, can the proposed $d_{z^2}$ sector supply enough singly occupied pairs of sites?

The first two questions have answers independent of a fit to a particular Kondo temperature. The third needs additional hypotheses. The numerical statements below are conditional on the transcribed transport observations. None of the chosen error intervals is a published confidence interval.

## 2. Samples and observations

Temperatures are in K and resistivities in mΩ cm throughout. Use natural logarithms. The following are three separate sources of information.

* **P** uses sample S3, a nominal 1.5 unit cells of $\mathrm{La}_{2.85}\mathrm{Sr}_{0.15}\mathrm{Ni}_2\mathrm O_7$ plus 1.5 of $\mathrm{La}_{2.5}\mathrm{Pr}_{0.5}\mathrm{Ni}_2\mathrm O_7$. The [final study, Figs. 3–4 and Methods](https://doi.org/10.1038/s41467-026-69660-1) and [source archive](https://doi.org/10.6084/m9.figshare.30363781) give onset temperatures 48.5, 45.7, 43.8, 42.8 at 7, 9, 11, 13 GPa for the extrapolation criterion. The higher 61.5 K value at 9 GPa uses a deviation criterion. I use approximately 70–220 K to stay above both. S4 has a different pressure medium and also shows the upturn. I make no quantitative S4 claim. The paper flags pressure-dependent geometry and disorder. Its Hall measurements through 2.6 GPa cannot determine the high-pressure carrier count.
* **S38** uses the blue $x_{\rm Sr}=0.38$ trace of [the Sr series, Fig. 1g and Methods](https://arxiv.org/pdf/2603.01120v2). It spans the low-temperature upturn without a superconducting drop. The same study reports superconductivity at 0, 0.09 and 0.21 and heavily damped magnetic excitations at 0.38. A broadened spectrum gives no direct count of uncoupled spins. Only the high-Sr trace enters the fits.
* **O06, O10** are cycles 6 and 10 of the **same nominal Sr content 0.21**, selected to contrast moderate and larger upturns. See [the transport study, Fig. 1a](https://doi.org/10.1103/qrkk-l2ng), [its supplement, pp. 22–23](https://arxiv.org/pdf/2508.15284v2) and [data deposit](https://doi.org/10.5281/zenodo.17976515). The control variable here is vacuum annealing after oxidation. This series tests how far the same interpretation can be pushed when oxygen changes. It cannot establish a pure Sr derivative.

These are representative windows selected after inspecting the curves. The theory below uses three temperatures $x<y<z$ per trace, plus one colder pair in S38. In particular $x$ without a subscript denotes temperature. The columns are the actual vertices or deposited values, rounded here for display. The verifier uses the full embedded decimals and the exact axis transform in §9.

| Trace | $x,y,z$ | $r_x,r_y,r_z$ | radius $\epsilon$ | gap threshold $d$ in K |
|---|---|---|---:|---:|
| P11 | 69.9763, 109.975, 220.006 | 0.62414, 0.61205, 0.66030 | 0.001 | 90 |
| P13 | 69.9487, 120.04, 219.983 | 0.77857, 0.75440, 0.79451 | 0.001 | 100 |
| S38 | 4.9620, 14.9663, 80.0000 | 0.235430, 0.216176, 0.210584 | 0.001 | 8 |
| O06 | 39.3804, 78.6878, 150.386 | 1.30095, 1.20058, 1.23792 | 0.006 | 60 |
| O10 | 39.9271, 79.5687, 149.882 | 2.19582, 1.94941, 1.89916 | 0.010 | 60 |

The radii stress the effect of independent point errors, about half a percent of the middle ordinate for the Sr and annealing traces and about 0.13–0.16% for P. I also report the result at 1% and the error needed to erase a sign. A common multiplicative calibration of resistance scales the amplitude bounds linearly, the conductance bounds inversely and leaves resistance ratios unchanged. Temperature-dependent calibration is a separate risk.

## 3. Pair test for thermal exposure of moments

### Transport hypotheses

Consider any fixed finite network of positive scalar resistors, with fixed source and sink and unit total current. Absorb a common, temperature-independent geometric conversion into the resistances. This includes homogeneous sheets and parallel bands or layers. It assumes the reported resistivity tracks a dissipative effective resistance. An arbitrary four-terminal transfer voltage in a changing contact geometry need not have this property.

For edge $e$ take
$$
 r_e(T)=B_e(T)+\int A_e(d\theta)\,f_\theta(T)\,H_a(\log(T/T_K)),\qquad
 H_a(v)=\tfrac12\left(1-\frac{v}{\sqrt{v^2+a^2}}\right).
$$
Here $B_e\ge0$ is nondecreasing, $A_e$ is a finite positive measure, $T_K>0$, and $a=\pi\sqrt{S(S+1)}\ge a_0=\pi\sqrt3/2$. The index $\theta$ can vary all these scales jointly. This is the [Hamann interpolation](https://doi.org/10.1103/PhysRev.158.570) in the convention with $\pi^2 S(S+1)$ under the radical, also displayed in [this transport application, p. 2](https://arxiv.org/pdf/2509.10398). It is a phenomenological envelope, especially at $T\ll T_K$. Its logarithmic tails need not describe the low-temperature Fermi-liquid limit.

Allow $f=1$ for a persistent moment or $f_\Delta(T)=3/(3+\exp(\Delta/T))$ for a singlet with a triplet at energy $k_B\Delta$, $\Delta\ge0$. The latter is its equilibrium triplet probability from the four-state partition function. Multiplying by $H$ assumes incoherent scattering proportional to that population. A general interacting bilayer need not factor this way. The proof below works for any nondecreasing $0\le f\le1$ if the hard subset satisfies the stated ratio condition.

Let $R_T$ be the effective resistance. For a unit flow $i$ let $E_T(i)=\sum_e r_e(T)i_e^2$. The physical flow $i_T$ minimizes $E_T$. Indeed $i-i_T$ has zero divergence and its scalar product with the voltage drops $r_e i_{T,e}$ vanishes by summation over nodes. Expanding the square gives $E_T(i)\ge E_T(i_T)=R_T$. In particular a rise on cooling cannot be obtained by rearranging the current among fixed metallic paths with added static residual resistances.

### Proposition 1

Write $\ell=\log(y/x)$ and set
$$
 U=\exp(3\ell/(2\pi)),\qquad M=\ell/\sqrt{\ell^2+3\pi^2}.
$$
Call a contribution hard when $f(y)\ge U f(x)$, and call the rest soft. One may conservatively assign additional terms to the soft subset. Denote by $F_y$ the fraction of the total Joule power at $y$ in soft magnetic contributions. Let $\mathcal A_y^{s}=\sum_e i_{y,e}^2\int_{\rm soft} A_e(d\theta)$. If $R_x>R_y$, then
$$
 F_y\ge\frac{R_x/R_y-1}{U-1},\qquad
 \mathcal A_y^{s}\ge\frac{R_x-R_y}{M}. \tag{1}
$$
These two bounds have different units and use different extremal inequalities.

**Proof.** Set $v=\log(T/T_K)$ and $u=v/\sqrt{v^2+a^2}$. Then
$$
 -\partial_v\log H_a=(1+u)\sqrt{1-u^2}/a
 \le 3\sqrt3/(4a)\le3/(2\pi).
$$
The maximum occurs at $u=1/2$. Thus $H_x/H_y\le U$. Hard contributions have no positive cooling increment. A soft contribution has increment at most $(U-1)f_y H_y$ per unit amplitude. It is also at most $H_x-H_y$ since $f_x\le f_y\le1$. The derivative $-H_a'$ is even and decreasing away from zero. Its integral over an interval of length $\ell$ is largest for the centered interval, giving $\ell/\sqrt{\ell^2+4a^2}\le M$. Finally $R_x-R_y\le E_x(i_y)-E_y(i_y)$. Summing the two increment bounds proves (1). The second kernel constant is attained for $f=1,\ S=1/2,\ T_K=\sqrt{xy}$.

For the triplet model it suffices that
$$
 \frac{\exp(d/x)+3}{\exp(d/y)+3}\ge U. \tag{2}
$$
The ratio increases with gap because its log derivative is the difference of $t^{-1}/(1+3\exp(-d/t))$ at $x$ and $y$. Hence all $\Delta\ge d$ are hard. The verifier divides the left side by $U$ and checks a strict margin for each row. This sufficient threshold leaves the actual exchange undetermined. More generally, if $-\partial_{\log T}\log H\le\gamma$, replace $U$ by $(y/x)^\gamma$. The sign argument then survives separately from the amplitude calculation.

**Implication.** A large reservoir of strongly bound singlets thermally exciting an exponentially small scattering population can give the wrong temperature dependence even at arbitrary density. The cold S38 pair at 1.71769 and 6.01871 K gives a ratio in (2) exceeding $1.033\,U$ at $d=3$ K. With $\epsilon=0.001$ at nominal temperatures it requires $F_y>0.0681$ and $\mathcal A_y^s>0.0580$ mΩ cm from persistent moments or softer gaps. Allowing independent temperature shifts of 0.03 K as well still gives a ratio greater than $1.001\,U$ and $F_y>0.0665$. The margin in the gap test is then small. This does not cap the gap of the majority of rungs. The result could also signal a different transport kernel. A separate nonmagnetic upturn invalidates the purely magnetic attribution in (1).


## 4. A curvature bound with a parallel disorder correction

For this section require **fixed** magnetic weights ($f=1$, constants absorbed into $A_e$). Require the background on each edge to lie above its chord in $T^2$ on the three temperatures. This holds for any nonnegative sum of $T^p$ with $0\le p\le2$. It also allows smooth crossovers that obey the chord condition. A steep phonon crossover, superconducting fluctuations, varying carrier density or a temperature-dependent scattering population can violate the assumption.

Define
$$
 w=\frac{z^2-y^2}{z^2-x^2},\qquad
 \mathcal D h=w h_x+(1-w)h_z-h_y,\qquad
 L=\mathcal D(-\log T)=w\ell-(1-w)\log(z/y)>0.
$$
The last inequality is strict convexity of $-\tfrac12\log(T^2)$. A metallic $T^2$ term and a residual resistance drop out exactly. A subquadratic metallic term works against the measured positive chord excess.

### Proposition 2

Put $\mathcal A_y=\sum_e i_{y,e}^2\int A_e(d\theta)$ and $\kappa=0.193$. Then
$$
 \mathcal D R\le\kappa L\,\mathcal A_y . \tag{3}
$$

**Proof.** With $s=T^2$ and $v=\log(T/T_K)$, the ratio of second derivatives with respect to $s$ is
$$
 \frac{d_s^2 H_a(v)}{d_s^2(-\log T)}
 =-H'_a(v)+\tfrac12 H''_a(v)
 =\frac{1+3u/[2a(1+u^2)]}{2a(1+u^2)^{3/2}},\qquad u=v/a .
$$
For $u\le0$ the upper bound $1/(2a_0)$ suffices. For $u\ge1$ use $(1+3/(4a_0))/(2a_0\sqrt8)$. Between 0 and 1 the expression is largest in $a$ at $a_0$. Direct interval evaluation on the 1,000 closed cells of width $1/1000$ gives an upper bound $0.192253$. Consequently $H_a-\kappa(-\log T)$ is concave in $s$ for every scale. Integrate the resulting chord inequality with the positive weights. Evaluating both endpoint energies with the *same* minimizing flow at $y$ gives $\mathcal D R\le\sum_e i_{y,e}^2\mathcal D r_e$ and proves (3). Neither differentiation of the measure nor a smooth macroscopic current pattern is required.

An alternative fixed kernel can be tested by replacing $\kappa$ by any proved upper bound on $-H'+H''/2$, with derivatives in log temperature. A permitted positive edge-background chord excess with weighted total $b$ adds $b$ to the right side of (3). This gives an explicit sensitivity test for nonmetallic background contributions.

### Proposition 3

Use numerical resistivity units as above. Model a net conductance deficit $D$ in parallel with the intrinsic network by
$$
 g_T=\frac1{r_T}=\frac1{R_T}-D_T,\qquad D_T\ge0,\quad g_T>0 .
$$
Here $r_T$ is the observed resistivity. Use the dimensionless coefficient $C$ such that the conductance correction has slope at most $C e^2/(\pi h)$ per natural log temperature per square. The conversion for thickness $t_{\rm nm}$ is
$$
 K=\pi(h/e^2)t_{\rm nm}/10^4,\qquad \pi G_\square/(e^2/h)=K g .
$$
Use $t_{\rm nm}=6.2$ as a reference. Thus $K\simeq50.27786$. Assume that the two successive slopes of $-D$ in log temperature are nonnegative, nondecreasing and at most $C/K$. This includes a plain log and positive mixtures of terms
$$
 D(T)=\frac{c}{Kp}\log\frac{T_{\rm ref}^p+T_s^p}{T^p+T_s^p},\qquad c\ge0,\quad p>0,\quad T_{\rm ref}\ge z ,
$$
with $C=\sum c$. This is a restricted interference or interaction correction with possible low-temperature saturation. Disorder can also generate local moments, activated conduction or changes of connectivity outside this family.

Set $J=-\mathcal D g/L$. Then
$$
 KJ\le C+K\kappa\,\mathcal A_y/R_y^2. \tag{4}
$$
Indeed, tangent convexity of the reciprocal gives $\mathcal D(1/R)\ge-\mathcal D R/R_y^2$. If the two slopes are $m_1\le m_2$, then $\mathcal D D=w\ell m_1-(1-w)\log(z/y)m_2\le LC/K$. Combining gives (4).

For a pure conductance correction the lower bound is $C\ge KJ$. With $D_y/(1/R_y)\le\eta<1$, $R_y\ge(1-\eta)r_y$. Thus both mechanisms can be constrained simultaneously,
$$
 \mathcal A_y\ \ge\ \frac{(1-\eta)^2 r_y^2}{\kappa}\,[J-C/K]_+ . \tag{5}
$$
Without a bound on the absolute deficit, its slope alone does not calibrate the intrinsic resistance. In the absence of any deficit the direct resistance inequality (3) is preferable.

### Numerical consequences

Use the adverse corner $(r_x-\epsilon,r_y+\epsilon,r_z-\epsilon)$ in (1), (3) and $J$ since every term is monotone in its own argument. In (5) also bound the factor $r_y^2$ from below by $(r_y-\epsilon)^2$. Entries are lower bounds rounded down. Amplitudes are in mΩ cm. The columns refer to different hypotheses.

| Trace | $F_y$ (1) | $\mathcal A_y^s$ (1) | $\mathcal A_y$ (3) | $C$ alone (4) | $\mathcal A_y$ (5), $C\le6,\eta\le0.2$ |
|---|---:|---:|---:|---:|---:|
| P11 | .0683 | .1218 | .3171 | 7.84 | .0454 |
| P13 | .0997 | .2244 | .4593 | 7.53 | .0576 |
| S38 | .1144 | .0867 | .0839 | 15.97 | .0304 |
| O06 | .1869 | .7002 | .9720 | 6.06 | .0056 |
| O10 | .2963 | 1.8009 | 2.1170 | 4.72 | 0 |

The comparison $C=6$ assigns one unit to each of six bilayer blocks. It is a benchmark. The number of coherent channels, dephasing exponents and interaction couplings are unmeasured here. Even a budget of 12 is insufficient for S38 under (4) with nominal thickness and no magnetic term. This conclusion holds on additionally perturbing all three S38 temperatures independently by 0.03 K, for which $C>15.04$. With thickness changed by a factor $\lambda$, scale the inferred $C$ by $\lambda$ for fixed reported resistivity. A free fit with a very large $C$ need not be a controlled weak-localization expansion.

**Sensitivity.** The critical absolute error radii for the signs of the pair and resistance chord statistics are $(r_x-r_y)/2$ and $\mathcal D r/2$. For P11 they are 0.006045 and about 0.00904, and for P13 they are 0.012085 and about 0.01383. Allowing independent **1%** changes in all three ordinates still gives (3) bounds of 0.1115, 0.2200, 0.0711, 0.8040 and 1.8405 in table order. These larger errors weaken the microscopic population tests below.

For comparison, at the nearest 70, 120, 220 K in S3 the signed statistic $\mathcal D r/(\kappa L)$ changes from about $-0.0138$ at 7 GPa to $+0.1045$ at 9 GPa. This detects an excess over a background concave in $T^2$ even where the net resistance still increases between 70 and 120 K. It does not establish a critical pressure. The 9 GPa sign vanishes at an absolute radius of about 0.00291.


## 5. A low-temperature distinction that does not need an amplitude fit

Take three S38 vertices at approximately 1.71769, 4.96200 and 14.96634 K with resistivities 0.247356, 0.235430 and 0.216176. Let $s_1(f),s_2(f)$ be successive forward secant slopes against $\log T$. Independently vary each ordinate by 0.0015 and each temperature by 0.03 K. Then
$$
 s_1(r)-s_2(r)>0.000228,\qquad K[s_2(1/r)-s_1(1/r)]>2.005 .
$$
For example the worst first cooling slope in resistance is bounded above by $(r_1-r_2+2\epsilon)/\log[(T_2-0.03)/(T_1+0.03)]$, and the second from below by $(r_2-r_3-2\epsilon)/\log[(T_3+0.03)/(T_2-0.03)]$. The conductance comparison uses the same adverse corner of the resistivities and takes reciprocals.

These signs simultaneously exclude two *uncut* logarithms on this window, for any coefficient.

* An additive $-\log T$ in resistance with a background convex in $\log T$ would have $s_1(r)\le s_2(r)$. Positive sums of powers qualify.
* An additive $\log T$ in conductance with a background concave in $\log T$ would have $s_2(1/r)\le s_1(1/r)$. For example, each parallel $1/(a+bT^p)$ qualifies while $0\le bT^p\le a$, since its log-coordinate second derivative is $p^2 bT^p(bT^p-a)/(a+bT^p)^3$.

Adding any affine function of $\log T$ preserves both slope differences. The flattening supplies information that a minimum alone cannot give. It cannot distinguish a magnetic cutoff from saturation of dephasing or loss of a conducting band. The shape assumptions of this section are separate from those of §4.

## 6. A microscopic supply test

### A calibrated limit

The bounds so far need no identification of carrier density. To make an absolute count, impose **all** of the following idealizations.

* There are $N=6$ equivalent, uniformly conducting bilayers in parallel, with nominal total thickness 6.2 nm. Each has one circular parabolic transport band, with $n_c$ mobile carriers per in-plane rung. A rung consists of the two Ni sites directly across the bilayer. In P the identical-layer approximation averages two different constituents and is especially uncertain.
* Independent incoherent scattering rates add. Each active scatterer has at most one isotropic two-dimensional unitary scattering channel per incident carrier, and the amplitude refers to its full unitary-normalized interpolation. No large-angle enhancement from multiple partial waves, coherent lattice scattering, changing mass or carrier depletion is included.
* For the singly occupied rung hypothesis, a projected $d_{z^2}$ rung with exactly one electron supplies at most one such center. A fully occupied singlet and an empty rung supply none. Thermally excited triplets are absent for (3). In (1) they can additionally be present if all their gaps pass (2), so only persistent centers contribute positively. Soft triplets invalidate the single-occupancy interpretation of (1).

In two dimensions a sole $s$ wave gives $\sigma_{\rm tr}=4\sin^2\delta_0/k_F\le4/k_F$. This follows from the [partial-wave formula, Eqs. 13–14](https://www.osti.gov/servlets/purl/1849696) and isotropy. With areal densities $n_i^{(2)},n_c^{(2)}$, the rate is at most $n_i^{(2)}(\hbar k_F/m)4/k_F$. Multiplying by $m/(n_c^{(2)}e^2)$ gives the per-bilayer sheet resistance ceiling $(2/\pi)(h/e^2)q$, where $q=n_i/n_c$ is the ratio per rung. Therefore a necessary condition is
$$
 q\ \ge\ \frac{\pi N\,10^4}{2(h/e^2)t_{\rm nm}}\,\mathcal A_{\rm required}
 \ \simeq\ 0.588904\,\mathcal A_{\rm required}. \tag{6}
$$
The factor $10^4/t_{\rm nm}$ converts mΩ cm to ohms per square. The numerical factor changes as $N/t_{\rm nm}$ at fixed reported resistivity. If a nominal thickness was used to convert a sheet resistance, use that same thickness to undo the conversion. A reduced conducting volume can also change $N$. The large inferred ratios are a warning about applying a dilute-impurity transport law.

### Sharp equal-time spin constraint

Let $\delta$ be holes per $d_{z^2}$ site relative to one electron, without double occupation. Denote probabilities of empty, singly occupied, singlet and triplet sectors by $p_0,p_1,p_s,p_t$. Define $W_+=\langle(\mathbf S_1+\mathbf S_2)^2\rangle$ for those orbitals in units of $\hbar^2$. Then
$$
 2p_0+p_1=2\delta,\qquad W_+=\tfrac34p_1+2p_t.
$$
For $0\le\delta\le1$ and $0\le W_+\le 2(1-\delta)$ the **exact** allowed interval is
$$
 0\le p_1\le P_{\max}=
 \min\{2\delta,\ 2(1-\delta),\ 4W_+/3,\ 8(1-\delta)-4W_+\}. \tag{7}
$$
To prove necessity and sufficiency choose $p_1$ and substitute
$$
 p_0=\delta-p_1/2,\quad p_t=W_+/2-3p_1/8,\quad
 p_s=1-\delta-W_+/2-p_1/8 .
$$
These are nonnegative exactly under (7) with normalization. Any such weights define a diagonal ensemble, distributed equally over spin degeneracies if desired. The result also holds for coherent states by taking sector probabilities because both observables are diagonal in the sector decomposition.

Consequently the singly occupied mechanism requires $q_{\min}n_c\le P_{\max}$. In particular $W_+\ge3q_{\min}n_c/4$. Conversely, **even perfect measurements of $\delta$ and $W_+$ allow $p_1=0$** in this local problem. An independent pair-charge correlator, for example $\langle n_1 n_2\rangle$ which gives $p_1=2(1-\delta)-2\langle n_1 n_2\rangle$, could close that gap. A calibrated orbital-resolved, momentum- and energy-integrated even spin structure factor including elastic weight is needed for $W_+$. The weight of a dispersive peak at selected momenta is insufficient.

### A conditional exclusion in the annealing series

For a more restrictive test, take an ionic two-orbital count with filled lower $t_{2g}$ shells, trivalent La/Pr, divalent Sr and oxide ions. Let oxygen deficiency $v\ge0$ be per formula unit. Relative to the parent three $e_g$ electrons per rung, the total is $3-x_{\rm Sr}+2v$. If all electrons remaining after assigning $2(1-\delta)$ to the projected orbital carry current in the single band, then
$$
 n_c=1-x_{\rm Sr}+2v+2\delta.
$$
Even without spin spectroscopy the largest possible orphan-to-carrier ratio is
$$
 q\le\frac{\min(2\delta,2-2\delta)}{1-x_{\rm Sr}+2v+2\delta}
 \le\frac{1}{2-x_{\rm Sr}} . \tag{8}
$$
The first ratio increases up to $\delta=1/2$ and decreases thereafter for $x_{\rm Sr}<1$. When feasible, $\delta\ge q_{\min}(1-x_{\rm Sr})/[2(1-q_{\min})]$. This count can fail in a charge-transfer metal with ligand holes, oxygen excess, multiple mobilities, incoherent carriers or a current-carrying fraction below unity. It uses neither a fitted Hall number nor an assigned partition of Sr holes between orbitals.

| Trace | $q_{\min}$ from (1) | $q_{\min}$ from (3) | ceiling (8), approx. | necessary $\delta$ using both, fixed population |
|---|---:|---:|---:|---:|
| P11 | .0717 | .1867 | .5195 | $> .106$ |
| P13 | .1321 | .2705 | .5195 | $> .171$ |
| S38 | .0511 | .0494 | .6173 | $> .0166$ |
| O06 | .4123 | .5724 | .5587 | infeasible under (3) |
| O10 | 1.0605 | 1.2467 | .5587 | infeasible already under (1) |

The P rows use $x_{\rm Sr}=0.075$ averaged over equal thicknesses. This is a scenario to test with independent carrier and orbital data. The bounds apply to each whole trace. Subtracting two lower bounds would not bound a change with pressure. In S38 the data allow a much smaller required moment inventory. A common microscopic cause would have to accommodate both constraints.

The O10 conflict uses only the pair and a monotone metallic background. It persists for any independent absolute errors below
$$
 \epsilon_*=\tfrac12[(r_x-r_y)-M q_{\max}/0.5889\ldots]\simeq0.06357
$$
using the exact conversion (6). This is much larger than the 0.010 stress radius. For O06 the corresponding **chord** threshold $[\mathcal D r-\kappa L q_{\max}/(0.5889\ldots)]/2$ is only about 0.00690. The O06 exclusion is fragile. The O10 pair demands roughly 1.90 times the maximum allowed ratio at the stated radius. The discrepancy could also be removed by a smaller mobile carrier count, reduced active layer count, more scattering channels, nonmagnetic contributions or departure from this Kondo interpolation. In particular a broken bond exposing two spins without changing the projected occupancy need not obey the one-orphan rule. The oxygen test does not exclude an intrinsic mechanism in P or S38.


## 7. Constructive ambiguity of the line shapes

I used the same metallic background family $B=a+b(T/T_h)^p$, $a,b>0,\ 1\le p\le2$, with $T_h$ the **actual** largest fitted temperature in a trace. Consider three positive profiles with $u,s>0$.

| Label | Predicted resistivity | Interpretation |
|---|---|---|
| H | $B+u H_{a_0}(\log(T/s))$ | persistent independent moments, amplitude $u$, scale $s$ |
| W | $\left[B^{-1}-(u/2)\log((T_h^2+s^2)/(T^2+s^2))\right]^{-1}$ | saturating logarithmic correction to conductance, $C=Ku$ |
| I | $B[1+u/(1+(T/s)^\nu)]$, $\nu>0$ | reduced Drude weight upon cooling at fixed background relaxation rate |

I is a proxy for a partial loss of carriers, for example near an instability. It specifies neither an ordering wave vector nor a microscopic density wave. H and W each have five parameters. I has six. Coefficients vary by trace and the models share no fitted parameter across pressure and substitution. Thus the test concerns the ability of each **family** to reproduce the observations. It makes no common-parameter prediction for $T_c$.

I searched the anchor nodes by a derivative-free simplex method with several starting scales and increasing powers 2, 8, 32 of absolute relative residuals in the norm. Only explicit sufficient witnesses are used below. The exact decimal tuples $(a,b,u,s,p[,\,\nu])$ are in the verifier's PARAMS table. For example the P13 H tuple is $(0.1716168,0.2872364,0.9157276,103.5468095,1.0759794)$. The W tuple is $(0.6075339,0.1869587,0.2856644,35.3490591,1.7855876)$. The verifier bounds the W denominator away from zero throughout each stated window by checking the product of the two separate maxima of $B$ and the deficit.

Each entry gives upper bounds on $10^6\max|\widehat r/r-1|$ in parts per million, first on anchors and then on intervening points omitted from the fit objective.

| Trace | nodes used + intervening | H | W | I | fitted W coefficient $C$, approx. |
|---|---:|---:|---:|---:|---:|
| P11 | 16 + 15 | 136 / 255 | 132 / 247 | 136 / 256 | 13.19 |
| P13 | 16 + 15 | 134 / 347 | 132 / 345 | 134 / 348 | 14.36 |
| S38 | 24 + 23 | 3516 / 5816 | 3611 / 5750 | 3441 / 5477 | 20.47 |
| O06 | 16 + 15 | 1900 / 1898 | 680 / 1877 | 816 / 2670 | 23.13 |
| O10 | 16 + 15 | 2161 / 2571 | 430 / 1149 | 811 / 1869 | 18.71 |

Thus even a maximum relative tolerance of 0.035% for the pressure nodes and 0.59% for S38 admits all three models on the respective traces. These are deterministic comparisons on the selected nodes. The intervening points check interpolation on the same run. They are correlated and do not serve as an independent sample. There is no claim of optimality, statistical equivalence, or fit to every raw point. Weak-correction theory need not be quantitative at the fitted W coefficients. The O10 H fit is especially instructive. Its curve is accurate to 0.26% on these nodes but even the **minimum** required amplitude in its entire positive-mixture family exceeds the available singly occupied rung count under §6.

There is also an exact source ambiguity. Given any fixed-weight H measure, a split into two positive measures with the same sum, labeled intrinsic and defect-created, leaves every edge resistance and hence the whole curve identical. Even noiseless zero-field transport cannot recover those labels in the overlap of the two allowed populations. Independently measured spectral, density or defect constraints can restrict such splits.

## 8. Consequences for the physical question

The upturn under pressure and the Sr upturn **can** both be reproduced by moment scattering at the level of the line shape. The inferred amplitudes place a nontrivial demand on that mechanism. Thermally exposing only well-gapped singlets is insufficient for the colder Sr data, and the pressure amplitudes make a very dilute single-channel interpretation difficult. The strongest numerical exclusion above concerns the oxygen control. Neither the sign of the pressure slope nor its coincidence with a falling transition temperature identifies which process supplies the weight.

Three measurements would directly challenge the remaining interpretations.

1. **Count the available moments on the same films.** Measure orbital occupancy and a calibrated bilayer-even equal-time spin weight, with a low-energy measurement or upper bound for weight below the energy resolution. Independently constrain the mobile density and effective conducting thickness. Failure of $q_{\min}n_c\le P_{\max}$ falsifies the singly occupied explanation under the scattering assumptions. Resolve the charge-pair probability if the inequality passes. For a candidate thermal population, test (2) using its actual temperature-dependent weight ratio. The observed damping of the Sr spin excitations alone supplies none of these absolute calibrations.
2. **Constrain the competing conductance term.** Measure orientation-dependent magnetoconductance through the same normal window, separating orbital field dependence from Zeeman and superconducting contributions. Constrain channel count, cutoff and absolute deficit with thickness and field series. Insert independent upper limits on $C,\eta$ into (5). If $C\le6$ and $\eta\le0.2$, for example, P13 still requires at least 0.0576 mΩ cm in the H sector or a breakdown of the assumed background. A negative magnetoresistance by itself would not locate a moment on an intrinsic rung.
3. **Separate changes in carrier weight from changes in relaxation.** Track intraband optical weight and linewidth across the minimum, and test for an ordering signature with diffraction. Compare load and unload at fixed oxygen content, measure defect density, and repeat Sr tuning at matched oxygen and strain. A systematic carrier-weight loss tests I. Reversible pressure dependence alone would still admit pressure-tuned scattering from pre-existing defects.

Deciding the origin requires linking these quantities to the same samples. In particular no theorem above equates an orbital self-energy to the dc resistivity or establishes a common cause of the upturn and the decrease of $T_c$.

## 9. Reproduction and scope of verification

### Data provenance

The offline script contains 177 observations. It uses 171 in the profile tests and six in the lower-pressure comparison. The public data are represented by selected numerical values, with no image reconstruction. Source links in §2 identify the deposits and the associated experiments.

* P comes from [Figshare file 61266079](https://ndownloader.figshare.com/files/61266079), archive SHA-256 `a8c2dd610ee6514b9939d095fa7e0abfd649333c1b8c78336b8967f093d52445`. Use Fig3.xlsx sheet Fig3a, columns I/J, K/L, M/N, O/P at 7, 9, 11, 13 GPa. The onset values are from Fig4.xlsx, H/I. Keep the original temperatures. Select the nearest reported point to each 10 K target from 70 through 220 for P11 and P13. Use only 70, 120, 220 for P07 and P09.
* O comes from [Zenodo Fig1.xlsx](https://zenodo.org/api/records/17976515/files/Fig1.xlsx/content), SHA-256 `23883902a839471530eb9c6ce0cb75953b460127fbe4417d6e11ecdfba089b0b`. Use sheet Fig1a, P/Q and AB/AC, nearest 10 K targets from 40 through 190. In both spreadsheets the first field in RAW is the one-based ordinal of a numeric pair after the two headers in that column pair, in source order. Temperatures and resistivities were rounded to at most six and eight decimal places respectively to remove binary spreadsheet tails.
* S38 comes from [arXiv 2603.01120v2, p. 2](https://arxiv.org/pdf/2603.01120v2), PDF SHA-256 `b79615b569296ecd200ee7fc6a04fcb3e0da1b8629c14f154202bb2b4c5cbb71`. In the retrieved PDF, inflate form object 408. Within the panel with lower left near $(340,50)$ use the blue stroke with RGB $(0,0.518,0.82)$ translated to $(560.3339,141.1026)$. Count the initial move as vertex zero followed by the line endpoints, 3,257 vertices in all. The raw fields are vertex number and the two local offsets $X,Y$. The 0 and 200 K ticks and 0 and 0.5 mΩ cm ticks give
$$
 T=200(560.3339+X-340.0043)/221.0641,\quad
 r=(141.1026+Y-50.3269)/(2\cdot163.9696).
$$
Use the nearest temperature vertices to 1.7, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 18, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100. These are points on a rendered path, potentially resampled or smoothed by the plotting software. They have less evidential weight than raw measurements.

For each fitted curve also take the point nearest the arithmetic mean of each successive pair of **actual anchor temperatures**, breaking any tie by first occurrence in the source. For the exact midpoint tie of S38 vertices 3247 and 3248 this selects 3247. The alternate rows in RAW are those intervening observations. The complete sources, sample labels, digitization, selection from the full arrays and experimental uncertainties require independent inspection. The hashes identify the retrieved files. The verifier does not fetch or authenticate them.

### Arithmetic and external inputs

Run the command in README.md. All input decimals enter as rational numbers. The closed intervals use integer square roots, rational operations and outward rounding to multiples of $10^{-20}$ when compacted. The verifier encloses $\pi$ by the Machin identity and alternating arctangent bounds. For $\log x$ reduce by factors of two to $1\le x\le2$. With $t=(x-1)/(x+1)$ sum $2t^{2j+1}/(2j+1)$ through $j=20$ and bound the tail by $2t^{43}/[43(1-t^2)]$. For the exponential, reduce by halving to $[0,1/2]$, include terms through order 20, and bound the tail by twice the next term. Square back and invert for negative inputs. Outward rounding is used in the verification even though exploratory optimization used ordinary floating point.

The finite checks cover the curvature constant, data transforms, adverse corners, profile errors, layer conversions and examples of both feasible spin endpoints. The analytic inequalities and the hypotheses about the physical system are given above. The spin grid is a consistency check on the formulas, with the continuum result following by substitution. The only physical constants used in conversion are the SI values of $h$ and $e$. The variational argument and spin counting were derived here. The scattering envelope, partial-wave limit, projected local space, band counting and equilibrium populations are external physical inputs or modeling choices. The nine negative controls intentionally violate the curvature, profile, activation, vertex, inventory or sector checks. A passed replay certifies arithmetic conditional on those inputs.

