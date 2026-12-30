# Be vacancies in UBe₁₃ — how far must a 5f response extend, and what charge can break pairs?

**Partial Result · Physics Commons PC-8540 (PC-008540)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Can a redistribution of U 5f electrons confined to the two cages sharing a missing Be account for the temperature shift? Three different observables give three different answers. For the paper's estimated vacancy ceiling, a purely local change of independent ground-multiplet moments cannot account for the plotted high-temperature susceptibility difference. A common moment and a relative constant susceptibility reproduce the two highlighted curves to the same graphical tolerance as different moments. For a positive additive pairing interaction, even erasing **all** attraction in those cages or on their incident nearest-neighbor U bonds falls short of the full 0.88 to 0.65 K shift for logarithmic prefactors up to 100 K. This bound allows an inhomogeneous gap.

A change of the local electronic Hamiltonian can nevertheless produce the full shift by scattering. I derive a channel bound and a charge-resolved solution for a cubic ensemble of two-center scatterers in a constant-magnitude odd-parity state. At one specified dose and density of states, a change in hopping with zero change in either mean local count and a common level shift changing each count by about 0.721 both work. Intermediate displaced charges near one electron per defect are excluded within the same two-channel model. The two mechanisms leave different signals in the parity-resolved spectrum. These are conditional tests and existence results. The actual vacancy population, scattering matrix, pairing kernel and local 5f density matrix remain undetermined.

## 1. Which experiment is being explained?

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008540/) refers to [Phys. Rev. B **114**, 204504 (2026)](https://doi.org/10.1103/85bz-sslm), especially [Fig. 3 and the discussion](https://publikationen.bibliothek.kit.edu/1000198429/194101311). For reproducible coordinates below I use the [preprint PDF](https://arxiv.org/pdf/2609.19678), version dated September 2026, pp. 4 and 11, including the supplement. The alloy feed ratios are not compositions of isolated grains. Write $x$ for missing Be per U in the superconducting phase. I interpret the estimate of below 0.1% of Be as the **conditional ceiling** $x\le x_m=13/1000$. It is neither a refinement with confidence limits nor a measured difference between two compositions. I use zero defects in the reference as a favorable benchmark. If the estimate applies only to the 12 cage sites per formula unit the ceiling becomes 0.012. If only the much weaker observation of fewer than one missing neighbor on average is retained, the small numerical ceilings used here do not follow.

### 1.1 Two comparisons that should be kept separate

Fig. 3(d) has eight calorimetric points and four transport points. The paper's 0.65–0.88 K span combines extremes. The red and green points keyed to the TEM panels are **inside a different comparison**. Rounded readings from the vector paths give

| High and low samples | $T_h$ (K) | $T_l$ (K) | $D=\log(T_h/T_l)$ | scalar rate needed (K), §4 |
|---|---:|---:|---:|---:|
| full span quoted in text | 0.88 | 0.65 | 0.302950 | 0.279556 |
| green and red, calorimetry | 0.87 | 0.73 | 0.175449 | 0.173505 |
| green and red, transport | 0.88 | 0.76 | 0.146603 | 0.149377 |
| conservative bulk extreme stress test | 0.859 | 0.661 | 0.262015 | 0.242163 |

The final row moves the highest and lowest **bulk** readings inward past their plotted whiskers. These are sensitivity tests, with no probability assigned. There is no quantitative TEM determination of the dose for the 0.65 K point. Applying $x_m$ across the series is an extrapolation. I make no assignment of a susceptibility trace by color to that extreme.

### 1.2 Geometry

The [structural refinement](https://doi.org/10.1038/s41598-018-28991-w) and [neutron data, Table I](https://www.osti.gov/servlets/purl/5913162) give U at 8a, central Be at 8b and cage Be at 96i. In units of the conventional cubic cell the U sites are triples of odd quarters. A representative cage ligand at $(0,0.1763,0.1150)$ is closest to $(\pm1/4,1/4,1/4)$, separated from one another by $a/2$. Squared distances below $0.1a^2$ select exactly those two U atoms, and none for the origin Be. All 96 cage positions are equivalent, consistent with $8\times24=96\times2$. Each missing cage ligand therefore marks one nearest-neighbor U edge. Each U has six such edges. The union incident on its two endpoints has $6+6-1=11$ edges, out of three edges per U.

For $N$ uranium sites, the fraction of marked sites and the fraction of incident edges satisfy

$$
p_s\le 2x,\qquad p_b\le 11x/3. \tag{1}
$$

This is counting with possible overcount, including multiple vacancies on one edge or clustering. No independent-site probability is used. At $x_m$ the bounds are 0.026 and $143/3000$. A central Be defect whose response extends beyond this first U–Be shell needs a separate support count.

## 2. Reanalyzing the magnetic evidence

The source fits the region 200–300 K and notes the small fitted moment and small absolute Weiss temperature of the high-$T_c$ sample. Its supplement describes secondary-phase subtraction and discusses a feature near 160 K. I test what the high-temperature part alone can establish.

### 2.1 A quantitative ambiguity on the actual plotted curves

Let $Y=10^6\chi$ with susceptibility in emu/mol U of the host. Use the solid red and bright green paths in Fig. S2(a), not the dashed paths or the absolute signal of panel (b). Write $r(T)$ and $g(T)$ for their piecewise linear interpolants. Over the **entire** 200–300 K window,

$$
644.850 < \min(r-g)<644.851,\quad
690.103 < \max(r-g)<690.104,\quad
672.133 < (r-g)(300)<672.134 .
$$

For approximating their difference by a constant the optimal uniform error is half its range, 22.626–22.627 in $Y$ units. The difference is nearly flat even though each susceptibility falls by over 1,200 units. Two different parameterizations can describe the plotted paths. Use the usual rounded cgs fit convention

$$
Y_{\rm fit}(T)=A+125000\,m^2/(T-\Theta).
$$

| Curve and fit | $m$ in Bohr magnetons | $\Theta$ in K | $A$ | rigorous enclosure of $Y-Y_{\rm fit}$ on the graph |
|---|---:|---:|---:|---:|
| green for both descriptions | 3.600 | −105 | 0 | [−4.38, 18.10] |
| red, different moment | 4.155 | −162 | 0 | [−14.67, 18.31] |
| red, **same moment and Weiss temperature** | 3.600 | −105 | 673 | [−19.28, 18.66] |

Thus to uniform tolerance 20 per curve, even the **significance of a moment change** depends on independently bounding the sample-dependent background. Here 20 is under 0.51% of either trace in this window. It is an approximation tolerance on the published line, not an instrumental error or an assertion that the background has this physical origin. Higher precision or independent background calibration could discriminate. As a check, ordinary unweighted least squares of $1/Y$ against $T$ using just the in-window vertices, with $A=0$, gives $(m,\Theta)$ approximately $(4.1575,-162.42)$ and $(3.6104,-106.64)$. They track S2(c). The offset is a nuisance parameter that could also absorb an intrinsic nearly temperature-independent band contribution. The source has already attempted chemical background subtraction.

**Certificate.** Extrema of the difference occur at the merged knots or window endpoints. For the fit error on a segment of width $h$, subtract the chord of $f=125000m^2/(T-\Theta)$ first. The remaining correction is nonnegative and at most $h^2\max f''/8$ by linear interpolation error. This bounds the continuum, including unequal temperature grids. Appendix A specifies the extraction.

### 2.2 A bound that avoids interpreting the fitted slope

If a fitted moment really counted a mixture of independent ionic $5f^2$ and $5f^3$ ground multiplets, their squared moments would be $64/5$ and $144/11$. In LS coupling the respective $(L,S,J)$ are $(5,1,4)$ and $(6,3/2,9/2)$, obtained by filling the highest different $m_l$ with aligned spins and using $J=L-S$. Insert these into

$$
g_J=1+\frac{J(J+1)+S(S+1)-L(L+1)}{2J(J+1)},\qquad m^2=g_J^2J(J+1).
$$

Changing every directly affected U fully from one to the other changes the average $m^2$ by at most $0.026(144/11-64/5)<0.00757$. Even moving the S2(c) whiskers outward to 4.10 and 3.66 gives a difference of 3.4144, larger than the **whole** ionic span. This rules out the literal mixture interpretation. A finite-window effective moment need not be an ionic moment.

A stronger probe of locality uses the susceptibility itself. Suppose independent changed U ions contribute additively, with arbitrary crystal field and thermal mixture within these two multiplets, and dipole operator block diagonal $g_J\mathbf J$. Take the powder average or the cubic trace. For a single ion with thermal probabilities $p_i$, the static susceptibility to a linear Zeeman field along a given direction, in units with the moment factor removed, is

$$
\beta\sum_{ij}\left(\int_0^1 p_i^s p_j^{1-s}\,ds\right)|M_{ij}|^2
-\beta\langle M\rangle^2\ \le\ \beta\langle M^2\rangle .
$$

Indeed differentiating the Gibbs exponential gives the integral and weighted arithmetic–geometric mean bounds the integral by $(p_i+p_j)/2$. Positivity follows by separating the diagonal variance. Averaging the three squared components bounds the response by the larger Casimir divided by three. Using $10^6 N_A\mu_B^2/(3 k_B)<125100$ in cgs, each changed site can add at most $125100(144/11)/T$ in $Y$, even allowing the original site to have **zero** response.

Consequently a change confined to the two U neighbors can supply at most 141.932 units at 300 K. A contribution exceeding **530.20** units must then come from outside that model. With no other contribution, the minimum number of independent changed U sites per vacancy exceeds **9.47**, since

$$
n_{\rm mag}\ \ge\ \frac{300\,(r-g)(300)}{x_m\,125100(144/11)}. \tag{2}
$$

This bound uses a clean green reference and the red path as the deficient sample. More generally replace $(r-g)(300)$ by its positive excess over an allowed background and digitization error. Even arbitrary correlations **within** disjoint two-ion clusters can at most double the two-site ceiling, by $(M_1+M_2)^2\le 2(M_1^2+M_2^2)$ componentwise. Intercluster correlations, screening by a bath, other multiplets, interconfiguration matrix elements, conduction electrons and normalization errors can evade this test. Equation (2) does not identify which escape occurs. It also does not equate a 300 K response to a pairing interaction at 1 K.

## 3. What if the 5f change only weakens local attraction?

### 3.1 A variational bound without a spatially uniform dirty gap

Use a positive static attractive operator $V_0=\sum_j V_j$ on a space of pair fields, with $V_j\ge0$ assigned to equivalent U centers (or equivalent U bonds). This includes separable local form factors of either parity. An odd-parity form factor centered at U may extend over several sites. The location labels the source of attraction, not necessarily the separation of paired electrons. Suppose the normal pair susceptibility $\Pi(T)\ge0$ stays fixed as the attraction is changed. The instability criterion is that the largest eigenvalue of $\Pi^{1/2}V\Pi^{1/2}$ reaches one. Work in a finite periodic system, with a continuous dependence on temperature and a stable normal state at sufficiently high $T$.

At $T_l$ assume a normalized clean trial vector $u$ for which the clean Rayleigh quotient is $1+D/L$, $L=\log(B/T_h)>0$. This holds for a clean logarithmic mode with prefactor $B$ in K and coupling $1/L$. More generally use the actual clean quotient in the argument. Assume the marked set $S$ can destroy its own attraction completely but $V_{\rm def}\ge \sum_{j\notin S}V_j$. Define

$$
p=\frac{\sum_{j\in S}\langle u,\Pi^{1/2}V_j\Pi^{1/2} u\rangle}{1+D/L}.
$$

For a spatially uniform, symmetry-equivalent mode this is the marked fraction. For degenerate modes one may take a normalized clean projector (a trace average in the trial space), since the largest eigenvalue dominates the average. This restores equivalence when the clean multiplet is closed under the symmetry. In a model with inequivalent weights use the weighted $p$.

**Support theorem.** If the instability is suppressed to $T_l$ or below with no higher instability, then

$$
1\ \ge\ (1-p)(1+D/L),\qquad
p\ \ge\ \frac{D}{L+D},\qquad
D\ \le\ \frac{Lp}{1-p}. \tag{3}
$$

Indeed the protected terms alone give the first right-hand side by the variational principle. If this exceeds one then continuity forces an earlier crossing. Nothing requires the actual eigenfunction to remain uniform. The bound is sharp as a support-only statement, by taking a single separable uniform mode with identical scalar contributions per center, deleting the marked fraction and retaining the same logarithmic susceptibility. Mixtures of site and bond attraction satisfy the convex combination of their support bounds when the two pools separately have equivalent clean weights.

For the full span the resulting limits at $x_m$ are

| $B$ (K) | min. lost weight | min. fully lost U equivalents per vacancy | max. $D$ from two cages | max. $D$ from 11 bonds |
|---:|---:|---:|---:|---:|
| 20 | 0.088413 | 6.801 | 0.083381 | 0.156342 |
| 100 | 0.060157 | 4.627 | 0.126343 | 0.236899 |

The observation needs $D=0.302950$. The critical prefactor $B=T_h\exp[D(1-p)/p]$ lies between 74,691 and 74,692 K for two cages, between 374 and 375 K for 11 bonds. The conclusion for $B\le100$ K survives the bulk extreme stress test. These are ranges of a **model parameter**. No measured boson cutoff is asserted. They also apply to a nonlogarithmic clean theory with quotient at least $1+D/L$ at $T_l$.

The smaller matched comparisons are less restrictive. For their central values at $B=20$ K erasing all incident bonds falls short for calorimetry but can cover transport in the separable model. At $B=100$ K the site exclusion survives moving the matched bulk points to 0.859 and 0.741 K, but fails for the inward transport test 0.869 and 0.771 K. The failure of an exclusion means the comparison alone is insufficient.

**One more U shell changes the answer.** To exhibit a pure attraction mechanism, center one vacancy on a U edge per $5^3$ U repeat, with no other marked edges. The two endpoints together with their nearest U neighbors contain exactly 12 distinct sites. The cubic U graph has no triangles, so the two closed seven-site neighborhoods intersect only in the two endpoints. These sets do not touch their translates for period five. Use the separable uniform model attaining (3), with fixed normal propagator and $B=20$ K. Reduce the positive contribution of each of these 12 sites by the fraction

$$
l=\frac{125}{12}\frac{\log(0.88/0.65)}{\log(20/0.65)}=0.920972\ \text{(rounded)} .
$$

This produces the full shift with $x=0.008$ and zero pair breaking. A period ten in the U lattice can equally be used with eight nonoverlapping copies to respect the conventional cell. One can realize the scalar loss by assigning each affected U two configurations, one with zero pairing contribution, and transferring fraction $l$ of the original active population into that configuration, in a model where only the configuration-averaged interaction changes. This is a strong required change, not a microscopic prediction. It establishes that the geometric obstruction really distinguishes the first shell from a slightly longer-ranged response. At this same $x$ and $\gamma_*=1.1$, even the general two-channel purely elastic bound of §4 fails to reach the full span.

A transferable extension replaces full erasure at $j$ by a fractional loss $0\le l_j\le1$. For example a local calculation might bound $l_j\le\min(1,\kappa|\Delta n_{f,j}|)$. With equal site weights one needs $\sum_j l_j/(Nx)\ge D/[x(L+D)]$ in the absence of scattering. A local calculation giving a large occupation change at just two sites cannot circumvent (3) by making $\kappa$ arbitrarily large. Pair repulsion, a change of the propagator, a collective change of the pairing spectrum or cutoff, or loss of global phase stiffness requires a different analysis.

## 4. A joint constraint from the elastic collision operator

### 4.1 Assumptions and normalization

Use the homogeneous, dilute, independent-impurity, linearized quasiclassical model at zero field. Energies are in kelvin. Let $d\mu$ be the normalized single-spin Fermi-surface DOS measure (possibly several sheets), $\nu$ the corresponding DOS per U per kelvin, and $\phi(k)$ a normalized gap form factor. It may be a vector in a fixed pseudospin frame. Scattering here is scalar in that frame and the gap has one separable pairing strength. Use reciprocal scattering probabilities, a time-reversal-preserving disorder ensemble, an energy-independent on-shell amplitude and a fixed band and prefactor. In particular these assumptions do not implement general spin-orbit impurity vertices, an inelastic Kondo lattice, strong-coupling self-consistency or a spatial percolation transition.

Let $S$ be the one-defect unitary scattering operator, $A=(S-I)/(2i)$, with finite rank $r$ per spin for $A$. Thus its nonzero eigenamplitudes are $a_j=e^{i\delta_j}\sin\delta_j$. Put $P(k,k')=\mathbb E|A(k,k')|^2=P(k',k)$ and

$$
(C f)(k)=u_0\int P(k,k')[f(k)-f(k')]\,d\mu(k'),\qquad
u_0=\frac{x}{\pi\nu}=\frac{Kx}{\gamma_*},\quad K=\frac{2\pi R}{3}. \tag{4}
$$

The last equality uses $\gamma_*=(2\pi^2/3)R\nu$ in J mol$^{-1}$ K$^{-2}$ for the participating states. With on-shell $T$-matrix modulus $|A|/(\pi\nu)$, the golden-rule elastic rate is $2\pi x\nu |T|^2$ in energy units. The half-rate in the Cooper equation gives (4), with the gain term implementing the impurity vertex. Isotropic point scattering gives $C=u_0\sin^2\delta$ on every zero-mean gap and zero on constants. This is a convention check.

I use $\gamma_*=1.1$ as a benchmark from [early calorimetry](https://escholarship.org/uc/item/18w6w653). This identification is a major uncertainty. In the **current** Fig. 3(c) two green symbols near $T^2=0.83,0.88$ K² have $C_p/T$ near 0.81. A finite-temperature heat capacity with a temperature-dependent normal state cannot fix the DOS in (4). See also the [non-Fermi-liquid study](https://arxiv.org/abs/cond-mat/0307420) and a [multi-sheet band calculation](https://doi.org/10.1016/S0921-4526(01)01073-0). I explicitly give the crossover in $\gamma_*$. The quoted precision throughout is precision on conditional calculations.

### 4.2 Deriving the response function

In the clean problem $1/\lambda_h=L$. In the homogeneous mixed model let the effective attraction be $\lambda_l=(1-\ell)\lambda_h$ with $0\le\ell\le p$. This identification of a lost scalar weight is an extra model assumption for the combined calculation. The same inequality below suffices if a protected trial quotient at $T_l$ is at least $(1-p)(L+D-F)/L$. The general pure-pairing result of §3 does not require homogenization.

For positive Matsubara frequencies $\omega_n=2\pi T(n+1/2)$ take $(\omega_n+C)f_n=\phi$ per unit gap. Subtract the clean susceptibility from the dirty sum using the logarithmic renormalization. Since $C\ge0$ by its difference form, spectral resolution gives

$$
\begin{aligned}
H_T(g)&=\sum_{n\ge0}\frac{a}{(n+1/2)(n+1/2+a)},\qquad a=\frac{g}{2\pi T},\\
F_T&=\langle\phi,H_T(C)\phi\rangle
=2\pi T\sum_{n\ge0}\left[\frac1{\omega_n}
-\langle\phi,(\omega_n+C)^{-1}\phi\rangle\right],\\
D&=\frac{L\ell}{1-\ell}+F_{T_l}. \tag{5}
\end{aligned}
$$

Here the infinite subtracted sum defines the usual logarithmic approximation. It is not an exact sharp finite cutoff. $H$ is the digamma difference of the standard pair-breaking equation. The series proves strict increase and strict concavity in $g$. A root is a genuine onset in this model. With $a>0$, the derivative of $H$ with respect to $\log(1/T)$ is $a\sum_{n\ge0}(n+1/2+a)^{-2}<1$, since the midpoint sum of the strictly convex function $(t+a)^{-2}$ is below its integral on $[0,\infty)$. At $a=0$ the derivative is zero. Hence the clean logarithm minus $F_T$ increases on cooling. Existence and uniqueness of the positive inverse of $H_T$ follow also from divergence as $g\to\infty$ by comparison to a growing partial harmonic sum.

### 4.3 A channel bound valid for anisotropic scattering

For a constant-norm gap $|\phi(k)|=1$ almost everywhere,

$$
F_T\le H_T(\bar g),\quad
\bar g=\langle\phi,C\phi\rangle
=\frac{u_0}{2}\mathbb E\sum_\alpha
\|[A,M_{\phi_\alpha}]\|_{\rm HS}^2
\le u_0\,\mathbb E r. \tag{6}
$$

Here $M$ denotes multiplication and HS the Hilbert–Schmidt norm. Jensen's inequality gives the first step. Expansion of the commutator kernel gives the difference form. For the last step complete a basis of eigenvectors of $S$ with phases zero on the inactive space. Then

$$
\bar g/u_0=\tfrac12\,\mathbb E\sum_{ij}
\sin^2(\delta_i-\delta_j)\,W_{ij},\qquad
W_{ij}=\sum_\alpha|\langle i|M_{\phi_\alpha}|j\rangle|^2.
$$

Each row and column of $W$ sums to one by completeness. A nonzero summand has an active row or an active column. Their total weight is at most $2r$. This proves the bound including interference of **oppositely signed** phase shifts, for which simply discarding the vertex may fail. For nonconstant gaps the same proof gives $u_0 r\|\phi\|_\infty^2$ with unit mean square. Symmetric transition probabilities are essential for the difference form. One missing atom need not mean one active channel.

For two active channels and zero or nonzero diagonal gap matrix elements, put $s_i=\sin^2\delta_i$, $s=s_1+s_2$, $b=\operatorname{Re}(a_1 a_2^*)$, and $w=(W_{12}+W_{21})/2$. The identity above gives

$$
\bar g/u_0=s-s_1W_{11}-s_2W_{22}-2bw .
$$

When $b<0$, $s-2b=\sin^2(\delta_1-\delta_2)\le1$. Thus $\bar g/u_0\le\max(s,1)$. For the principal phase convention $\delta_i\in[-\pi/2,\pi/2]$, set

$$
q=2(\delta_1+\delta_2)/\pi,\quad C_0=\cos(\pi q/2),\quad
d=\cos(\delta_1-\delta_2)\in[-C_0,1].
$$

Then $s=1-C_0d$, $b=d(d-C_0)/2$. For fixed common $|q|$ the necessary upper bound on $\bar g/u_0$ is $1+C_0^2$ if $C_0\ge0$, and $1-C_0$ otherwise, by maximizing $s$. Mixtures with unrelated charges require averaging the bounds per defect. Substituting an average $q$ into a nonlinear bound would be unjustified.

For the full span define $g_*=H_{0.65}^{-1}(D)=0.279556$ K. Pure elastic suppression requires

$$
x\,\mathbb E r\ge \gamma_*\,g_*/K,\qquad g_*/K\simeq0.01605373 .
$$

With $x\le0.013$, rank one fails if $\gamma_*>0.809781$. With $\gamma_*=0.8$ and $x$ sufficiently close to 0.013 it can succeed. For $\gamma_*=1.1$, rank one requires $x\ge0.0176591$ for the full span, but only 0.0109600 and 0.0094359 for the two matched comparisons. A zero-mean gap with isotropic scattering and adjustable phase attains every scalar rate between zero and $u_0$. Thus rank one really is possible for both smaller shifts at $x=0.012$. For this same $x$ and $\gamma_*=1.1$ the full span requires $\bar g/u_0\ge1.471592$. Even allowing arbitrary gap overlaps, two channels with principal $|q|$ strictly between 0.518095 and 1.312640 fail.

For combined local and elastic effects (5) gives the reusable test

$$
\bar g\ \ge\ H_{T_l}^{-1}\!\left(\left[D-\frac{Lp}{1-p}\right]_+\right). \tag{7}
$$

At $p=0.026$, the full span requires at least 0.196466 K for $B=20$ or 0.155575 K for $B=100$, up to rounding. For $B=20$, $\gamma_*=1.1$ and a single channel plus site loss, solving (7) with $p=2x$ gives a crossover $0.01257952<x_c<0.01257954$. Below this, even total site erasure plus resonant rank-one scattering fails. Above it the scalar separable model can fit by continuously reducing a loss. This narrow interval near the dose ceiling illustrates the value of measuring $x$.

## 5. A solvable vacancy acting through two U orbitals

This section tests an explicit possible mechanism. It uses the actual **incidence geometry**, with an idealized spherical bath and a tunable two-orbital Hamiltonian. There is no claim that the dimensionless Fermi radius, phase shifts or microscopic levels below have been measured in UBe₁₃.

### 5.1 From a missing bridge to a non-scalar collision spectrum

Let $\hat k$ be uniform on the sphere and $\phi(\hat k)=\hat k$ the unitary, fully gapped cubic $A_{1u}$ vector in a fixed pseudospin basis. Choose a nearest-neighbor U bond of length $R_b=a/2$ with axis $i=x,y,z$ uniformly distributed, and set $k_F R_b=\pi$. The two local plane-wave form factors $e^{\pm i\pi\hat k_i/2}$ are orthogonal since $\langle\cos(\pi\hat k_i)\rangle=0$. Their parity combinations, up to phases, are

$$
e_i=\sqrt2\cos(\pi\hat k_i/2),\qquad
o_i=\sqrt2\sin(\pi\hat k_i/2).
$$

Use $A_i=a_e|e_i\rangle\langle e_i|+a_o|o_i\rangle\langle o_i|$. An equal on-site energy change $v$ and bond hybridization change $t$ on the two U orbitals have eigenvalues $v+t,v-t$. The generic off-axis ligand need not have inversion symmetry about the bond midpoint. The exchange-symmetric perturbation here is a chosen submodel. The spherical bath is a continuum low-energy model with a bond form factor. It does not impose a literal spherical Bloch surface on the zone boundaries of the actual crystal.

Write $c_i=\cos(\pi\hat k_i)$ and $h_i=\sin(\pi\hat k_i)$. Since $e_i^2=1+c_i$, $o_i^2=1-c_i$ and $e_io_i=h_i$, the odd-sector operator acts componentwise as

$$
C/u_0=s I+\frac{s_e-s_o}{3}M_{\sum_i c_i}
-\frac{2b}{3}\sum_i |h_i\rangle\langle h_i| . \tag{8}
$$

To derive this, integrate $|A_i(\hat k,\hat k')|^2$ over the final state for the loss term. Orthogonality removes the mixed term there. In the gain term the two squared parity densities are even and annihilate odd functions, leaving only their cross term. Average over axes. Crucially, **unequal phase strengths leave a direction-dependent loss**. Randomizing the bond axis alone does not remove it.

In every case $W_{ee}=W_{oo}=0$ by parity and $W_{eo}=W_{oe}=1/\pi^2$, from $\langle\hat k_j h_i\rangle=\delta_{ij}/\pi$ using $\hat k_i$ uniform on $[-1,1]$. Thus with $c=2/\pi^2$,

$$
\bar g/u_0=s-cb=1-(1-c/2)C_0d-cd^2/2 . \tag{9}
$$

Call the ensemble **balanced** if the coefficient of $M_{\sum c_i}$ vanishes in the ensemble. This holds for $s_e=s_o$ for a single type, and for any two phases assigned to $(e,o)$ in both orders with equal probabilities, independently of the axis. The latter is a specific extra symmetry of the statistical model, not a general property of vacancies. It leaves $s,b,q$ unchanged. In this paragraph and the inversion below, the unordered phase pair is fixed. A continuous distribution of inequivalent pairs is outside that inversion.

The three $h_i$ are orthogonal with squared norm $1/2$. The projection of the normalized vector $\phi$ onto their span, componentwise, has squared norm $f=6/\pi^2$. Equation (8) therefore gives the **exact** logarithmic loss in the balanced model

$$
J(s,b)=(1-f)H_{T_l}(u_0 s)+fH_{T_l}\!\left(u_0(s-b/3)\right). \tag{10}
$$

In particular $J$ generally lies strictly below $H_{T_l}(u_0(s-cb))$. Replacing the spectrum by its mean gives a useful inequality but the wrong inverse problem.

### 5.2 Dose floor and the allowed charge intervals

Assume pure elastic suppression of the full span throughout this subsection. The two rate factors in (10) are

$$
s=1-C_0d,\qquad y=s-b/3=1-\tfrac56 C_0d-\tfrac16 d^2 .
$$

They are bounded respectively by 2 and $1+5|d|/6-d^2/6\le5/3$, attained together at double resonance. This proves an exact minimum $x$ in the balanced case by solving $J(2,1)=D$. With $\gamma_*=1.1$ the hierarchy is

| Two active channels per vacancy | Lower limit on $x$ |
|---|---:|
| any eigenfunctions, constant-norm gap, (6) | 0.00882955 |
| spherical two-center geometry, even with unbalanced strengths, (9) | 0.00982503 |
| balanced two-center ensemble, (10), attainable in the resonant limit | 0.00983307 |

The middle entry follows from $\bar g/u_0\le 2-c$ by (9) or by averaging the bounds on $s,y$. The gap between the last two entries quantifies what is lost in taking the mean. Thresholds scale linearly in $\gamma_*$ at fixed temperatures. The balanced floor corresponds to about 0.0756% of all Be sites. If a future occupancy refinement puts $x$ below this floor, merely increasing both phase shifts cannot rescue this model.

**Inversion theorem.** At $x=0.012,\ \gamma_*=1.1$, $u_0\simeq0.1899684$ K, for the balanced ensemble there exists a principal phase pair reproducing the shift at given $|q|$ **if and only if**

$$
|q|\in[0,q_0]\ \cup\ [q_1,2-q_0], \tag{11}
$$

where the endpoints, with closed phase intervals allowing resonant limits, are fixed by

$$
\begin{aligned}
J(1+C_0^2,C_0^2)&=D &&(0<q=q_0<1),\\
J(1-C_0,(1-C_0)/2)&=D &&(1<q=q_1<2).
\end{aligned}
$$

The verifier gives $0.4409439<q_0<0.4409444$ and $1.4411755<q_1<1.4411760$. For arbitrary imbalance with the **same** unordered pair the entire open interval $(0.441456,1.440067)$ is still excluded, as a necessary test.

**Proof.** By symmetry take $q\ge0$. Fixed sum of the two principal phases permits exactly $-C_0\le d\le1$. For $|C_0|\le0.4$, (6) and the two-channel estimate give $F\le H_{T_l}(1.4u_0)<D$. For $C_0>0.4$ both factors $s,y$ decrease in $d$ since $\partial_d y=-5C_0/6-d/3\le-C_0/2$. At $d=1$ both are below one. The maximum at $d=-C_0$ increases with $C_0^2$ and crosses at $q_0$. For $C_0<-0.4$ both increase in $d$ since $\partial_d y\ge5|C_0|/6-1/3>0$. Their maximum at $d=1$ first reaches the target at $q_1$. Their minimum at $d=-C_0$ passes it at $2-q_0$. Continuity fills in each allowed interval. At the rightmost boundary $d=-C_0$ one channel is at the end of its principal branch. If only finite level shifts are permitted, such saturation endpoints are understood by closure.

For the imbalance exclusion maximize the mean in (9) at the same endpoints by the same monotonicity, and put $r_*=g_*/u_0$. The two outer necessary tests are

$$
1+(1-c)C_0^2\ge r_*\quad(C_0>0.4),\qquad
(1-c/2)(1-C_0)\ge r_*\quad(C_0<-0.4).
$$

They give the stated open interval. This proof uses no replacement of an unbalanced operator by (10). At $|q|=1$ even the arbitrary-overlap two-channel bound gives at most $H_{T_l}(u_0)=0.212831$ to rounding. Adding the maximal two-cage loss at $x=0.012$, $B=20$ K still gives less than 0.290. A common displaced charge of one electron therefore fails even this mixed test.

### 5.3 What exactly would a 5f count tell us?

So far $q$ is a sum of **relative scattering phases**. A Friedel interpretation, where applicable, counts displaced charge including bath states and depends on branches and bound states. It need not equal a projector-defined uranium $5f$ occupation, the nominal valence of the missing ligand, or the total sample charge. A static charge-neutral crystal can redistribute charge into spectator states. A numeric $5f$ prediction requires an explicit bridge to the phases.

Here is one such bridge that makes both alternatives calculable. Use two identical spin-degenerate resonant levels with a flat, wide, diagonal hybridization of half-width $\Delta>0$, initially centered on the Fermi energy. They represent one active U-derived doublet per U, with other electrons spectators. Assume a scalar clean scattering phase common to both channels, divided out in defining the defect $S$. For level energy $E$ the spectral function per spin is $\Delta/[\pi((\omega-E)^2+\Delta^2)]$. Integration to zero at $T=0$ gives the change in occupation from half filling,

$$
\delta=-\arctan(E/\Delta),\qquad
n(E)-1=2\delta/\pi .
$$

The same relative phase follows from dividing $(E+i\Delta)/(E-i\Delta)$ by its value $-1$ at zero. Set $E_e=v+t$, $E_o=v-t$. The site diagonal of the density-matrix change is $q/2$ on **each** U, while its real intersite entry is $(\delta_e-\delta_o)/\pi$. These are occupations summed over spin. Use widths broad on the scale of the low-temperature pairing problem so the on-shell description is the specified low-energy approximation. It is not a finite-width self-consistent calculation of the material.

Two exact-fit constructions are now possible at the point of (11), with $\ell=0$ and **no statistical swapping required**.

| Hamiltonian change | phase pattern | equation for $z=\sin^2\delta$ | $z$ | magnitude of change on each U |
|---|---|---|---:|---:|
| hopping alone, $v=0$ | $\delta_e=-\delta_o$ | $J(2z,z(2z-1))=D$ | 0.780287 | 0 |
| common level shift, $t=0$ | $\delta_e=\delta_o$ | $J(2z,z)=D$ | 0.819423 | 0.720588 electrons |

Both rate factors increase strictly with $z$ (the opposite-phase second factor has derivative $(7-4z)/3$). Roots are unique. The required $|t|/\Delta$ and $|v|/\Delta$ are respectively about 1.88451 and 2.13021, from $\sqrt{z/(1-z)}$. Opposite phases redistribute parity occupation and change the intersite coherence while the two site occupations stay fixed. Common phases give a large nearly ionic change per affected site but still suppress $T_c$ through the **elastic vertex**, with fixed pairing attraction. They should not be counted again as loss of glue. Both cases are compatible with the same specified shift. Neither is an estimate of an actual uranium level energy.

The inversion has two experimentally distinct implications within this bridge.

* If a resolved local measurement or a constrained impurity calculation finds an intermediate $|\Delta n_f|$ per equivalent U, e.g. 0.5, and the active two levels exhaust the charge response, those phases cannot fit the full span at this dose and DOS, even allowing parity imbalance. A small site charge change alone does **not** exclude strong scattering.
* Without using $q$, the spin-summed local spectral weight at zero energy relative to the initial value is $1-s/2$. Since any successful two-channel solution here needs $s\ge r_*>1$, this ratio must be below 0.265. The two examples predict approximately 0.220 and 0.181. The opposite-shift spectrum has opposite parity peak displacements, the common-shift spectrum has equal displacements. This gives a second way to reject the mechanism even if a measurement of the mean count is inconclusive.

These are predictions for the active orbitals and the isolated defect. Spectral backgrounds, hybridization changes, a nonflat bath, additional channels, a different $k_FR_b$, or a distribution of local environments require recomputing the bridge. For $x=0.012$, taking all vacancies to be isolated gives a mean count change only about 0.0173 per U even for the large common shift. The independent-defect approximation uses rates linear in $x$ and does not control corrections from multiple defects. The principal phases $\pm\pi/2$ represent the same unitary eigenvalue, so charge assigned at a branch end requires a continuous microscopic convention.

## 6. Physical interpretation and tests on the same grains

There are two distinct questions. Does the missing ligand change the local electronic state? And through what term of the gap equation does that change lower $T_c$? Counting damaged cages constrains a direct change of attraction. It places no comparable small prefactor on resonant scattering of an extended Cooper pair. In the latter case the ratio of the elastic width to $T_c$ matters. The two examples in §5.3 show how local changes of the **same two orbitals** can act through this second route with very different occupation signals. Section 3 also shows exactly how an extended configuration-dependent attraction can evade a first-shell exclusion.

A discriminating calculation should report the following quantities together for the same dose and transition criterion.

1. Determine cage Be occupancy and its spatial correlations independently of the starting ratio. Compare like-for-like calorimetric transitions. Check whether the lowest bulk sample shares the defect seen in the red TEM sample. Measure the high-$T_c$ reference dose as well. If nonzero, subtract the reference **log losses evaluated at their respective temperatures** in (5). Simply replacing $x$ by a difference of doses inside $H$ is generally wrong.
2. In a common orbital gauge compute a defect-minus-host 5f density matrix for both U neighbors and successive shells, including configuration probabilities and the bond matrix element. Resolve the even and odd parts of the defect spectral function if exchange symmetry is a good approximation. A nonzero off-diagonal response with unchanged local trace is precisely the hopping example. A site-trace measurement alone cannot test it. The response of the irreducible pairing vertex to these changes is an independent input for (3).
3. Obtain a normal-state defect scattering matrix, including the participating band DOS and gap projections, from an embedded defect calculation or independently constrained spectroscopy. With a proposed gap, (4)–(6) predict the elastic log loss without fitting it to $T_c$. In the scalar hybrid model with a clean reference the required attraction loss is then $(D-F)/(L+D-F)$ for $0\le F\le D$. If this exceeds the measured support, more than local erasure is required. If $F>D$ the assumed mechanism needs enhancement elsewhere or revision. The transport lifetime alone weights scattering differently and cannot in general replace $C$.
4. In a microscopic calculation one can hold the pairing interaction fixed while changing the propagators and elastic vertex, then turn on the defect-induced irreducible interaction at the same propagators. With a mixed response also compute the reverse order and report the cross term. This specifies a counterfactual decomposition. It avoids assigning a 5f-induced elastic rate to both mechanisms.

**Limits of this result.** No self-consistent defect DFT plus dynamical mean-field calculation, independent determination of $x$, or extraction of the true gap symmetry is claimed. The magnetic and low-temperature models are separate tests. No single microscopic Hamiltonian has been shown here to reproduce all magnetic, calorimetric, transport and field data. A changed magnetic correlation range, local strain, chemical phase subtraction, changes in DOS and inelastic pairing feedback remain possibilities. The examples prove quantitative non-uniqueness in specified models and exclude particular localized explanations. They do not settle which microscopic response occurs in these samples.

## Appendix A. Reproducing the graph readings

All coordinates are readings of published vector graphics, **not raw data**. The numerical claims about curves concern the paths, not the exact measured values between knots or the precision of the experimental points. The many digits are provided to make transcription and independent verification possible.

Use the [arXiv PDF](https://arxiv.org/pdf/2609.19678) with September 2026 date, 12 pages. The copy examined contained 3,053,367 bytes. The following are PDF object numbers for that copy. If a distributor renumbers objects, descend from the indicated figure's Form XObject through its nested Form resources, decompress Flate streams, and work in the innermost native path coordinates **before** applying the placement matrix. A PDF reader that only extracts text will miss the curves.

* For Fig. S2(a), page 11, form MT.pdf, object 791, the two strokes have RGB values $(0.937,0,0)$ and $(0.231,0.765,0.443)$. Use the first solid polyline for each, beginning at $(734.25,2097.73)$ and $(734.25,1997.23)$ respectively, and ending with the stroke command. The plot frame maps $T=300(X-708.85)/4163.85$ and $Y=32000(Y_{\rm pdf}-620.33)/2924.12$. Save the vertices in the window plus the single bracketing vertex at each end. The 52 and 53 pairs are embedded verbatim as numeric coordinates in the verifier. The S2(c) independent checks are in objects 788 and 789. The 3.2–4.8 scale spans 1772.59–3544.47, the −180 to −80 scale spans 1933.87–3544.47. The red and green horizontal error-bar heights are 2829.57 and 2215.19 for the moment, 2220.44 and 3141.62 for the Weiss fit. Use the lower red and upper green moment whiskers at 2774.04 and 2270.69.
* For Fig. 3(d), page 4, form Tc.pdf, object 796, the 0.50 and 0.90 K ticks are 620.99 and 3404.99. Read horizontal error bars to recover the ordinate of each marker, avoiding a bias from the tip of a triangle. The first bulk, red bulk, green bulk, red transport and green transport $(X,Y_{\rm pdf})$ are $(980.40,1666.82)$, $(1313.45,2218.19)$, $(3212.72,3193.39)$, $(1313.45,2430.49)$ and $(3212.72,3266.14)$. Red and green horizontal locations in S2(c) are 1419.20 and 3651.55, consistent with the same order and relative positions within independently scaled plots. The corresponding bulk and transport point sets should not be conflated.
* For Fig. 3(c), object 795, the green right-facing triangles with tips at $(3603.75,1279.49)$ and $(3768,1275.74)$ have centroids about 19.5 units left of the tip. The $T^2$ scale spans 708.75–4872 for 0–1.2 K². The $C_p/T$ scale spans 620.99–3544.49 for 0–3.6. This only motivates sensitivity to the DOS choice.

## Appendix B. Arithmetic certificate and dependencies

The verifier is single-threaded Python with no network or files as inputs. It checks the given coordinates and mathematical model, with no ability to authenticate the transcription, sample assignments, model assumptions or novelty. It uses exact fractions, with interval operations rounded outward on the $10^{-17}$ grid. It brackets roots by checking opposite strict signs at rational endpoints. Monotonicity and continuity are proved above. Reported decimal enclosures need not have the same precision as central estimates in the prose.

* Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition formula with the acute quadrant. The alternating series is bounded by the first omitted term. For logs reduce by powers of two and use $2\sum_{j\ge0}z^{2j+1}/(2j+1)$ with $z=(t-1)/(t+1)\le1/3$. Bound the omitted terms by a geometric series with the first omitted denominator. The cosine uses Taylor through degree 37 with the degree 38 absolute remainder. Square roots use integer square root with outward rounding.
* For $H_T$, sum 192 terms with directed floors, charging one grid unit per term for the upper bound. For $h(t)=1/t-1/(t+a)$, the remaining midpoint sum is below $\int_N^\infty h(t)\,dt=\log(1+a/N)$. By the mean value theorem $0\le h''(t)\le6a/t^4$. The unit-interval midpoint error is at most $\sup h''/24$. Summing yields a lower enclosure by subtracting $a(N^{-4}+N^{-3}/3)/4$ from the integral. The two argument endpoints suffice because $H_T$ increases in $a$.
* SI inputs are consistent with the [CODATA tables](https://physics.nist.gov/cuu/pdf/wallet_2022.pdf) and [Bohr magneton](https://physics.nist.gov/cgi-bin/cuu/Value?mub). The cgs conversion uses 1 J/T = 1000 erg/G. The verifier keeps the small moment mantissa separate from its power of ten. Its Curie law for fitting uses the conventional rounded $1/8$, and the independent upper bound uses 0.1251.
* Nine controls must fail for specific reasons. They change geometry, the background, the support count, the shared edge, the rate convention, interference strength, spectral averaging, the parity cross term and the vacancy units. Failures cannot be bypassed by disabling Python assertions.

**Relation to prior work.** The experimental evidence and the suggestion of oxidation-state sensitivity come from [the source study](https://doi.org/10.1103/85bz-sslm). The [anisotropic scattering literature](https://arxiv.org/abs/cond-mat/9609217), [finite-size phase-shift treatment](https://arxiv.org/abs/2004.06551), [generalized disorder compatibility criterion](https://pmc.ncbi.nlm.nih.gov/articles/PMC7048415/) and [discussion of the scattering phase and occupation](https://giamarchi.unige.ch/wp-content/php_code/publications/pdf/Filippone-2020.pdf) provide context for the model assumptions. The logarithmic pair-breaking law, the use of phase differences, and resonant-level charge counting are established tools. The contributions proposed here are the graph-level ambiguity and support tests, the finite-rank and fixed-charge inequalities, and the two-center inversion with an explicit charge-neutral and a charge-changing witness on the same temperature scale. The proof uses the spectral theorem, the variational principle and standard elementary calculus. The quasiclassical equations and the mapping of heat capacity to a DOS are physical inputs, not theorems about UBe₁₃.
