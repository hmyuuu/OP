# Can current redistribution imitate the La₄H₂₃ anomaly? Sharp four-terminal bounds and two microscopic tests

**Partial Result · PC-008910 · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

At 4.5 K the published 121 GPa trace loses 52.09 mΩ from 49 to 67 T. The voltage was measured on a second pair of contacts. This distinction matters. We construct a planar circuit of four positive resistors that reproduces all 301 sampled transfers, including the upturn on cooling, while every resistor is nondecreasing in both field and temperature. Such an explanation has a measurable cost. We solve exactly for the smallest geometric mean of the two driving-resistance increases compatible with a finite ordered set of transfer measurements and interval errors. At ±5 mΩ, six readings force a cost of 170.23 mΩ over the grid, and the 4.5 K tail alone costs 42.09 mΩ.

If the transfer tracks a single longitudinal resistivity, two further tests apply. A normalized Gaussian granular density-of-states model in a specified metallic regime gives at most a 5.53% drop, against 28.47% digitized. At 29.5 K the best possible three-point uniform error for a broad class of rigid Zeeman-split depressions plus positive orbital backgrounds is 4.749 mΩ for a spin splitting close to free-electron strength. We give corresponding matrix inequalities for general contact geometry. The analysis supplies exclusions, constructive alternatives and missing observables. It does not identify the actual microscopic process.

## 1. What is being fitted

The primary source is [Unusual metallic state in superconducting A15-type La₄H₂₃](https://pmc.ncbi.nlm.nih.gov/articles/PMC11562835/), Fig. 3a, its caption, the pulsed-field methods, and supplementary Fig. S10. These are the second cell, DAC-H2. The main figure uses Fourier filtering. The resistance observable is the in-phase four-probe response. Write $B$ for the plotted field in tesla, $T$ for temperature in kelvin and $R$ for resistance in mΩ. The ordinate in the paper is in Ω.

The 185 and 115 mΩ numbers in the text compare **different temperatures**. For a local negative-MR model a useful dimensionless target is instead $d=1-R(c,T)/R(a,T)$ on the same sweep. The following are medians of the plotted marker centers within 0.12 T of each field. Section 7 gives exact extraction instructions. The choices are descriptive, made after inspecting the curves. Neither the binning nor the stated precision implies independent samples.

| $T$ | $a,c$ | $R(a)$ | $R(c)$ | $d$ | least $d$ at ±5 mΩ |
|---:|:---|---:|---:|---:|---:|
| 4.5 | 49, 67 | 182.964 | 130.877 | 28.47% | 23.65% |
| 15.3 | 46, 67 | 150.369 | 108.927 | 27.56% | 21.63% |
| 29.5 | 37, 60 | 134.971 | 102.539 | 24.03% | 17.26% |
| 40 | 29, 42 | 118.427 | 108.927 | 8.02% | −0.44% |
| 50.9 | 29, 42 | 110.400 | 112.366 | −1.78% | −11.35% |
| 78.6 | 29, 42 | 102.702 | 100.901 | 1.75% | −8.39% |
| 101.8 | 29, 42 | 115.151 | 116.625 | −1.28% | −10.42% |

The last column uses $1-(R(c)+e)/(R(a)-e)$, $e=5$. These tolerances are deterministic sensitivity parameters. No experimental error distribution is assumed. The 4.5 K endpoint secant is −2.894 mΩ/T. The weak 40 K signature is sensitive to the choice of uncertainty. The visible onset of a downturn moves with temperature, so 25 T is not a common start field for fitting a negative slope. Use of 67 T avoids relying on the final turn near the pulse maximum. The analysis does not impose an exactly linear law.

**Downsweep check.** The [published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11562835.1/nwae149_supplemental_file.docx) describes periodic pickup. In S10b the black trace exceeds the frame near its maximum. We use full visible black pixel envelopes on the downsweep, without fitting a filter. The two nominal windows 52–54 T and 64–67 T give vertical coordinates 220–246 and 576–650, respectively, with increasing pixel index downward. With zero at 1863 and independent ±3 pixel perturbations of the two ordinate coordinates and the common zero, the fractional drop is at least

$$
\frac{(576-3)-(246+3)}{(1863+3)-(246+3)}=0.20037\ldots .
$$

The ratio decreases as the zero coordinate increases. The common ordinate scale cancels. Enlarging the first window to 50–55 T gives 0.16742. This bounds a feature of a second rendering of the same experiment, **including** whatever pickup is present. It cannot bound the error relative to equilibrium transport. We did not recover time streams. S10 labels the red sweep 15.8 K and Fig. 3a labels it 15.3 K. We use the latter only for that figure. The 4.5 K excitation was 16.66 kHz, with 33.33 kHz used in most other cases. All cross-temperature tests require comparable calibration and negligible frequency dependence. The single-temperature tests avoid that extra comparison.

## 2. What a four-probe voltage can and cannot establish

### 2.1 An exact tradeoff for passive inhomogeneity

Use a fixed finite connected network of positive scalar resistances. Allow each edge an arbitrary dependence on the experimental condition. At each condition $v$, inject current $i$ from A to B and $j$ from U to V. Let $Z_v$ map these currents to the two voltage differences in the same order. Define

$$
Z_v=\begin{pmatrix}P_v&R_v\\R_v&Q_v\end{pmatrix}.
$$

The voltage on U–V divided by $i$ with $j=0$ is $R_v$. $P_v$ and $Q_v$ are the responses when the voltage is read on the driven pair, with the other pair open. Assume reciprocity, linear response and a purely resistive reduction. Hall terms, complex impedance and thermal voltages require separate controls. Four-terminal measurement alone implies none of the scalar proportionality assumptions used later.

Let the conditions form a finite partially ordered set with bottom $o$ and top $f$, for example increasing field, or increasing field **and** increasing temperature coordinatewise. Write $\Delta P=P_f-P_o$ and similarly for $Q$. The structural null hypothesis is that every edge resistance is nondecreasing along the order. This allows a superconducting link to turn resistive and a metal to warm up. It places no constraint on how sharply or where. There is no local negative MR in this null.

**Theorem 1.** Suppose only the transfers are constrained, $R_v\in[L_v,U_v]$. Over all such passive monotone networks with unrestricted port layout the minimum of $\sqrt{\Delta P\,\Delta Q}$ equals the following number. The same number equals the minimum of $(\Delta P+\Delta Q)/2$.

1. Choose $z\in[L_o,U_o]$. Set $X_o=-z,\ Y_o=z$.
2. In topological order set $a=\max_{u\lessdot v}X_u$, $b=\max_{u\lessdot v}Y_u$ over immediate predecessors. Use
   $$
   X_v=\max(a,b-2U_v),\qquad Y_v=\max(b,a+2L_v).
   $$
3. Minimize $(X_f+Y_f)/2$ over $z$. Each function is a maximum of two lines of slopes $-1,+1$. Only the endpoints and the two final intersection abscissae clipped to the interval need testing.

**Proof.** For any imposed port currents, the dissipated power is the minimum of $\sum_e r_e i_e^2$ over flows obeying current conservation with the prescribed injections. Indeed the cross term between a physical flow and any divergence-free variation vanishes by summing the voltage drops against the variation. This also establishes symmetry by the bilinear energy identity. Each monotone step therefore has $Z_v-Z_u\succeq0$ in the positive semidefinite order. For every $\lambda>0$ put $D_v=(\lambda P_v+Q_v/\lambda)/2$. Applying this order to currents $(\sqrt\lambda,\pm1/\sqrt\lambda)$ shows $D_v\pm R_v$ are nondecreasing. Subtract $D_o$ from both functions. The resulting pair has initial values $-z,z$ and must obey
$2L_v\le Y_v-X_v\le 2U_v$.

For given predecessors the two maxima in step 2 are simultaneous lower bounds and themselves satisfy the interval, by $L_v\le U_v$. Induction gives the least feasible pair at every vertex. The slopes assertion follows by pushing maxima through additions of constants. Equivalently initialize the two functions at $o$ as $\max(-z,z-2U_o)$ and $\max(z,-z+2L_o)$. Thus $\Delta D$ is bounded below by the algorithm for every $\lambda$. Its infimum in $\lambda$ is the geometric mean, also when a diagonal increase vanishes.

For attainment choose a minimizing $z$. Add the same sufficiently large constant to all $X,Y$, obtaining positive $x,y$. Wire A–U and V–B with $x$, and U–B and A–V with $y$. Each arm is nondecreasing. Parallel equal-length branches give

$$
P=Q=(x+y)/2,\qquad R=(y-x)/2 .
$$

This realizes the data and attains both minima. The arbitrary constant represents the unmeasured absolute driving scale. It cancels in both increases. $\square$

For a single sweep the exact cost at zero tolerance is the total variation $\sum |R_{i+1}-R_i|$. Indeed each step costs at least $|\Delta R|$ in $\Delta D$, and $D$ can advance by exactly that amount. With errors the minimum is the least total variation of any trace in the boxes. Its relation to truncated variation is classical, see [uniform approximation by paths of minimal variation](https://arxiv.org/abs/1106.3199). We use an independent check on each printed sweep. For disjoint ordered intervals $[i,j]$ sharing at most endpoints, sum $(|R_j-R_i|-2e)_+$. This is a lower bound. Dynamic programming maximizes it, and an explicitly clipped path attains the value in every case tested. The general order proof above needs no approximation theorem.

### 2.2 Application and a six-reading experiment

Use the seven plotted temperatures in ascending order and integer fields 25 through 67 inclusive. Include the transition region here, because the null itself allows local transitions. The table gives the sharp minimum of $\sqrt{\Delta P\,\Delta Q}$ in mΩ. There is one transfer interval per grid point.

| Conditions from bottom to top | $e=0$ | $e=2$ | $e=5$ | $e=10$ |
|:---|---:|---:|---:|---:|
| 4.5 K, 49–67 T | 52.09 | 48.09 | 42.09 | 32.09 |
| 4.5 K, 25–67 T | 147.66 | 139.66 | 127.66 | 107.66 |
| 15.3 K, 25–67 T | 113.84 | 103.88 | 91.88 | 71.88 |
| 29.5 K, 25–67 T | 76.25 | 61.21 | 49.21 | 29.21 |
| 40 K, 25–67 T | 24.24 | 8.05 | 1.30 | 0 |
| 4.5–40 K, 49–67 T | 95.17 | 81.27 | 71.41 | 61.41 |
| 4.5–40 K, 25–67 T | 190.74 | 172.85 | 156.99 | 136.99 |
| 4.5–101.8 K, 25–67 T | 228.26 | 200.23 | 170.23 | 136.99 |

For the full grid and $e=5$ the entire lower bound follows already from this chain.

| $T$ (K) | 4.5 | 4.5 | 29.5 | 50.9 | 78.6 | 101.8 |
|:---|---:|---:|---:|---:|---:|---:|
| $B$ (T) | 25 | 50 | 66 | 66 | 66 | 67 |
| $R$ (mΩ) | 87.3873 | 182.9643 | 101.5557 | 117.7718 | 105.8146 | 120.8842 |

Subtract 10 mΩ from each absolute adjacent difference and sum. The result, approximately 170.22871 mΩ using the unrounded inputs, matches the constructive optimum on **all** 301 boxes. If either diagonal falls, or if the upper experimental bound on $\sqrt{\Delta P\Delta Q}$ is below the required cost, passive redistribution with both coordinate monotonicities is impossible under these assumptions. On the single 4.5 K tail the corresponding test uses just the two endpoint transfers and requires no monotonicity in temperature. These are one-sided rejection tests. A large product of driving increases alone cannot confirm the hypothesis.

### 2.3 Adjacent contacts

The achieving bridge in §2.1 has alternating port terminals around a disk. A common alternative orders the contacts A,B,V,U. Even that layout admits a planar explanation. Put equal resistances $z$ on AB and VU and $w$ on BV and UA. Then

$$
R=z^2/[2(z+w)],\qquad P=Q=z-R .
$$

At 4.5 K the 19 samples from 49 through 67 T are nonincreasing. Fix $z=400$ mΩ. Setting $w=z^2/(2R)-z$ increases it from 37.24 to 211.26 mΩ and realizes the entire tail at the exact optimum. The small reversal at 68 T would invalidate this particular constant-$z$ construction.

For any **positive** target grid use
$$
z_v=\max\left(2.1R_v,\ \max_{u\lessdot v}z_u\max(1,R_v/R_u)\right),\qquad
w_v=z_v^2/(2R_v)-z_v .
$$
Both $z_v$ and $z_v/R_v$ are nondecreasing, so $w_v=z_v(z_v/(2R_v)-1)$ is positive and nondecreasing. This fits all 301 central values with $z\le526.48$ and $w\le619.98$ mΩ and a 309.46 mΩ increase in each driving resistance. Piecewise bilinear interpolation of the arms preserves both monotonicities between samples. We claim no full-grid optimality for this layout.

This construction is an inverse fit with freely varying arms. It proves a lack of identification from the scalar trace, without predicting a hydrogen distribution or demonstrating that the diamond cell realizes such paths. The required arm changes and port costs give independent ways of falsifying it. A homogeneous sample with a fixed geometrical factor cannot exploit these cancellations.

## 3. How much can metallic granular fluctuations restore?

### 3.1 Precise model under test

A fluctuating pair can remove tunneling states without carrying much current at low temperature. Raising the field restores states and can lower resistance. Thus a loss of low-energy states and granularity are not mutually exclusive. We test a quantitative version of this mechanism. The starting points are [Phys. Rev. B 61, 9145, preprint](https://arxiv.org/pdf/cond-mat/9910027) (G1), Eqs. (2.9)–(2.14), (3.5), (3.14)–(3.20), (3.27), and [Phys. Rev. B 65, 094516, preprint](https://arxiv.org/pdf/cond-mat/0108104) (G2), Eqs. (3.3), (3.12)–(3.15). We state the kernel explicitly since normalizations, cutoffs, temperature and field limits matter.

For each local conducting region let $E$ be an energy in meV, $\delta$ the **per-spin** mean level spacing, $J$ the dimensionless tunnel conductance in the convention of G1 Eq. (2.11), $t=k_BT/E$, $r=J\delta/E$ and
$$
S=\sum_{i=1}^3(1-\cos\theta_i),\quad
a=8/(3\pi),\quad M=m+a r S,\qquad m\ge0 .
$$
Brackets denote uniform probability on $[-\pi,\pi]^3$. The model for fractional conductivity removed is
$$
D=C\frac{2\delta}{\pi E}\left\langle I(M,t,L)\right\rangle,\qquad
I=\int_0^L \frac{x\coth(x/2t)}{x^2+M^2}\,dx
 +\int_0^\infty \frac{x^2}{2t\,\sinh^2(x/2t)(x^2+M^2)}\,dx . \tag{1}
$$
Use limits at $t=0$. Here $L$ is a dimensionless cutoff and $C$ a normalization multiplier. The near-critical prescription is $E=\Delta_0$, the zero-field zero-temperature gap, $m=2(B/B_c-1)$, for $B\ge B_c$, where $B_c$ is the isolated grain field. The kernels are the dimensionless frequency integrals of G2 Eq. (3.12), with the low-temperature logarithm normalized to G2 Eq. (3.14) and G1 Eq. (3.20). Indeed at $t=0$ the integral is $\tfrac12\log(1+L^2/M^2)$. We use $C=1$ or any smaller nonnegative prefactor, and test a threefold increase separately. A retained thermal prefactor $-\xi^2\psi''(1/2+\xi)$, $\xi=E/(4\pi k_BT)$, is at most one by the midpoint bound on the convex function $2/(\xi+u)^3$ integrated over $u\ge0$, using the polygamma series. A volume weight $V/d^3\le1$ can likewise be dropped for an upper bound.

Equation (1) defines the object being certified. G2 uses leading approximations in frequency and momentum. We neither assign an exact universal normalization to finite-temperature granular transport nor assume the near-critical expansion has a bounded remainder up to 67 T. A second prescription in §4 retains a logarithmic mass and the field-dependent orbital energy. Both can be assessed as fitting models. There is also a separate test directly on the zero-temperature expression of G1. The metallic expansion presumes effectively zero-dimensional grains and large conductance, with $J\delta/E$ small in G1. It is inappropriate as a theorem about insulating tunnel junctions or a percolating superconductor.

### 3.2 A finite-temperature bound uniform down to zero mass

**Theorem 2.** Put $W=\langle1/S\rangle<0.506$. For $t\ge0$, $L>0$, $m\ge0$ and $r>0$,
$$
D\le C\,\frac{\delta}{E}\left[\frac{2}{\pi}\log(1+L U)+4t U\right],
\qquad U=\min\left(\frac1m,\frac{W}{a r}\right), \tag{2}
$$
where $1/0=+\infty$. In particular
$$
J D\le C\left[\frac{2r}{\pi}\log\left(1+\frac{L W}{a r}\right)
             +\frac{4tW}{a}\right]. \tag{3}
$$
No estimate of a typical fluctuation momentum is needed.

**Proof.** For $x>0$, $x\coth(x/2t)\le x+2t$ and $x^2/[2t\sinh^2(x/2t)]\le2t$. Integrating the $x$ term and extending the other two integrals to infinity gives $I\le\log(1+L/M)+2\pi t/M$. The average of $1/M$ is bounded by $U$. Apply concavity of $\log(1+Lu)$ in $u$. The singular point when $m=0$ has zero measure and the following calculation proves integrability. The right side of (3) increases with $r$, since $\log(1+z)>z/(1+z)$ for $z>0$. Its limit as $r$ increases without bound uses $r\log(1+k/r)\le k$. $\square$

**Certificate for the cubic integral.** Let $p=(\cos\theta_1+\cos\theta_2+\cos\theta_3)/3$. Symmetry under simultaneous shifts by $\pi$ gives $W=\frac13\sum_{n\ge0}\langle p^{2n}\rangle$ by monotone convergence. The constant term in the Laurent expansion counts walks returning after $2n$ steps. With $k$ steps in the positive directions of the first two axes combined, the count is
$$
6^{2n}\langle p^{2n}\rangle=
{2n\choose n}\sum_{k=0}^n{n\choose k}^2{2k\choose k}.
$$
Indeed the counts in negative directions equal those in positive ones, and summing the squared binomials splitting $k$ gives the last binomial. Through $n=256$ the contribution to $W$ is 0.49575579.

For the remaining terms double the half with $p\ge0$. In the cube $|\theta_i|\le0.48$ the Taylor bound gives $1-\cos\theta_i\ge c\theta_i^2$ with $c=0.49$. Hence $p^{2n}\le \exp(-2nc|\theta|^2/3)$ there on that half. Outside the cube use $p^{2n}\le\exp(-2nc(0.48)^2/3)<0.93^n$ by monotonicity of cosine on $[0,\pi]$. Integrate the Gaussian on all space, bound the remaining volume by one in probability units and use $\sum_{n>N}n^{-3/2}\le2/\sqrt N$. The tail is at most
$$
\frac4{3\sqrt N}\left(\frac3{8\pi c}\right)^{3/2}
 +\frac23\,\frac{0.93^{N+1}}{1-0.93}<0.010029,\quad N=256.
$$
The verifier rounds up the square root of $3/(8\pi c)$ to 0.494. These calculations use neither a tabulated lattice integral nor numerical quadrature.

### 3.3 Applying the bound

Take $E\ge6.1$ meV so $t\le0.064$ at 4.5 K. The energy here is a deliberately low benchmark from **half** the smaller printed $2\Delta$ in the primary paper's Table 1. Those calculations are at 100 and 150 GPa. They give no rigorous local gap bound at 121 GPa. The printed gap values and printed gap ratios should not be interchanged uncritically. We use the values in meV only. Fundamental conversions follow [CODATA 2022](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf).

| Upper bound on $JD/C$ | $r\le0.10$ | $r\le0.25$ | any $r$ in (1) |
|:---|---:|---:|---:|
| $L\le1$ | 0.27614 | 0.34665 | 0.53211 |
| $L\le2$ | 0.31552 | 0.43153 | 0.91161 |

We choose $J\ge5$, $r\le0.1$, $L\le1$, $0\le C\le1$ as one explicit test region, without treating 5 as a measured value or a universal definition of large conductance. It yields $D\le d_* =0.0552265949\ldots$ (use 0.05523 rounded up). Even at $C\le3$ the bound becomes 0.16568. The large-$r$ column is a mathematical sensitivity test for (1), without extending the microscopic derivation.

To compare conductivities and resistances assume every link has conductance
$$
g(B)=g_N(B)(1-D(B))+g_+(B)
$$
with $g_N>0$, $g_+\ge0$, both nonincreasing between fields $a,c$. This permits a normal positive MR and a positive conducting contribution that the field suppresses. It does not require each fluctuation diagram separately to have that property. If $D(a)\le d_*<1$ and $D(c)\ge0$, then $g(a)\ge(1-d_*)g(c)$. Thus $r_e(c)\ge(1-d_*)r_e(a)$ for every resistance, including constant passive links. The energy argument of §2 gives
$$
Z_c-(1-d_*)Z_a\succeq0 . \tag{4}
$$
The bound applies to networks of regions with different parameters satisfying the same inequalities. Each region using (1) is modeled by its own cubic fluctuation spectrum. An arbitrary disordered grain graph need not have that spectrum.

For a driving resistance, or a measured transfer proportional to one by a fixed positive factor, (4) limits the drop to $d_*$. The 49–67 T pair would require at least
$$
e_*=\frac{(1-d_*)R(49)-R(67)}{2-d_*}=21.59\ {\rm m\Omega}
$$
of maximum absolute error to avoid contradiction. Even the threefold prefactor gives 11.87 mΩ. At ±5 mΩ an extra multiplicative conductance gain of at least $1.2374$ beyond the first cap would be necessary. At the level of displayed images, even the black downsweep windows exceed both caps. These tests require the model's domain to include the relevant fields, including the lower endpoint.

For a genuine transfer, set $M=Z_c-(1-d_*)Z_a$. A necessary condition is $M_{11},M_{22}\ge0$ and $\sqrt{M_{11}M_{22}}\ge |M_{12}|$. With the first cap and ±5 mΩ the right side is at least **32.25 mΩ** for 49–67 T. The diagonals were not supplied. A large off-diagonal change by itself does not refute (4).

## 4. Joint size, field and amplitude test

Can the level spacing be raised just by shrinking the grains? There is a competing constraint. In the diffusive sphere model of G1 Eqs. (3.3)–(3.5), (3.17), in SI units,
$$
E_0(B)=\tfrac25 e_{\rm el}^2 B^2 R_g^2 {\cal D}/\hbar,\quad
{\cal D}=v_F\ell/3,\qquad E_0(B_c)=\Delta_0 .
$$
Here $R_g=d/2$ is the grain radius, $\ell$ the mean free path and $e_{\rm el}$ the elementary charge. At fixed $B_c$ reducing $d$ requires larger diffusivity. Set $\ell\le\kappa R_g$. With $d$ in nm and $\Delta_0$ in meV the resulting bounds are
$$
d^3\ge \frac{24\,\Delta_0\,\hbar_{\rm eV\,s}\,10^{27}}{400\, B_c^2\,v_F\kappa},
\qquad
\delta_{\rm meV}=\frac{\mathrm{Ry}_{\rm eV}}{\nu(\pi/6)d^3}. \tag{5}
$$
For the second equality $\nu$ is per spin per Ry per Å³. The $10^3$ from meV per eV cancels the $10^3$ Å³ per nm³. In the first equation the factor 400 combines $2/5$ with meV per eV after dividing the SI energy by the elementary charge.

Test $\kappa\le1$, $v_F\le3\times10^5$ m/s, $\Delta_0\ge6.1$ meV, $\nu\ge0.182$ in these units. The speed is the scale discussed after Eq. (4) of the primary paper, and $\nu$ uses the smaller calculated Table 1 entry. These are conditional, especially for hydrogen-depleted or disordered material. We use $\hbar_{\rm eV\,s}>6.58211\times10^{-16}$ and $\mathrm{Ry}_{\rm eV}<13.606$. The [crystallite-size reanalysis](https://arxiv.org/abs/2402.19384) reports a range about 5.5–35 nm across available material. An X-ray coherence domain need not be the transport grain in DAC-H2.

Use $U=1/m$ in (2), $C,L\le1$, dropping any extra suppression due to tunneling. Compare the linearized mass of §3 with a sensitivity model using $E=E_0(B)=\Delta_0(B/B_c)^2$ and $m=\log(E/\Delta_0)$, motivated by G1 Eq. (3.16). The latter insertion in (1) is a defined extrapolation. For either prescription the worst upper bound occurs at the largest allowed $B_c,v_F,\kappa$ and smallest $\Delta_0,\nu$, since (5) then permits the largest spacing and the remaining positive factors are maximal.

| $B_c$ at most | Test field | $d_{\min}^3$ (nm³) | $\delta_{\max}$ (meV) | linearized bound | log-mass bound |
|---:|---:|---:|---:|---:|---:|
| 32 T | 49 T | 784.20 | 0.1821 | 1.98% | 0.80% |
| 40 T | 49 T | 501.89 | 0.2845 | 6.12% | 3.76% |
| 49 T | 55 T | 334.45 | 0.4269 | 14.52% | 10.78% |
| 49 T | 60 T | 334.45 | 0.4269 | 9.19% | 5.66% |

The first rows are far from criticality and illustrate extrapolation risk. The paper's roughly 32 T bulk upper critical field does not fix the isolated grain $B_c$. Even allowing $B_c$ up to the 49 T peak, the 55–67 T drop is 23.91% (18.63% at ±5 mΩ). A scalar fit by the linearized model would require $d^3\le203.08$ nm³, or $d<5.88$ nm, while producing the field requires $d>6.94$ nm. Equivalently the most favorable central fit would need $\ell/R_g\ge1.6468$, beyond the chosen diffusive bound. At the stated ±5 mΩ there is still no overlap. The linearized test has an 8.71 mΩ error threshold. This result uses neither a lower bound on $J$ nor a typical grain diameter. It does rely on orbital pair breaking, the normalization, the adopted band parameters and the domain of (1). The other zero-mode and diffusive conditions must hold for microscopic use. We relaxed them in forming a necessary bound.

For comparison, G1 Eq. (3.27) itself in its decoupled **zero-temperature** regime gives $D=(\delta/3\Delta_0)E_1(2\log(B/B_c))$, $E_1(s)=\int_s^\infty e^{-u}du/u$. Since $E_1(s)\le e^{-s}/s$, the 55 T cap for $B_c\le49$ T under (5) is 8.02%. No assertion equating 4.5 K to zero is needed in the preceding finite-temperature analysis.

### 4.1 Shape independent of amplitude

There is a separate obstruction to fitting the plotted curve just by multiplying the DOS correction. For (1) with fixed $E,C,L,r,t$ and linearized mass, $D$ is convex decreasing in $B$. To see this split $x\coth(x/2t)$ into $x$ and $2x/(\exp(x/t)-1)$. The first term integrates to $\frac12\log(1+L^2/M^2)$, convex decreasing in $M>0$. The remaining numerator with cutoff and the second integral's numerator are nonnegative nonincreasing in $x$ (use monotonicity of $x/\sinh x$). Each is a positive superposition of interval indicators from zero. The integral for one such indicator is $\arctan(s/M)/M$, a product of positive decreasing convex functions of $M$, hence convex. Averaging preserves convexity.

For G1 Eq. (3.27), $D$ is instead convex increasing as a function of $x=B^{-2}$, since the derivative of $E_1(-\log(B_c^2x))$ in $x$ equals $B_c^2/[-\log(B_c^2x)]$. For either coordinate, a network of positive link conductances proportional to $1-D$ with field-independent factors has concave effective two-terminal conductance. Minimize the sum of conductances times squared voltage drops at unit terminal voltage. Each trial is concave, so the infimum is concave. Its positive reciprocal is convex. A convex resistance added in series to this result, such as a positive $B^2$ term in either coordinate, preserves the test.

The excess of the middle reading above the chord through the outer two can be reduced by at most $2e$. At 4.5 K the excess is 7.944 mΩ in field at (49,59,66) T and 13.385 mΩ in inverse field squared at (49,58,67) T. The latter would require $e\ge6.692$ mΩ. Restricting to (55,61,66) T weakens the thresholds to 2.077 and 3.383 mΩ, respectively. A contribution that carries current near the transition, field-dependent background factors, or a free transfer geometry can evade these shape tests. They have narrower hypotheses than (4).

## 5. A sharp test of rigid spin splitting

A falling resistance does not by itself establish that a gap amplitude changes with field. A stationary depression of the transport spectrum can also appear to fill in as the two spins sample opposite sides. Here is a test allowing a continuum of gap scales, a distribution of spin splittings, and ordinary positive backgrounds. It uses one temperature at a time.

Consider a spectral conductance density, even in energy and nonnegative nondecreasing in $|\epsilon|$, independent of field before spin splitting. Conductance is its thermal convolution with $-f'$ for each spin shifted by $\pm g\mu_B B/2$, averaged over spins. The density includes velocity and lifetime weighting. A condition on the one-particle DOS alone would not suffice. Assume finite conductance and allow a constant term. By writing the profile as a positive mixture of steps at $\pm E_j$, it suffices to consider channels transmitting for $|\epsilon|\ge E_j$. Each such step gives, with $u=E_j/(k_BT)$ and $h=g\mu_B B/(2k_BT)$,
$$
G_j\propto \frac1{1+e^{u-h}}+\frac1{1+e^{u+h}}
 =1-\frac{\sinh u}{\cosh u+\cosh h},\qquad
R_j\propto\frac{1+y_j\cosh u}{1+y_j e^{-u}},\quad y_j=\operatorname{sech}h .
$$
The resistance is increasing and concave in $y_j$ by differentiation. A constant is allowed. Treat the terms as parallel links. General networks of such channels are permitted, as are additional positive resistors proportional to $B^\gamma$, $0\le\gamma\le2$, anywhere in the network. In particular we allow an additive ordinary quadratic resistance. No normal-state resistance has been fixed by the warmer sweeps.

Fix a maximum splitting per tesla $k$ in inverse tesla and write $y(B)=\operatorname{sech}(kB)$. For $0\le g\mu_B/(2k_BT)\le k$, $y_j$ is increasing and concave in $y$. Indeed write $x=kB$ and $y_j=\operatorname{sech}(\alpha x)$, $0<\alpha\le1$. The logarithmic derivative in $x$ of $dy_j/dy$ is
$$
F(x)-\alpha F(\alpha x),\qquad F(x)=2\tanh x-\coth x.
$$
This is nonnegative because $xF(x)=x\tanh x-2x/\sinh(2x)$ is increasing. The latter follows by differentiation, using $v\cosh v>\sinh v$ for $v>0$. Since $y$ decreases with $x$, the desired concavity follows. The zero-splitting case is constant. Increasing concavity thus holds for all these spectral resistances in the same coordinate.

**Theorem 3.** At fields $0<a<b<c$ put
$$
s=\frac{y(a)-y(b)}{y(a)-y(c)},\quad r=\frac{y(b)}{y(a)},\quad
\lambda=\frac{(1-s)a^2+s c^2-b^2}{b^2-r a^2},\quad
p=1-s+\lambda r,\quad q=1+\lambda .
$$
If $\lambda\ge0$, the class just defined satisfies the port matrix inequality
$$
q Z_b-p Z_a-s Z_c\succeq0 . \tag{6}
$$

**Proof.** For any spectral link, concavity gives $R_b\ge(1-s)R_a+sR_c$. Its nonnegative limiting value at $y=0$ also gives $R_b\ge r R_a$. Add $\lambda$ times this second inequality. On a $B^2$ link equality holds in the result by construction. For a constant link $p+s\le q$. For intermediate powers use concavity of $u^{\gamma/2}$ with weights $p/q,s/q$ and the missing weight at zero, with constants treated separately. Thus $qR_b\ge pR_a+sR_c$ link by link. Minimize power at fixed currents as in §2. A minimum of the sum is at least the sum of the separate minima. This proves (6), including series and parallel combinations. For continuous mixtures use limits of positive sums, or approximate the step integrals simultaneously at the three fields. $\square$

For a scalar response proportional to a driving resistance the measured excess
$$
H=pR_a+sR_c-qR_b
$$
forces a uniform error $e\ge H/(p+s+q)$ when positive. **This error is sharp on the indicated triples** whenever $R_{\rm fit}(B)=A y(B)+\beta B^2$ with $A,\beta\ge0$ interpolates the adjusted triple $(R_a-e,R_b+e,R_c-e)$. Indeed the equality plane contains both basis vectors. Solve the first two entries, and the third follows from the plane. The $y$ term is approached by rescaling the conductance weight of a step and letting $u\to\infty$. In that limit $R_j/\cosh u\to y$. Thus sharpness is an infimum in the closure, without assuming arbitrarily large spectral weights are physically available. A bounded weight could only raise the minimum error.

### 5.1 Numerical discrimination

Use $k=0.336\,g_{\max}/T$ from a slightly upward-rounded $\mu_B/(2k_B)$ ([CODATA](https://physics.nist.gov/cgi-bin/cuu/Value?mubskk%7Csearch_for=magnetic)). The resulting class includes the stated $g$ range. Sharpness refers to the rounded splitting limit. This benchmark does not measure $g$ in the hydride.

| $T$ | fields (T) | $g_{\max}$ | $H$ (mΩ) | lower error (mΩ) |
|---:|:---|---:|---:|---:|
| 29.5 | 40, 49, 64 | 2 | 11.210 | 4.749 |
| 29.5 | 40, 49, 64 | 3 | 6.326 | 2.542 |
| 29.5 | 40, 49, 64 | 4 | 0.852 | 0.333 |
| 29.5 | 40, 48, 60 | 2 | 8.084 | 3.545 |
| 29.5 | 40, 48, 55 | 2 | 6.492 | 3.012 |
| 15.3 | 50, 59, 64 | 2 | 5.582 | 2.608 |
| 40 | 31, 37, 42 | 2 | 3.082 | 1.488 |

For the first row the observed triple is $(133.169,111.220,105.160)$ mΩ and $(p,s,q)\simeq(0.7647275,0.4014137,1.1944001)$. The extremizing coefficients are $A=171.62324$ mΩ and $\beta=0.00601392$ mΩ/T². Positivity and interpolation are certified in the $g_{\max}=2$ rows. The 29.5 K threshold on the first triple is unchanged to five decimal places when median half-widths are increased to 0.50 and 1.00 T. The other two 29.5 K triples reduce dependence on the upper end of the sweep. Their statistics are correlated.

At $e=3$ mΩ in the first row, the smallest fractional shortfall of the middle scalar resistance below the model lower bound from the outer readings is
$$
1-\frac{q(R_b+e)}{p(R_a-e)+s(R_c-e)}\simeq0.02937 .
$$
It measures a required change relative to that constraint, not a missing fraction of the DOS. At ±5 mΩ the first triple no longer excludes this class. For general ports test $M=qZ_b-pZ_a-sZ_c$ by both diagonals and the determinant. At ±3 mΩ the magnitude of the off-diagonal violation in the scalar interpretation forces $\sqrt{M_{11}M_{22}}\ge H-3(p+s+q)>4.12$ mΩ in a network satisfying (6).

A field-dependent gap, enhanced $g$, a spectral coherence peak that breaks monotonicity, magnetically dependent scattering, or several interacting contributions can invalidate this model. An activated hydrogen-poor path with only the specified rigid splitting is covered by the spectral hypothesis when it has that transport law. General hopping, charging and field-induced delocalization are outside it. The theorem is not an exclusion of a pseudogap that actually closes.

## 6. Physical implications and a decisive next measurement

The results distinguish three questions.

* **Does the published feature require local negative MR?** For a scalar bulk reading, yes. For arbitrary four-terminal transport, the explicit adjacent-contact example shows why the answer can be no. Its arm values are effective paths, not a proposed literal four-grain morphology. The six-reading inequality makes that freedom testable.
* **Could weak tunnel coupling alone set the size?** Within the conducting Gaussian DOS regime tested above the available correction is too small if the trace tracks bulk resistivity. The level-spacing leverage of a small grain conflicts with producing a low orbital critical field under the specified diffusive assumptions. Weakly connected superconducting islands surviving above 49 T, charging physics, and proximity to an insulator evade these limits. Additional current-carrying fluctuation terms need the signs specified for (4). We have not bounded general quantum corrections.
* **Does a spin scale near 40 K explain the whole region?** The thermal convolution of a fixed monotone spectrum imposes a shape constraint independent of a chosen gap distribution. For near-free spin splitting the middle of the 29.5 K fall lies below that constraint at the stated precision. Increasing the splitting weakens the test. The data do not determine a gap scale, its spatial origin, or a unique onset line.

The [decompression study of hydrogen vacancies](https://api.repository.cam.ac.uk/server/api/core/bitstreams/c754219b-97f9-4baf-aa66-d7fa14b22667/content) reports a transition around LaH₅. It does not establish that DAC-H2 contains those regions at 121 GPa. The primary paper's 118 GPa structural map cannot settle nanometre composition on the pulsed current path in the other cell. A [high-field seminar abstract](https://mgsl.issp.u-tokyo.ac.jp/seminar/2026/seminar_20260728_en.html) reports reproduction at two facilities. It supplies no port matrices or direct gap measurement for these tests.

The most economical follow-up is to repeat at 4.5 K at 49 and 67 T, then at 29.5 K at 40, 49 and 64 T, in one stable contact geometry. Record both driving responses and reciprocal transfers with matched excitation, both polarities of field and both pulse directions. Measure phase, pickup and sample temperature during the pulse. Bound contact and lead contributions independently, especially in the diagonal measurements. Constant series terms cancel in the monotonicity differences, but need correction for (4) and (6). Use the full matrices on symmetrized data only after checking whether a purely resistive reciprocal network is an adequate description. Simply averaging over field sign need not remove all consequences of Hall currents. Compare calibrated errors against the inequalities, with upper as well as lower bounds on the diagonals.

Failure of the 4.5 K monotonicity test forces a locally falling resistance somewhere under the circuit hypotheses. Failure of (4) would impose a larger local gain than the tested metallic model provides. Failure of (6) would rule out rigid monotone spin splitting with the stated backgrounds. None alone proves preformed pairs. To separate genuine gap suppression, surviving superconducting islands, and vacancy-driven localization requires additional information, for example field-resolved spectral weight together with local pairing or phase-stiffness information and structural constraints on the same sample. No validated microscopic fit of the entire temperature and field range follows from the present figures.

## 7. Source and verification record

The digitization is an adaptation of the [2024 National Science Review article and supplement, DOI 10.1093/nsr/nwae149](https://doi.org/10.1093/nsr/nwae149), © the article authors, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original attribution and publication details are at the DOI. The extracted numbers, medians, inequalities and circuit reconstructions here are derived work. No claims of extra experimental resolution are made.

* [Versioned public PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11562835.1/PMC11562835.1.pdf). The Fig. 3 page has an inflated content stream of 4,687,081 bytes. The verifier pins both file and stream by SHA-256. Use the lower-left plot corner $(171.433,537.903)$ and frame size $(209.500,172.532)$ points. Accumulate the translation operators, rounding each coordinate increment to the nearest 0.001 point. In each filled circular marker the move is at the left equator and the second cubic ends at the right equator. Add half the width. The seven color runs contain 14,806 markers, including markers beyond the nominal 68 T, which are unused in the fits. Store twice the horizontal displacement and the vertical displacement in millipoints as integers $X,Y$. The calibration is $B=70X/419000$, $R=200Y/172532$. A colored overplot does not erase the underlying vectors. Nominal-field medians are proxies for point values. Any field calibration, binning or smoothing errors in these proxies must be included in the assumed resistance tolerance or handled by recalculating with corrected fields.
* [Versioned public DOCX](https://pmc-oa-opendata.s3.amazonaws.com/PMC11562835.1/nwae149_supplemental_file.docx). The PNG named `word/media/image10.png` is 5401 by 2271. In the right panel use zero-based pixels from top left, $B=70(x-3129)/2194$ and $R\simeq200(1863-y)/1766$. Select opaque exact black within $140\le y<780$ for each included column. Require a single unbroken run strictly inside that crop. The embedded 250 columns cover nominal 50–55 and 64–67 T. The reported ±3 pixels address vertical reading only. The horizontal windows are fixed by this calibration.
* The default checker uses only embedded coordinate data and Python standard library integers and rational numbers for all physics decisions. The optional source modes independently regenerate and compare every coordinate or pixel run. They were run against the public files. Neither mode posts or requests data. Section 2 uses an exact grid recurrence, a second one-dimensional certificate and direct circuit substitution. Section 3 brackets $\pi$ by the alternating arctangent series in Machin's identity. Section 4 bounds $\log x$ for $x\ge1$ using $z=(x-1)/(x+1)$ and 48 terms of $2\operatorname{atanh} z$ with tail at most $2z^{97}/[97(1-z^2)]$. Section 5 uses 40 nonconstant cosh terms, bounding the positive tail by the next term over one minus the next-term ratio bound. It rounds outward onto a rational grid of step $10^{-18}$ and propagates intervals. Printed digits are for inspection. All pass/fail decisions precede display rounding.
* The code checks arithmetic and finite constructions. Model selection, calibration of published plots, the analytical proofs, adequacy of the reciprocal reduction and applicability of microscopic approximations remain subject to scientific review. Theoretical inputs from G1 and G2 are assumptions under test. No external numerical integral tables, databases of raw readings or simulation software are required.

**Scope of the contribution.** The power principles, truncated variation, granular fluctuation mechanism and thermal Fermi kernel are established tools. The proposed contributions are the sharp error-aware multiport realization on the ordered experimental grid, the finite-temperature bound and its joint size/field test, and the rigid-spectrum separator with a saturating three-reading fit. A search of the public card, related issues and relevant literature found no matching treatment. This is not a proof of priority.

