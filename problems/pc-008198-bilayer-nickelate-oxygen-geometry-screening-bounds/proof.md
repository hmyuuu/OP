# Which oxygen patterns could hide superconducting stiffness in a bilayer nickelate film?

**Partial Result · PC-8198 (PC-008198) · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A weak part of a film can interrupt an open current path or a closed screening loop. The distinction allows a quantitative test of proposed oxygen maps. I derive bounds on the real two-coil signal of a finite sheet with spatially varying complex conductance, including asymmetric source distances. For two winding models based on the published apparatus, a 26 K sheet at the usual two-dimensional stiffness jump scale must screen over 34% of the bare mutual signal. Even completely inactive patches leave over 10% screening if each fits inside the inner two thirds of a disjoint disk of radius at most 10 μm in a stiff matrix. A synthetic pair with identical stiffness histograms and 1% weak area gives **over 33%** screening for spots and **under 4.1%** in magnitude for bands. These inequalities include edge leakage.

I use the published real pickup trace to motivate a conditional 5% upper limit at 26 K. Under that limit, a uniform sheet with loss ratio at most one has less than 8.4% of the jump stiffness. The result also gives a necessary strength scale for step weak links. The absolute calibration, identity of the coil specimen relative to the transport samples, linearity and the actual spatial stiffness and oxygen maps remain experimental questions. No fraction of the observed temperature width is assigned to oxygen here.

## 1. What the experiment constrains

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008198/) asks whether site-dependent oxygen disorder sets most of the separation among resistive onset, zero resistance and screening. The calculation below concerns **the last part of that separation**. A local London description cannot identify the temperature of pair formation from a bend in resistance.

### Data audit

Use the [published article](https://doi.org/10.1093/nsr/nwag151), its [open text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13218385/), [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13218385.1/nwag151_supplemental_file.docx) and [preprint figures](https://arxiv.org/pdf/2512.04708). The main text and Fig. 1c report these approximate temperatures in kelvin.

| Film | Departure | Upper extrapolation | Lower extrapolation | Noise floor |
|---|---:|---:|---:|---:|
| S1 | 63 | 50 | 44 | 30 |
| S2 | 56 | 47 | 42 | 37 |

Within this pair the higher onset comes with the lower noise-floor temperature. The S1 extrapolation interval is 6 K of its 33 K resistive width. Supplementary Fig. S4b labels S2's midpoint and lower intercept 45 and 42 K, while table S4f gives 44 and 40 K. Neither choice enters the calculation. The approximately 23 K marker in Fig. 2a is an **imaginary-channel onset**. The figure and Fig. S6 do not establish an S1 or S2 identifier for that trace. Subtracting 23 K from a selected transport temperature would require additional evidence.

The test instead reads the **real** zero-field signal on the high-temperature side of the marked onset. At 26 K there is ample separation from the loss peak and from the lowest quoted transport zero. Here is a reproducible graphical reading.

* In the linked supplement, unzip the document and inspect `word/media/image6.png` (748 by 642). Use zero-based pixel coordinates from top left. The 0 and 30 K ticks at row 560 occupy columns 119–120 and 664–665. The unit and zero ticks of the left axis at column 102 occupy rows 30–31 and 539–540.
* In rows 15 through 199 and columns 587 through 597, retain RGBA pixels with alpha at least 240, green exceeding red by more than 60 and green exceeding blue by more than 30. The first retained row is 25 in each column. Last rows are 38, 38, 37, 37, 37, 37, 38, 38, 38, 37, 36. The columns include 26 K by linear interpolation. Even extending down two more pixels, the deficit from unity is at most $10/508<0.02$ on this graphical convention. The fixed column summary is transcribed into the verifier. Symbol widths, interpolation and tick choices preclude an instrumental uncertainty estimate from this procedure.
* Fig. 2a gives roughly 5.5 μV on the high-temperature plateau. The methods give 20 kHz, 10 μA, 800 turns on each side, inner and outer **diameters** 0.5 and 1.5 mm, and height about 2.5 mm. Transport uses 5 μA near 10 Hz on 5 mm squares. The coil specimen dimensions, winding coordinates, precise offsets, gain and background must be checked separately.

### Explicit hypotheses for comparison to the trace

1. The film contains a disk of radius 2.5 mm centered on the coil axis before specified defects. Use a centered 5 mm square for the step and matched examples. The surrounding permeability is that of vacuum. Sources are coaxial, with the two packs defined in Section 3. Their nearest face distances $h,g$ in mm obey $h,g\ge0$ and $0.70\le h+g\le0.95$. This range follows in either pack model **if** the bare voltage lies in [5,6] μV with reported current and consistent amplitude conventions. A plateau alone cannot guarantee the bare voltage.
2. The experiment measures a linear, reciprocal, quasistatic, local sheet response under the assumptions of Section 2. Background subtraction, phase alignment, normal-state screening and source uncertainty permit the *absolute* real screening fraction $S$ defined below to be bounded above by 0.05 at 26 K in the nominal model. The graphical deficit motivates the assumed 5% threshold. The plot supplies no confidence limit on absolute shielding. A temperature-independent offset or a screened normalization reference could invalidate it. Section 7 gives an explicit perturbation allowance.
3. When testing a specific oxygen scenario, assume an independent lower bound on stiffness away from the proposed weak set. One such benchmark is the conventional Berezinskii–Kosterlitz–Thouless (BKT) jump. Its use at 20 kHz is conditional.

The forward inequalities and the matched example are independent of the figure reading and hypothesis 2's numerical upper limit.

### Relation to prior work

[Oxygen tuning, Figs. 3–5](https://arxiv.org/pdf/2603.12196) separates a comparatively persistent onset from strongly degrading transport on the deficient side. [Granular transport, Fig. 4](https://arxiv.org/pdf/2604.07807) provides a two-component interpretation. In the [November revision, Figs. 4–5](https://arxiv.org/pdf/2508.16412v3) the reduction series on S1 uses a sheet-resistance proxy and scanning susceptometry is on a **different** S2. Those identifiers are local to that paper. The [step study, Figs. 2–5](https://arxiv.org/pdf/2610.27729) already identifies directional weak links and discusses delayed screening. A [simultaneous oscillator and transport study, Fig. 1](https://arxiv.org/pdf/2609.07510) reports nearly coincident scales around the 29.5 K noise floor in another GAE film, with a resistive intersection at 40.7 K. Its probe and sample cannot calibrate Fig. 2a.

[Two-coil modeling including holes](https://doi.org/10.1063/1.367193) and [finite-film London solvers](https://arxiv.org/abs/2203.13388) predate this analysis. This work derives **inequalities** for unequal coils, arbitrary placement of separated defects, and spanning weak regions, evaluated with error bounds for this experiment. Oxygen tuning, the step mechanism and the underlying response theory are prior work.

## 2. A finite-sheet inequality with loss

Use millimetres throughout the spatial calculation. Write $\langle u,v\rangle=(2\pi)^{-1}\int u\cdot v\,d^2x$ for real fields. Extend sheet currents by zero, imposing distributional zero divergence including at the edge. The current space consists of these square-integrable fields supported in the film, with no injected current. We take the ordinary incremental London response in a fixed fluxoid sector, allowing circulating currents around holes. No current crosses an insulating cut. There is no Hall term, capacitive bypass, frequency mixing or independent vortex source.

Denote by $P=|\nabla|^{-1}$ the planar Fourier multiplier $1/k$, $k=|\mathbf k|$. In the transverse gauge, a sheet source has vector potential proportional to $e^{-k|z|}/k$. This follows by integrating $(-\partial_z^2+k^2)A=\mu_0 K\delta(z)$ through the plane. Strip off $\mu_0/2$ and use consistent length units. The self term is $P$ and the two incident vector potentials on the plane in these units are $d,p$. On a bounded film the magnetic form is positive and bounded, since its real-space kernel is proportional to $1/|x-y|$, locally integrable in two dimensions.

With time dependence $e^{-i\omega t}$ let the sheet admittance be $G+i/(\omega L_s)$, where $G\ge0$ and $L_s>0$ is the local inductive sheet parameter. Define

$$
\Lambda=2L_s/\mu_0,\qquad \rho=\omega L_s G,\qquad
 Z=\Lambda/(1-i\rho)=u+iv .
$$

Here and below convert SI lengths to mm. For a London film $\Lambda=2\lambda_L^2/d_{\rm film}$. The scalar potential drops out against conserved currents. To see the sign, write the induced current as $-K$. Its total vector potential with the external drive is proportional to $d-PK$. Multiplying by $i\omega$ gives the transverse electric field. The admittance law then gives $K=(1-i\rho)(d-PK)/\Lambda$ in the absence of a scalar potential gradient. In general invert the local admittance first, then project to remove that gradient. This yields $(P+Z)K=d$ in weak form. Take bounded coefficients with $u$ bounded away from zero on active material. Absent patches can be excluded from the space directly. All operators in the next paragraph are compressed to admissible currents. Define $D$ by the real part of the inverse in this equation, acting on real sources. If $M$ is the bare mutual in the same units, the real pickup is proportional to $M-D(d,p)$, with

$$
S=D(d,p)/M .
$$

A positive $S$ means shielding. Cross responses need not be positive for arbitrary sources.

**Lemma 1.** The real response is the inverse of a real symmetric form $E$ satisfying

$$
P+u\ \le\ E\ \le\ P+\Lambda .
 \tag{1}
$$

Indeed, eliminating the imaginary component gives $E=A+v A^{-1}v$ with $A=P+u$. For any real $K$,

$$
\langle vK,A^{-1}vK\rangle
 =\sup_X (2\langle X,vK\rangle-\langle X,AX\rangle)
 \le \langle K,(v^2/u)K\rangle .
$$

The last bound allows all unconstrained fields and discards the positive magnetic cost. Now $u+v^2/u=\Lambda$. This proof does not commute multiplication through a projection. A lossless positive line inductance can be added to both bounds, using the form domain on which the line energy is finite.

For any nonzero admissible trial current $J$ define

$$
t=\|J\|^2,\quad U=\langle J,PJ\rangle,\quad
 \overline\Lambda_J=\langle J,\Lambda J\rangle/t,\qquad
 a_q=\langle J,d+qp\rangle .
$$

The same supremum formula with $X$ a multiple of $J$ bounds $D(d+qp,d+qp)$ below. For the difference source, dropping all material cost and all support constraints bounds its response above by $Q_q=\langle d-qp,P^{-1}(d-qp)\rangle$. Polarization gives, for **every** $q>0$,

$$
4qMS\ \ge\ \frac{a_q^2}{U+t\overline\Lambda_J}-Q_q .
 \tag{2}
$$

One must bound the difference source. A lower bound for a quadratic response cannot simply be applied to a mutual signal. If $S\le s_*$ with $s_*>0$, a necessary condition is

$$
\boxed{\quad\overline\Lambda_J\ge
 \frac{a_q^2/(Q_q+4qMs_*)-U}{t}.\quad}
 \tag{3}
$$

A real extra cost per $t$ adds to the left side. Even though the probe is nonlocal, (3) tests the proposed weak material **on the support of each chosen current**. It requires no material estimate elsewhere.

## 3. Coil geometry and the 26 K test

For an azimuthal field use the order-one Hankel transform $\widehat J(k)=\int J_\theta(r)J_1(kr)r\,dr$. A unit filament at radius $r$ has azimuthal sheet current profile $\delta(r'-r)$ and transform $rJ_1(kr)$. Average independently over radii $r\in[1/4,3/4]$ and depths $z\in[0,H]$, $H=5/2$. Model C uses uniform continuous averages. Model F uses the midpoints of 10 radial by 80 axial bins, with identical turns. These are two specified models of the reported winding envelope. The turn count and wire diameter do not uniquely determine the layout.

Write

$$
F(k)=\mathbb E[rJ_1(kr)],\quad W(k)=\mathbb E[e^{-kz}],\quad
 f_h=FW e^{-kh},\quad
 C_m(s)=\int_0^\infty k^m F^2 W^2 e^{-ks}\,dk .
$$

Then $\widehat d=f_h/k,\ \widehat p=f_g/k$. By Hankel Plancherel, or directly propagating the drive through both gaps,

$$
\begin{aligned}
 M&=C_0(h+g),\quad Q_q=C_0(2h)+q^2 C_0(2g)-2qM,\\
 U&=\int \widehat J^2\,dk,\qquad
 b(h)=\langle J,d\rangle=\int \widehat J f_h\,dk,\qquad a_q=b(h)+qb(g),\\
 \|\operatorname{curl}d\|^2&=C_1(2h),\qquad \|d\|^2=C_{-1}(2h).
\end{aligned}
\tag{4}
$$

The physical bare mutual in H is $\mu_0\pi\,10^{-3}N_t^2 M$, $N_t=800$, from the $2\pi$ loop integral, the factor $1/2$ in the Green function and mm to m conversion. Multiply by $2\pi(20000)(10)$ to get μV. At gap sum 0.70 mm both models give at least 6.49 μV, at 0.95 mm both give at most 4.73 μV. The bare voltage decreases strictly with the sum.

Use $J_\theta(r)=c(r)r$ on concentric quarter-mm intervals, zero beyond 2.5 mm. These currents are tangent at every jump, hence divergence free. Here $t=\int c^2 r^3 dr$. Entries are $1000c$ from the center outwards. These are chosen test functions, with no fitting of material parameters.

| Support | 0–0.25 | –0.50 | –0.75 | –1.00 | –1.25 | –1.50 | –1.75 | –2.00 | –2.25 | –2.50 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Whole |1000|1000|1000|650|430|290|210|150|115|90|
| Inner |1000|1000|1000|700|500|0|0|0|0|0|
| Outer |0|0|0|0|0|330|240|180|140|110|

Jump-scale stiffness means $J_s=(\Phi_0/2\pi)^2/L_s=2k_BT/\pi$ in the standard sheet convention. Hence

$$
\Lambda_{\rm jump}(26\,{\rm K})=
 \frac{\Phi_0^2}{4\pi\mu_0 k_B(26\,{\rm K})}
 \in[0.75431869,0.75431882]\ {\rm mm}.
$$

This uses the [universal jump relation](https://doi.org/10.1103/PhysRevLett.39.1201) as a scale. It does not assert a sharp thermodynamic BKT transition in a finite, charged or multilayer film. Finite vortex energy, dynamical relaxation and probe length scales matter. Use the relaxed benchmark $\Lambda_b=0.76$ mm.

**Result 1.** For both models, all allowed gap splits and arbitrary finite local loss ratios as in (1), the following outward-rounded inequalities hold by (2)–(4) and Section 7.

| Trial | Lower bound on $S$ if $\Lambda\le\Lambda_b$ on its support | Necessary $\overline\Lambda_J$ if $S\le0.05$ |
|---|---:|---:|
| Whole | $>0.34$ | $>2.90$ mm |
| Inner | $>0.12$ | $>1.17$ mm |
| Outer | $>0.13$ | $>1.33$ mm |

Thus a weak core alone cannot explain the null if the outer annulus remains stiff, and conversely. For example, a site-occupancy model assigning $\Lambda\le r_0\Lambda_b$ in weak pixels and $\Lambda\le\Lambda_b$ elsewhere needs weak weight greater than $(2.90-0.76)/[0.76(r_0-1)]$ in the whole trial. The weight is $\int_{\rm weak}|J|^2/\int |J|^2$. The required fractions exceed 31% at tenfold and 2.8% at hundredfold contrast. These tradeoffs require a calibrated relation between local stiffness and vacancy concentration.

**Uniform refinement.** For uniform $\Lambda$ and $\rho\le1$, (1) allows $Q_q$ to be replaced by $2\|d-qp\|^2/\Lambda$. For each gap cell choose a common $q$ for this test. To exclude $S\le0.05$ it suffices that

$$
(U+t\Lambda)\left[4qM(0.05)+2\|d-qp\|^2/\Lambda\right]<a_q^2 .
$$

The left side is convex in positive $\Lambda$. Both endpoints 2.5 and 9 mm pass this strict check. The whole trial already excludes $\Lambda\le2.90$ mm. Consequently a uniform sheet satisfying the null needs $\Lambda>9$ mm, or $J_s/J_{\rm jump}<0.084$. This tests the claim that a developed jump-scale stiffness is invisible solely because of film thickness and edge leakage. An intrinsically soft phase with its transition near the screening scale remains possible.

## 4. Isolated oxygen-poor regions of arbitrary weakness

An unbounded local inductance makes the mean in (3) uninformative for a fixed current crossing that region. One can instead construct closed currents avoiding every such region, even when every centered circle meets a defect.

**Result 2.** Suppose all weak material in the trial region can be covered by the concentric cores of a finite family of pairwise interior-disjoint circular disks contained in the film footprint. Each disk has radius $b_i\le b_*=0.010$ mm, each core has radius at most $2b_i/3$, and the material in the trial disk and all surrounding disks outside the cores has $\Lambda\le0.76$ mm. Then **$S>0.10$**, regardless of the number and placement of these disks or the response within the cores under the model. Material inside the cores may even be missing. More generally the null requires any uniform upper bound on the matrix $\Lambda$ to exceed 1.05 mm under this covering condition.

**Proof.** Write the whole trial as $J=\nabla^\perp\psi$ with $\psi$ zero outside the trial disk. In each covering disk replace $\psi$ by a function agreeing with its trace on the rim, constant in the core, and harmonic in between. Use the mean rim value for the constant. Call the new function $\psi'$ and write $\delta=\psi'-\psi$. Gluing across equal traces gives an admissible current $J'$ supported away from the core interiors.

Let $\theta$ bound all core-to-disk radius ratios and put $c_*=(1+\theta^2)/(1-\theta^2)$. On each disk, harmonic extension $H_0$ from the rim minimizes Dirichlet energy. Normalizing its radius to one, a nonconstant angular mode of order $n\ge1$ has radial factor $r^n$. With zero nonconstant part inside radius $\alpha\le\theta$, the replacement in the annulus is

$$
\frac{r^n-\alpha^{2n}r^{-n}}{1-\alpha^{2n}} .
$$

Integrating by parts against the harmonic function, the rim normal derivative gives the energy multiplier $(1+\alpha^{2n})/(1-\alpha^{2n})\le c_*$. Orthogonality extends the estimate from finite mode sums to finite energy traces. Also $\psi'-H_0$ and $\psi-H_0$ have zero rim trace, so each is gradient-orthogonal to $H_0$. Thus on each disk

$$
\|\nabla\delta\|
 \le \sqrt{c_*-1}\|\nabla H_0\|+\|\nabla(\psi-H_0)\|
 \le \sqrt{c_*}\|\nabla\psi\|.
$$

Adding energies on the disjoint disks and applying the one-dimensional Dirichlet Poincaré inequality along chords gives

$$
\|J'\|^2\le c_*t,\qquad
 \|\nabla\delta\|\le\sqrt{c_*t},\qquad
 \|\delta\|\le l\sqrt{c_*t},\qquad l=2b_*/\pi .
$$

These estimates also hold for disks crossing the boundary of the **trial** disk if the covering disks remain inside the physical footprint.

Since $P\nabla^\perp$ is an isometry from scalar to transverse $L^2$, the magnetic cross term with $\nabla^\perp\delta$ has absolute value at most $\sqrt t\|\delta\|$. The increment's own energy is at most $\|\nabla\delta\|\|\delta\|$. For the incident field integrate by parts once, bounding the change in overlap by the norm of the curl times $\|\delta\|$. Equation (2) therefore still applies with replacements

$$
\begin{aligned}
 U&\longrightarrow U+lt(2\sqrt{c_*}+c_*),\\
 t\overline\Lambda_J&\longrightarrow c_*t\Lambda_{\rm matrix,max},\\
 a_q&\longrightarrow a_q-l\sqrt{c_*t}
 \left[\sqrt{C_1(2h)}+q\sqrt{C_1(2g)}\right] .
\end{aligned}
\tag{5}
$$

The last quantity is checked positive before squaring. For $\theta=2/3$ one has $c_*=13/5$. The worst verified lower bound exceeds 0.109 in both windings. Solving the same inequality for the matrix cap yields the second assertion. This argument uses no effective-medium approximation.

## 5. Continuous weak bands and substrate steps

Take a square of side $D_0=5$ mm. Suppose a lossless sheet has background length $\Lambda_b$ and parallel bands along $x$, period $w$, occupying fraction $f$ of each period in $y$. Give the bands length $\Lambda_b+L/f$ with $L>0$. Equivalently for the upper estimate one can use a background sheet and a periodic array of ideal inductive lines with extra cost

$$
Lw\sum_j\int |\partial_x\psi(x,jw+\tau)|^2\,dx/(2\pi).
 \tag{6}
$$

The crossed current is the component normal to the lines. Here $\tau$ allows arbitrary registration. The result for finite-width bands follows by averaging over line positions within each band, without taking a homogenization limit.

**Result 3.** In this model

$$
|S|\le
 \frac{\sqrt{C_1(2h)C_1(2g)}}{\pi^2 M}
 \left(\frac{w^2}{\Lambda_b}+\frac{D_0^2}{L}\right).
 \tag{7}
$$

For $w\le10$ μm, $\Lambda_b=0.76$ mm and $L=120$ mm, this gives $|S|<0.041$. The bound is sufficient, with no claim of optimality.

**Proof.** Extend the stream function by zero outside the square. Interpolate linearly in $y$ between the sampled line traces to give $I\psi$. The error vanishes at each line and its $y$ derivative is the original derivative minus its interval average. Poincaré gives $\|\psi-I\psi\|\le (w/\pi)\|\partial_y\psi\|$. Convexity of the square and Poincaré along $x$ give

$$
\|I\psi\|^2\le w\sum_j\|\psi_j\|_x^2
 \le (D_0/\pi)^2 w\sum_j\|\partial_x\psi_j\|_x^2 ,
$$

with the same $1/(2\pi)$ normalization. Apply the triangle inequality and weighted Cauchy–Schwarz. Then $\|\psi\|^2$ is bounded by the parentheses in (7) divided by $\pi^2$, times the background kinetic and line energy. For finite bands average this **squared** inequality over a shift interval of length $fw$, giving exactly the excess $L/f$ on each band. The trace argument holds for almost every shift by slicing. Magnetic energy only increases the cost. Since $\langle J,d\rangle$ is bounded in magnitude by $\|\psi\|\sqrt{C_1(2h)}$, the variational formula bounds each diagonal response. Cauchy–Schwarz for $D$ gives (7). Section 7 verifies the field ratio is below 1.94 per square mm.

### A matched pair

Tile the square with cells of side $w$, choosing either 250 nm or 10 μm. In each cell put a centered disk of radius $w\sqrt{0.01/\pi}$, or a horizontal strip of width $0.01w$ extending all the way across the cell, aligned with its neighbors. In both films assign $\Lambda=0.76$ mm on 99% of the area and $\Lambda=12000.76$ mm on 1%, with zero loss. All local values are finite. Both maps have exactly the same histogram even in each cell. They could represent two arrangements of the same two oxygen environments under a single local constitutive law.

For the disks use surrounding radii $0.4w\le4$ μm. Their core ratio is below $1/7$ and $c_*\le25/24$. For the strips use (7) with $f=0.01$. Thus

$$
\boxed{ S_{\rm disks}>0.33,\qquad |S_{\rm strips}|<0.041 . }
$$

Both allow an uninterrupted path along $x$ in the strong phase. Even the weak phase has zero ideal DC resistance if this lossless inductive law is extrapolated to zero frequency. The example establishes a geometrical ambiguity for a given material histogram and path test. It does not match measured resistance curves or presume any oxygen site has this enormous contrast. At 250 nm pitch the band width is only 2.5 nm, where local continuum modeling needs scrutiny. The 10 μm construction avoids that microscopic scale.

### How weak would straight steps have to be?

Apply (3) to the line model with $\Lambda_b=0.76$ mm. For the whole trial define $P_0(y)=\int x^2 c(\sqrt{x^2+y^2})^2 dx/(2\pi)$. It is even and decreases for positive $y$, and $\int P_0(y)dy=t/2$ by symmetry. The discrepancy between a shifted lattice sum times $w$ and this integral is at most $wP_0(0)$, by integrating the counting error for its interval superlevel sets. Thus (6) divided by $t$ is at most

$$
L\left(\tfrac12+\frac{w}{\pi t}\int_0^{2.5}r^2 c(r)^2dr\right)<0.501L
$$

for $w\le920$ nm. The same upper bound holds for the averaged bands. Therefore $S\le0.05$ needs **$L>4.25$ mm** since $0.76+0.501L>2.90$ mm is necessary.

For identical sinusoidal Josephson lines at zero bias, linearizing $j=j_c\sin\varphi$ with $V=(\Phi_0/2\pi)\dot\varphi$ gives line inductance $\Phi_0/(2\pi j_c)$ in H m. Equation (6) then has $Lw=\Phi_0/(\pi\mu_0 j_c)$ in SI. The [step study's Fig. 5](https://arxiv.org/pdf/2610.27729) motivates the example pitches. They are not assigned to the GAE specimen.

| Pitch | Necessary $j_c$ upper bound if steps alone give the null | $j_c$ at sufficient $L=120$ mm |
|---|---:|---:|
| 250 nm | 0.4930 A/m | 0.01746 A/m |
| 540 nm | 0.2283 A/m | 0.00808 A/m |
| 920 nm | 0.1340 A/m | 0.00474 A/m |

This gives a falsification test using a **line** current per length or a calibrated small-signal inductance. It is inappropriate to divide a four-probe current by the nominal sample width without knowing current crowding. Nor is a critical current from a nonlinear sweep automatically the small-signal stiffness. Meandering, fragmented or shunted steps, biased junctions and thermal phase slips require separate treatment. The upper example does not certify small-signal operation at the experimental drive.

## 6. How to use this result to separate mechanisms

1. Measure the same unpatterned region in both channels against a bare reference, with a centered footprint, known turn locations and a drive-amplitude sweep. Repeat near 26 K at multiple frequencies. Record both directional transport curves using the same noise criterion. A large change with drive or frequency would undermine the static interpretation of a screening delay.
2. Register substrate steps, strain and thickness with local sheet stiffness and site-sensitive oxygen maps. Use local susceptibility at the relevant length and frequency, or validate the extrapolation. Check for beam-induced oxygen loss. Bound the range of $\Lambda$ conditional on planar, apical and interstitial occupancies separately, with calibration on independent regions. A spatially averaged oxygen prepeak or a resistance-derived concentration alone cannot supply those bounds.
3. For an oxygen-only map, use **upper** bounds on $\Lambda$ over the entire trial support, including registration error and unresolved structure. If any of the three weighted means falls short of its necessary value, reject that map. For unknown or vanishing stiffness at isolated sites, dilate the uncertain regions by the resolution error and test the disk covering in Result 2. Lack of a cover is inconclusive. For a straight-step alternative use the measured pitch and junction slope. With both mechanisms present the line cost and the sheet cost add in (3), giving a tradeoff without attributing shared damage twice.
4. Repeat under controlled oxygen changes while monitoring the same structural defects. Separate mean oxygen changes from changes of spatial arrangement. Use post-treatment structural checks, given the damage after repeated annealing in Fig. S1. A drop in resistance width alone need not be an effect of the oxygen **distribution**. Comparing the predicted and observed screening changes, the two transport tails and the extrapolation window would test that stronger claim.

These are prospective discriminators. The present result excludes particular geometries under stated assumptions and leaves correlated oxygen disorder, step damage, a soft homogeneous phase and combinations viable. It provides no direct estimate of the counterfactual transition width after homogenizing oxygen at fixed mean composition.

## 7. Reproducible numerical certificate

The proof uses elementary variational identities, Fourier and Hankel Plancherel, the one-dimensional Dirichlet Poincaré inequality and standard Bessel identities. These analytical facts and the physical assumptions are outside the arithmetic verifier. The following details specify how `verify_all.py` encloses the integrals and covers all gaps, using only integers and rational numbers.

### Low spatial frequencies

Set $K_*=32$ inverse mm and $x=k/K_*$. On $0\le x\le1$ expand each factor $F,W,\widehat J,e^{-ks}$ through degree 300, with

$$
J_1(y)=\sum_{n\ge0}\frac{(-1)^n(y/2)^{2n+1}}{n!(n+1)!},
 \qquad \widehat J(k)=\int_0^{5/2}c(r)r^2J_1(kr)\,dr .
$$

Integrate powers of $r$ or $z$ exactly, or average at the explicit rational midpoints. The exponential for gap $s$ is separate from the pack factor. All arguments have magnitude at most 80. The integral representation $J_1(y)=\pi^{-1}\int_0^\pi \cos t\,\sin(y\cos t)\,dt$ bounds every real derivative in magnitude by one. The decaying exponentials have the same derivative bound in their nonnegative argument. The largest integrated weight is at most $\int_0^{5/2}r^2 dr<6$.

Round each monomial coefficient down to a multiple of $10^{-50}$. The uniform absolute error per factor is at most

$$
6\cdot80^{301}/301!+301\cdot10^{-50}<10^{-42}.
$$

For $C_{-1}$ absorb $1/k$ into one $F$. Its constant coefficient vanishes exactly and every error term contains a factor $x$ or higher, including the Taylor remainder. Dividing by $K_*x$ preserves the stated bound, with the continuous value at zero. Both true and polynomial factors are bounded by 20, including this quotient. A telescoping product bound for up to five factors and integration with at most one power of $k$ give error below $5\cdot20^4 K_*^2\,10^{-42}<10^{-32}$ (a non-strict first inequality suffices). Products and monomial integrals use exact common denominators. There is no floating-point cancellation. The tiny bound is on the cut integral only. High-frequency tails are much larger and handled next.

### High spatial frequencies

For either pack $W\le1/(Hk)$, since midpoint sampling a convex exponential underestimates its interval mean. Let $R_J$ be an upper bound on $t-\int_0^{K_*}k\widehat J^2\,dk$. By Plancherel the omitted $U$ is at most $R_J/K_*$. Write $T_m$ for an upper bound on the tail of $C_m(0)$.

* For C the radial current density is $1/(B-A)$ on $[A,B]=[1/4,3/4]$. Thus $\int kF^2 dk=(B^2-A^2)/(2(B-A)^2)$. Subtract the enclosed low integral to bound the remainder $R_F$, giving $T_m=R_F/(H^2K_*^{3-m})$.
* For F let $y(x)=\sqrt{x}J_1(x)$ and $p(x)=1-3/(4x^2)$. The Bessel equation gives $y''+py=0$. For $x\ge2$, $y^2+y'^2/p$ is nonincreasing since its derivative is $-p'y'^2/p^2$. At 2 the alternating series for $J_0,J_1$ and $y'(2)=\sqrt{2}(J_0(2)-J_1(2)/4)$ give energy below one. Hence $|J_1(kr)|\le1/\sqrt{kr}$ on the tail. Jensen gives $F^2\le\mathbb E[r]/k$ and $T_m=(A+B)/(2H^2(2-m)K_*^{2-m})$.

For $C_m(s)$ multiply $T_m$ by an upper bound on $e^{-K_*s}$. For $b(h)$ use weighted Cauchy–Schwarz, giving absolute tail at most $\sqrt{T_{-1}R_J}\,e^{-K_*h}$. The reciprocal of the fourth-degree Taylor sum of the positive exponential bounds each decaying factor from above. Integer square roots with upward or downward adjustment enclose radicals. Tables are rounded outwards to multiples of $10^{-14}$.

### Continuous gap coverage

The $C_m$ decrease with gap. Each $b$ also decreases, despite possible sign changes of its Hankel integrand. In real space, two positive coaxial filament currents couple by a positive constant times

$$
rr'\int_0^\pi
 \frac{\cos v\,dv}{\sqrt{r^2+r'^2+z^2-2rr'\cos v}} .
$$

Pair $v$ with $\pi-v$ on the first quadrant. Each paired difference of inverse square roots is nonnegative and decreases as squared separation increases. The three azimuthal trials and both packs use nonnegative weights. The integrable coincident-loop singularity in the continuous averages can be treated by approach from positive gap. This justifies using the far edge of each gap cell for the lower overlap.

By symmetry take $h\le g$. Use closed cells of side $1/200$ mm with lower corner $(i,j)/200$, $0\le i\le j<190$, $i+j\le190$, $i+j+2\ge140$. The 4,385 cells cover the slab, including boundary points. Intersect the sum interval with $[0.70,0.95]$. For each cell let $d_+,p_+$ be upper bounds on $C_0(2h),C_0(2g)$, and $m_-,m_+$ bounds on $M$. Choose a rational $q$ close to $\sqrt{d_+/p_+}$, at least one. Any positive choice is valid. Use

$$
Q_+=d_++q^2p_+-2qm_-,\quad
 a_- = b_-((i+1)/200)+q b_-((j+1)/200).
$$

Then $(a_-^2/(U_++t\Lambda_b)-Q_+)/(4qm_+)$ is a screening lower bound when its numerator is positive, as checked by the positive minima. For the necessary mean replace the denominator inside (3) by $Q_++4qm_+s_*$. For (5) use the upper curl norms and the lower overlap after subtraction. The uniform refinement uses the analogous difference bound from $C_{-1}$ and a separate positive $q$. In the convex endpoint test multiply by the **upper** $U_++t\Lambda$ throughout. The positive endpoint margins then cover the full interval.

### Calibration sensitivity and verification scope

For a fixed film, the variational bound from (1) implies $0\le D\le P^{-1}$ in source space. Thus $|D(a,b)|\le\|a\|_*\|b\|_*$ with $\|a\|_*^2=\langle a,P^{-1}a\rangle$. For perturbations within the family of coaxial turns on opposite sides of the film, the bare mutual is the same magnetic inner product of their fields at the intervening plane, by linearity of (4). The norm ratio $\|d\|_*\|p\|_*/M$ is below 1.35 by the gap check. If each source has error at most 1% in its own norm, both the bare mutual and the real shielding numerator change by at most $\eta M$, $\eta=1.35(2\cdot0.01+0.01^2)$. A true absolute fraction at most 0.02 then implies a nominal one at most $0.02(1+\eta)+\eta=0.0476777$. This is one sufficient error allocation, conditional on the nominal gaps. The source errors and true bare reference have not been independently measured here.

For SI conversions use exact $h_{\rm P},e,k_B$, $\Phi_0=h_{\rm P}/(2e)$ and an input enclosure $[1.2566370,1.2566372]10^{-6}$ H/m for $\mu_0$ around the [CODATA value](https://physics.nist.gov/cuu/pdf/wall_2022.pdf). The code checks its enclosure of $\pi$ by the Machin identity and alternating sums. It separately tests the Bessel energy, geometry, gap coverage and numerical claims. Eight changes of input or coverage must each trigger the designated failure. The output is deterministic. It does not authenticate the source files, test instrumental systematics, prove the London constitutive law for nickelates or establish chemical causality.
