# PC-6544 · Can compression reproduce the bulk pressure state in a trilayer film?

**Partial result for submission #4453, revision 1.** The available data do not establish ambient-pressure superconductivity in a phase-pure epitaxial $`\mathrm{La}_4\mathrm{Ni}_3\mathrm{O}_{10}`$ or La/Pr trilayer film. We test a specific strategy for choosing experiments. Match the bulk planar compression, seek the rotation-free $I4/mmm$ structure, and compare the near-Fermi molecular bands with a pressure calculation. These are design criteria. Superconductivity could occur by another route.

The comparisons use different benchmarks. Puphal's 17.2 and 18.9 GPa transport observations motivate a room-temperature **geometric** screen. Jiang's films and relaxed structures test **distortions** at selected strains. Zhao and Botana's **electronic** comparison uses 30 GPa and idealized ±3% calculations. No calculation here equates those pressures or assigns all three measurements to a single sample.

## 1. Three distinct results at M

| Question | Result under the assumptions below |
|---|---|
| How far apart are the three-level means in Fig. 4b and 4a? | At least $827/2196 \simeq 0.3765938069$ eV, independent of the choice of direct hopping for a given spectrum. |
| Is the fitted adjacent-layer hopping larger at 30 GPa? | Yes throughout the stated reading boxes with $-0.12 \le d \le 0.12$ eV in each panel. The ordering can reverse with a 0.20 eV cap. |
| Can one move all three compressed-model levels to or above zero by redistributing the diagonal energies at fixed trace? | Uniform impossibility first fails at a symmetric cap of approximately **0.225378308 eV**. This threshold concerns the −3% box alone. |

### 1.1 Reading and inverting the three levels

Use Zhao and Botana, Fig. 4a–c, with energy zero set to **each panel's own Fermi level**. Put $x,y,z$ equal to the signed separations in pixels, Fermi row minus band row, for the lower even (bonding), upper even (antibonding) and odd (nominally nonbonding) levels at M. Set $L=x/s,\ U=y/s,\ N=z/s$ in eV. Use a common vertical scale $120\le s\le122$ pixels/eV within each panel, and allow each separation to vary continuously by ±4 pixels about the following readings.

| Panel | $x$ | $y$ | $z$ |
|---|---:|---:|---:|
| a, −3% | −28 | 202 | 64 |
| b, 30 GPa | 2 | 279 | 123 |
| c, +3% | 11 | 252 | 124 |

Treat the panel boxes independently. They are sensitivity ranges, without a probability interpretation. In particular the pressure interval for $L$ straddles zero. The plotted mean difference measures relative alignment within each calculation. Absolute potentials, work functions and changes of chemical potential cannot be read from it.

In the basis (outer 1, inner, outer 2) of effective $d_{z^2}$-like orbitals at M, assume equivalent outer layers and a real matrix in eV,

```math
H=\begin{pmatrix}
o&t&d\\
t&i&t\\
d&t&o
\end{pmatrix},\qquad t\ge0.
```

Choose the inner orbital's sign to make the two equal adjacent hoppings nonnegative. The signed **direct outer–outer hopping** $d=H_{13}$ is off diagonal in this basis. It enters with opposite signs on the outer parity diagonals. The odd vector $(1,0,-1)/\sqrt{2}$ has energy $N=o-d$. The even block in (symmetric outer, inner) has diagonals $Q=o+d=N+2d$ and $i$, with coupling $`\sqrt{2}\,t`$. Its trace and determinant give

```math
o=N+d,\qquad i=L+U-Q,\qquad
t^2=\frac{(Q-L)(U-Q)}{2},\qquad
T=2o+i=L+U+N,\qquad \mu=T/3.
```

Here $\mu$ denotes the three-level mean. A spectrum does not determine $d$. For each trial $d$ we **refit** $o,i,t$ using these formulas and check $`L<Q<U`$ and $`L<N<U`$. Changing $d$ in this inversion differs from varying an entry of a single fixed fitted matrix. The bounds on $d$ are hypotheses for sensitivity tests. Outer exchange symmetry allows direct hopping. The odd state's zero inner weight does not require $d=0$.

Fig. 4 displays $I4/mmm$ bands resolved by orbital and inner/outer character. Zhao and Botana discuss the molecular triplet, an odd state without inner weight, and the loss of the $\gamma$ pocket under compression. These motivate the assignments. The structural discussion starting from $Bmab$ and the $I4/mmm$ band panels must be distinguished. Assigning three plotted branches to a closed, energy-independent matrix assumes that mixing with other states is negligible or absorbed into effective parameters near M. Ni $e_g$–O $p$ hybridization and mixed $d_{x^2-y^2}$ and $d_{z^2}$ character on other sheets make this a substantive assumption. Symmetry can separate opposite parities but cannot isolate three bands from all same-symmetry states. Hybridization can also generate effective outer–outer coupling. Neither a bare hopping nor a measured bound on $d$ follows from the panel.

Remnant rotations in a film can fold bands and change their orbital mixing. A substrate or inequivalent interfaces can break outer exchange. The assignment, Fermi reference and matrix would need checking in the actual distorted structure, for example with layer-resolved bands unfolded to a common zone. No hopping bound here is a measurement on Jiang's films.

### 1.2 Why the bounds hold on continuous boxes

Write $w=1/s$ and take the rectangle in $(x,y,z,w,d)$ with $w\in[1/122,1/120]$ and $d\in[-D,D]$. The quantities

```math
A=w(z-x)+2d,\qquad C=w(y-z)-2d,\qquad
T=w(x+y+z),\qquad B=T+2d
```

are affine in each coordinate separately. Repeated linear interpolation therefore writes them **simultaneously** as convex combinations of their vertex values with the same weights $\lambda_j$. In particular strict positivity of $A,C$ at every vertex extends to the entire rectangle. The same reasoning handles the level ordering and all affine sign checks below. On this domain Cauchy–Schwarz gives

```math
t=\sqrt{AC/2}\ \ge \sum_j \lambda_j\sqrt{A_j C_j/2}.
```

Thus a lower bound on $t$ or on a nonnegative multiple of $t$ plus a multi-affine expression follows from the vertices. For an **upper** bound use $AC\le (A+C)^2/4$, hence $t\le (U-L)/(2\sqrt{2})$. Taking only the largest vertex hopping could miss an interior maximum.

The verifier gives the following outward enclosures in eV. The mean column uses only the signed pixel and scale intervals. The hopping column uses $D=0.12$ eV.

| Panel | $\mu$ | $t$ |
|---|---:|---:|
| −3% | [0.617486, 0.694445] | [0.554523, 0.701215] |
| 30 GPa | [1.071038, 1.155556] | [0.721861, 0.839690] |
| +3% | [1.024590, 1.108334] | [0.632509, 0.733624] |

The minimum pressure-minus-compressed mean is $392/(3\cdot122)-250/(3\cdot120)=827/2196$ eV. In particular it exceeds **0.37659 eV**. The tensile mean exceeds the compressed one by more than 0.330 eV. For $D=0.12$ eV the pressure hopping exceeds the compressed hopping by more than **0.02064 eV**. This is a sufficient cap for the comparison. We do not locate its largest possible cap.

### 1.3 Direct counterexample at 0.20 eV

The reviewer's tuples are both admissible vertices for $D=0.20$ eV. Substitution gives

| $(x,y,z,s,d)$ | $Q$ (eV) | $t^2$ (eV²) | $t$ (eV, approx.) | $\mu$ (eV, approx.) |
|---|---:|---:|---:|---:|
| −3% $(-32,206,60,120,+0.20)$ | $9/10$ | $343/720$ | 0.690209308 | 0.650000000 |
| 30 GPa $(6,275,119,122,-0.20)$ | $351/610$ | $41088/93025$ | 0.664595906 | 1.092896175 |

Here $`343/720>41088/93025`$. The compressed hopping is **larger**, while the pressure mean stays higher. This uses independent signed hoppings in the two panels, as allowed by the boxes. `reversal()` checks membership, the exact squares and both orderings. Its negative control must reject the general pressure-hopping claim at 0.20 eV.

### 1.4 A different question about the compressed panel

Use the fitted −3% matrix only. Hold its energy zero fixed. Allow arbitrary real changes of the three layer diagonals, with no bound on their individual sizes. For the **fixed-trace** test their sum of changes is zero and $t,d$ stay fixed. Even allowing unequal new outer diagonals, can the new matrix be positive semidefinite (PSD), so its lowest M level reaches or exceeds that reference? This is a proxy for lifting the bonding level. It does not model charge neutrality, motion of the Fermi level, the rest of the dispersion or a pairing instability.

More generally let the new trace be $T'=T+3\Delta$ and adjacent hopping $t'=(1-r)t$, with $d$ fixed. We study a nonnegative mean lift $\Delta$ at $r=0$, or a fractional hopping cut $`0\le r<1`$ at $\Delta=0$. These are separate optimizations with diagonal redistribution allowed in both. For $v=(1,-1,1)$, positivity requires

```math
v^{\mathsf T}H'v=T'+2d-4t'\ge0.
```

Set $h=(T'+2d)/4$. Choose the new diagonals $(h-d,2h,h-d)$, whose sum is $T'$. The odd energy is $h-2d$ and the even block has diagonals $h,2h$ and determinant $2(h^2-t'^2)$. Thus **if** $h\ge 2d$ and $h\ge t'\ge0$, the matrix is PSD. Equality $h=t'$ is attainable. Symmetric outer diagonals already suffice.

The checker establishes $`B>0`$, $`t>2d`$ and $`T>6d`$ on the compressed box through $D=0.225378309$ eV using Section 1.2. These ensure the witness applies at either cost threshold and at the first loss of the fixed-trace obstruction. Where $`4t>B`$ the separate minimum costs are therefore

```math
\Delta_{\min}=(4t-B)/3,\qquad r_{\min}=1-B/(4t).
```

At the central −3% readings with $s=121,d=0$, they are about 0.222307 eV and 25.3210%. For a candidate uniform lower bound $\delta$ or $\rho$, test $`4t-B-3\delta>0`$ or $`4(1-\rho)t-B>0`$. Both margins obey the lower interpolation inequality in Section 1.2. In particular taking $\rho$ equal to the smallest vertex cut gives a nonnegative margin everywhere. This proves that the respective minima are obtained at vertices even for the ratio. The code squares only positive-sided comparisons. The two minima may use different vertices.

| $D$ (eV) | Minimum mean lift across the box (eV) | Minimum fractional cut across the box |
|---:|---:|---:|
| 0 | [0.183939450, 0.183939451] | [0.215556699, 0.215556700] |
| 0.12 | [0.112912837, 0.112912838] | [0.132198631, 0.132198632] |
| 0.20 | [0.031774940, 0.031774941] | [0.038453997, 0.038453998] |

The positive costs at 0.20 eV coexist with the reversal in Section 1.3. These costs concern reaching zero at M, a weaker target than reproducing all three pressure levels.

### 1.5 First loss of uniform fixed-trace impossibility

At $\Delta=r=0$ the obstruction is $`4t>B`$. Since $`B>0`$,

```math
16t^2-B^2=-8LU-(3Q-L-U)^2.
```

For fixed pixel and scale corners let $m=x+y-3z$. The obstructed interval satisfies $`(6sd-m)^2<-8xy`$. Each contains zero. The nearest positive and negative endpoint distances are $(\sqrt{-8xy}\pm m)/(6s)$. For every smaller symmetric cap, both $d$ endpoints at every corner obey the strict test. Section 1.2 then covers every point. The first endpoint over all 16 pixel/scale corners and both signs is positive at $(-24,198,68,122)$,

```math
D_*=\frac{\sqrt{38016}-30}{732}\ \mathrm{eV}
\in [0.2253783083487,0.2253783083488]\ \mathrm{eV}.
```

At $`d=D_*`$, $`h=t>2d`$, so the displayed diagonal witness is PSD with a zero eigenvalue. Any larger cap includes this feasible point. The threshold **0.225378308 eV is rounded**. The verifier also checks strict failure of feasibility at the literal 0.225378308 eV cap and a feasible point at 0.225378309 eV. This is the first **existence** of a PSD redistribution somewhere in the compressed box. It neither closes the inter-panel mean gap nor guarantees feasibility throughout the box.

## 2. What the structures and the quartic ratio establish

### 2.1 Film observations and the choice of target

Jiang et al., Figs. 2–5 and Supplementary Note 4, find no resolved density-wave transition on LAO (about −1.5%) and SLAO (about −2.3%) and no superconducting transition in the tested SLAO oxygen series. Out-of-plane tilts are suppressed under compression. The diffraction signal for in-plane rotations weakens across the sampled substrates and falls below detection on SLAO in the reported rod scan. Ptychography still detects inner-layer oxygen incoherence attributed to in-plane rotations about $c$. Together these observations motivate an $I4/mcm$-like description with remnant inner-layer rotation. A missing diffraction peak alone would not establish complete removal.

The proposed **high-symmetry pressure match** asks for removal of both the apical tilt and the in-plane rotations, and for pressure-like band alignment. Puphal et al. explicitly leave open superconductivity in intermediate orthorhombic $Bmab$ with reduced, finite buckling. Buckling need not be the same distortion as the inner-layer rotation. The available comparisons establish neither criterion as necessary or sufficient for superconductivity. They also give no critical strain for rotation removal.

### 2.2 Relaxed energies and what can be assigned to a mode

Use the following state assignment from Jiang Fig. 5 and the supplied Fig. S19 transcription. “Tilt” here means an out-of-plane distortion that bends the apical Ni–O–Ni bond. “Rotation” means an in-plane rotation about $c$.

| Label | Structure | Distortions allowed in the comparison |
|---|---|---|
| $P$ | $P2_1/a$ | tilt and rotation |
| $B$ | $Bmab$ | tilt |
| $R$ | $I4/mcm$ | rotation |
| $H$ | $I4/mmm$ | neither |

At each imposed strain $\epsilon$, take the S19B ordinate in meV on the **same plotted energy basis** for all four relaxed states. We set $P$ to zero at each strain. In the local figure coordinates the central difference is

```math
E_j-E_k=175\,\frac{y_j-y_k}{248.3639-37.3873}\ \mathrm{meV}
```

per common plotted reference amount. This convention uses the relative energies as transcribed, with no extra factors for the different conventional cells. It assumes the plot compares the same amount of material at all strains. Explicitly, if one plot unit represents $n$ formula units of $`\mathrm{La}_4\mathrm{Ni}_3\mathrm{O}_{10}`$, divide **each** energy difference and energy allowance by $n$ for meV per formula unit. An equivalent normalization used below is to divide all differences by the zero-strain $R-P$ gap, which cancels any common $n$. No specific cell multiplicity or absolute per-Ni energy is inferred from the stored coordinates. With raw cell totals one would first have to divide each by its own formula-unit count. A common plot scale is essential.

Jiang's nonmagnetic structural calculations fix the in-plane constants and relax the out-of-plane constant and internal coordinates. The following are differences between relaxed structures at the same strain, in plotted meV, rounded to nearest. A letter in a difference denotes its energy.

| Strain | $B-P$ | $R-P$ | $H-P$ | $H-B$ | $H-R$ | $H+P-B-R$ |
|---:|---:|---:|---:|---:|---:|---:|
| −2% | 106.669 | 39.564 | 175.749 | 69.081 | 136.185 | 29.517 |
| 0% | 50.586 | 71.613 | 139.639 | 89.053 | 68.026 | 17.439 |
| +2% | 31.944 | 134.571 | 180.026 | 148.082 | 45.455 | 13.511 |

Allow independent ±0.05 local units on plotted positions and ticks. Differences are linear in the positions divided by a positive tick span. As each coordinate varies separately these expressions are affine or linear fractional with no interior strict extremum. Vertex bounds give positive differences in all six columns at these three strains. This statement uses coordinate uncertainty alone. It does not cover arbitrary DFT errors.

The comparison closest to **removing the residual rotation once the tilt is suppressed** is $H-R$. It is [136.037912, 136.332908] at −2% and [67.910512, 68.140894] at zero strain. Allowing rotation in this pair lowers the calculated relaxed energy at each sampled strain. Even here assigning the whole difference to inner rotation assumes that it dominates the relaxation and that the rotation pattern corresponds to the observed layer selectivity. A relaxed energy difference is neither a barrier nor a rotation amplitude. The positive $H+P-B-R=(H-R)-(B-P)$ also shows why an additive energy for two independent modes would be inadequate for these numbers.

### 2.3 A conditional quartic metric for the apical bend

The gap $`G_\epsilon=E_R-E_P`$ compares **two states allowing rotation**. It describes the energy gained on relaxing into the lower-symmetry state that also allows tilt. Associate the S19A apical angle with the tilted branch and use $`q_\epsilon=180^\circ-\theta_\epsilon`$ as its bend amplitude. This association, and a common proportionality between the bend and the magnitude of a signed tilt coordinate at the two strains, are modeling assumptions. A rotation about $c$ need not bend an apical bond at all.

Define $`K_\epsilon=G_\epsilon/q_\epsilon^4`$ in plotted meV per degree to the fourth power. Equivalently use the dimensionless normalization

```math
\frac{K_\epsilon}{K_0}
=\frac{G_\epsilon}{G_0}\left(\frac{q_0}{q_\epsilon}\right)^4.
```

One motivation is a single effective even potential after minimizing all other coordinates,

```math
F_\epsilon(q)-F_\epsilon(0)=-a_\epsilon q^2+b_\epsilon q^4,\qquad a_\epsilon,b_\epsilon>0 .
```

Suppose that the constrained value at $q=0$ represents $R$, the nonzero minimum represents $P$, and the same branch, sign symmetry and quartic truncation are valid at both strains. Stationarity gives $`a_\epsilon=2b_\epsilon q_\epsilon^2`$, hence $`G_\epsilon=b_\epsilon q_\epsilon^4`$. With a convention $+\beta q^4/4$, the corresponding coefficient is $\beta=4K$. Relaxation of the in-plane rotation can renormalize $K$. Different branches, changing mode composition, strain-dependent angle conversion or higher powers would prevent this identification. The metric remains a defined ratio under the data assignment alone.

There is a simple ambiguity even in a two-mode model. Let $\phi$ be the inner rotation angle. If the four energies come from minimizing $V_\epsilon(q,\phi)$ with either coordinate free or constrained to zero, replacing it by $`V_\epsilon(q,\phi/c_\epsilon)`$ for any $`c_\epsilon>0`$ preserves those minima in energy and the fitted apical bend, but rescales every free equilibrium rotation by $c_\epsilon$. The energy data and bend alone cannot determine even the trend in the rotation amplitude. The experimental trend comes from the structural probes. Constrained scans of both coordinates and a layer-resolved rotation measurement would test the coupling.

For S19A the central angles at integer strains −3% through +3% are 174.478°, 169.436°, 166.487°, 163.439°, 160.796°, 158.405° and 155.881°. Use $\theta=155+20(y-27.1096)/(260.1512-27.1096)$ in degrees. Propagating the same ±0.05 coordinate and tick allowance as above gives

| Strain | $q$ (degrees) | $G$ (plotted meV) |
|---|---:|---:|
| −2% | [10.555351, 10.572516] | [39.462273, 39.665675] |
| 0% | [16.552735, 16.569900] | [71.496378, 71.730162] |

Let subscripts $m,0$ denote −2% and 0%. Superscripts $-,+$ denote lower and upper endpoints. For an additional error allowance $e$ per state in plotted meV and $u$ per bend in degrees, use

```math
\frac{K_m}{K_0}\ \ge\
\frac{G_m^- - 2e}{G_0^+ + 2e}
\left(\frac{q_0^- - u}{q_m^+ + u}\right)^4 .
```

Each difference has two state errors. All lower inputs stay positive. Using unrounded enclosures, the right side is about 3.10717 for $(e,u)=(0,0.1)$ and 1.17598 for $(5,1)$. Thus the ratio exceeds **3.10** and **1.17**, respectively. These sensitivity tests exclude a constant effective coefficient under the stated assumptions. They give no bound on the rotational stiffness of a −3% film.

## 3. A square-equivalent strain screen

### 3.1 Pressure brackets and interpolation

Puphal et al. report first observed zero resistance at 17.2 and 18.9 GPa in runs 4 and 5 under enhanced in-plane compression. Use the corresponding pressure environment's room-temperature diffraction series in Fig. 4e as a proxy at those pressures. For the normalized in-plane area $f=A/A_{\rm ref}$ the local figure calibration is

```math
p=20\frac{x-344.402}{472.652-344.402}\ \mathrm{GPa},\qquad
f=1-0.08\frac{y-174.828}{226.277-174.828}.
```

Use the plotted area bars and perturb each position and calibration tick by ±0.05 local coordinate units. The denominators remain positive. As for S19, each separate coordinate is monotone or constant with the others fixed. Using all endpoint choices gives

| Pressure row (GPa) | Normalized area with bar |
|---:|---:|
| [16.684600, 16.715790] | [0.937993, 0.940874] |
| [18.484678, 18.515868] | [0.934754, 0.937077] |
| [20.584028, 20.616153] | [0.930156, 0.933640] |

Both transport pressures are strictly bracketed even after the coordinate allowances. We **assume nonincreasing normalized area between successive rows**, with no intervening rebound or undershoot. The measured ordering alone cannot prove that interpolation assumption. At a bracketed pressure take the lower area bound of the right row and the upper bound of the left row. Every monotone interpolation satisfies these bounds. No straight-line fit or extrapolation is needed.

### 3.2 Reference choices and interpretation

Treat the low-pressure normalization as a proxy for an unstrained room-temperature plane. Replace the plane by a square of equal area per in-plane pseudocubic repeat. This discards in-plane anisotropy and shear. With the same reference $a_0$ for both the initial and compressed square,

```math
a_{\rm eq}=a_0\sqrt f,\qquad
\epsilon_{\rm eq}=100(\sqrt f-1)\ \%.
```

The percent change is **linear strain**, whereas the relative area change is $100(f-1)$ percent. Two assumed reference lengths illustrate the absolute-scale dependence. Use the nominal film comparison value 3.845 Å or $\sqrt{5.4047\times5.45129/2}\simeq3.838137$ Å from Puphal's ambient monoclinic $ab$ plane. The latter counts two in-plane repeats, consistent with comparing $ab$ and $2a_{\rm tet}^2$ in Fig. 4e. Treat both references as fixed. A change of reference for quoting film mismatch requires recomputing that mismatch too.

| Transport pressure | $f$ | $\epsilon_{\rm eq}$ (%) | $a_{\rm eq}$ (Å), 3.845 Å basis | $a_{\rm eq}$ (Å), monoclinic basis |
|---|---|---|---|---|
| 17.2 GPa | [0.934754, 0.940874] | [−3.317282, −3.001366] | [3.717450, 3.729598] | [3.710814, 3.722941] |
| 18.9 GPa | [0.930156, 0.937077] | [−3.555361, −3.197297] | [3.708296, 3.722064] | [3.701677, 3.715421] |

These outward endpoints use the unrounded area bounds. The combined scale is roughly **−3.6% to −3.0%** or about **3.702–3.730 Å** across the two references. This is a geometric screen. The pressures are from transport, the areas from room-temperature structural data, and the coordinate allowances do not cover thermal contraction, pressure calibration, sample differences or changes of the reference lattice with oxygen content.

Puphal et al. estimate a diagonal pressure tensor of roughly $p_0(1.04,1.04,0.92)$ in the 15–20 GPa range. The normal component remains substantial. A free-surface epitaxial film under imposed in-plane strain can relax along $c$ and has a very different normal stress. Matching area does not reproduce the pressure tensor, interlayer spacing, bond geometry, phase boundaries or electronic state.

### 3.3 A nominal match already has an adverse experimental example

With the 3.845 Å convention, $`100(a_{\rm sub}/a_0-1)`$ gives about −1.51% for 3.787 Å (LAO), −2.31% for 3.756 Å (SLAO) and −3.25% for a 3.720 Å YAO proxy. SLAO is outside both pressure brackets on either absolute scale. The nominal YAO proxy lies inside the 17.2 GPa bracket on the 3.845 Å scale.

**Jiang Supplementary Note 5 and Fig. S16** report YAO at nominal **−3.2%** compression with strain relaxation, poor phase purity and insulating transport. The nominal mismatch is already in the proposed range. The difference between the quoted label and the proxy calculation reflects the use of nominal lattice inputs. This is adverse evidence for achieving the proposed state by substrate choice alone. There is no basis for treating the YAO specimen as a coherent, phase-pure trilayer uniformly carrying −3.2% strain, or for concluding what such a specimen would do.

## 4. Experimental decision and provenance

An experiment pursuing the high-symmetry match would first have to demonstrate coherent in-plane strain and phase purity at the measurement thickness, including exclusion of conducting intergrowths. Measure the actual lattice constants and oxygen content, check inner and outer rotations separately, and compare the distorted film's electronic structure with pressure using a consistent reference. Test for zero resistance in four-terminal transport and an independent superconducting response, such as diamagnetic screening attributable to the same trilayer film with substrate controls. A transition in a buckled phase would be informative even if it failed the chosen structural match. No oxygen interval or La/Pr fraction is established.

The numerical inputs are the supplied transcriptions in `verify_all.py`. The following versions and figure locations identify the original sources. The source package contains archived extracts and a prior landmark audit, without the PDFs. The revision checks the computations conditional on those readings and the review's S16 description. It does not independently authenticate figure labels, energy multiplicity, orbital identity or experimental attribution.

- [Zhao and Botana, arXiv:2412.04391v4](https://arxiv.org/abs/2412.04391v4), trilayer discussion and Fig. 4a–f.
- [Jiang et al., arXiv:2606.20941v1](https://arxiv.org/abs/2606.20941v1), Figs. 2–5, first-principles methods, Supplementary Notes 4, 5 and 7, Figs. S16 and S19.
- [Puphal et al., arXiv:2610.38959v1](https://arxiv.org/abs/2610.38959v1), Figs. 2–4, high-pressure structures and discussion.

See [README.md](README.md) for reproduction and [verification_output.txt](verification_output.txt) for the checked intervals and failing controls.
