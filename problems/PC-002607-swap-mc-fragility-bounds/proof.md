# PC-2607 · How fragile is SWAP in the measured low-temperature window?

**Partial result.** In the 2D soft-particle data the SWAP curve steepens only modestly across the fitted crossover. From $T=0.035$ to $0.025$, its normalized fragility is **at most $5/8$** of ordinary Monte Carlo (MC) at matched relaxation times, even allowing independent errors of 0.05 decades. At the **same temperatures**, ordinary MC is unmeasured. For SWAP to equal or exceed its slope there, ordinary MC would have to lose **over 22.6%** of its effective activation energy somewhere between $0.112$ and $0.025$, with a reference time of 100 steps. This necessary condition is sharp.

The 3D hard-sphere data show substantial steepening within SWAP, with much weaker evidence for an excess over MC. In a separate test, forbidding one direction of translation per particle reduces normalized fragility at matched plotted times. A 3D bound for this reduction needs only four markers and monotonicity.

These are reanalyses of published simulations. I did not generate new trajectories, independently establish equilibration, or establish the globally lowest accessible temperature. All error allowances below are deterministic sensitivity tests, with no assumed independence in the statistical sense. They are not confidence intervals. The proofs concern finite windows and the stated data or hypotheses.

## What the comparisons measure

[Berthier, Biroli, Bouchaud and Tarjus, §III C and Figs. 2–3](https://arxiv.org/abs/1805.12378v2) discuss a steep rise after a delayed onset of collective barriers and emphasize the potentially enormous times required. [Biroli and Bouchaud, around Fig. 4](https://arxiv.org/abs/2208.05866v1) and [Bouchaud, §3.2 and outlook](https://arxiv.org/abs/2402.01883v2) also suggest decreasing fragility under added constraints. I use their mode-coupling crossover interpretation provisionally. A power-law fit gives no exact onset.

Write $`y=\log_{10}\tau_\alpha`$ in the paper's clock, $x=1/T$ for soft particles and $x=\phi$ for hard particles. For $`a<b`$ define

```math
 D=\frac{y(b)-y(a)}{b-a},\qquad m=bD.
```

Thus $m$ is the finite-window analogue of the Angell slope against $T_{\rm end}/T$ or $\phi/\phi_{\rm end}$. It measures decades per unit normalized abscissa. $D$ uses the original abscissa. Neither requires fitting a singularity. Dependence on the choice of coordinate matters, especially for hard spheres.

* At common states, $`D_S>D_M`$ means that $`\log_{10}(\tau_M/\tau_S)`$ shrinks. Subscripts $S,M$ denote SWAP and ordinary MC. This is the direct catch-up test.
* At common log times $`l<h`$, let $`s_0,s_1`$ and $`u_0,u_1`$ be their inverse images on S and M. Then

```math
  R_D=\frac{D_S}{D_M}=\frac{u_1-u_0}{s_1-s_0},\qquad
  R_m=\frac{m_S}{m_M}=\frac{1-u_0/u_1}{1-s_0/s_1}.
```

  Both ratios increase with $`u_1,s_0`$ and decrease with $`u_0,s_1`$. The states generally differ. Matching assumes comparable clocks. A constant time rescaling leaves a fixed-state slope unchanged but can shift a matched-time window.
* Comparing the last slopes of two independently terminated curves follows the visual comparison in the 2019 paper. Their time ranges can differ too.

## 1. Two dimensions give a direct sub-crossover SWAP window

[Shiraishi and Berthier, §§II–III, Fig. 2](https://arxiv.org/abs/2409.13369v2) use $N=1000$ continuously polydisperse nonadditive repulsive particles at number density one. They equilibrate with SWAP, use swap probability 0.2 or zero for the dynamics, and count $N$ attempts per step. The threshold is $`F_s(q,\tau_\alpha)=e^{-1}`$, with cage-relative motion in 2D. Their §III B gives $`T^*_S=0.036,0.055`$ and $`T^*_M=0.144,0.107`$ in 2D, 3D respectively, with limited fit quality. The 3D SWAP series stops at **0.056**, leaving no point below 0.055. In 2D all four rows below the line at 0.036 are usable.

| $T_S$ | $y_S$ | $T_M$ | $y_M$ |
|---:|---:|---:|---:|
|0.060|5.06775|0.150|6.03867|
|0.040|6.25624|0.140|6.58845|
|0.035|6.75559|0.130|7.29537|
|0.030|7.46167|0.125|7.72239|
|0.027|8.01763|0.120|8.16623|
|0.025|8.49874|0.117|8.43302|
| | |0.115|8.63471|
| | |0.112|8.97989|

The columns are independent series. The verifier retains additional markers and uses unrounded rational calibrations.

**Steepening within SWAP.** Unweighted least-squares slopes against $1/T$ are 0.142470 on the seven points from 0.060 through 0.040 and 0.151994 on the four colder points. The increase is 6.68%. The corresponding seven-point cold MC fit from 0.140 through 0.112 gives 1.332865. The SWAP increase alone is delicate. Each fitted slope is linear in $y_i$ with weights $`(x_i-\bar x)/\sum_j(x_j-\bar x)^2`$. For disjoint fits the largest possible change in their difference under $|\delta y_i|\le e$ is exactly $e$ times the sum of both weight 1-norms, by choosing signs. Here the norms are 0.309090 and 0.207366. Just 0.018441 decades per point can erase the increase.

**An interpolation-free comparison.** Suppose the MC response is continuous and strictly increasing over the comparison range. Take any two cold S markers, allowing all ordinates to move by at most $e$. An M ordinate more than $2e$ below the first S ordinate forces $u_0$ to its right. An M ordinate more than $2e$ above the second forces $u_1$ to its left. Substitute the closest such outer brackets into the two ratios. For the full window and $e=0.05$ these are $1/0.140$ and $1/0.115$. Consequently

```math
 R_D\le\frac{1/0.115-1/0.140}{1/0.025-1/0.035}=\frac{25}{184},
 \qquad R_m\le \frac{1-0.115/0.140}{1-0.025/0.035}=\frac58.
```

These are suprema already for the central data. The two levels lie in distinct gaps between MC markers, so one may put their crossings arbitrarily near the respective outer ends and join the vertices by increasing line segments. Even $e=0.10$ gives $R_m\le0.88667$ using 0.150 and 0.112. All six cold pairs are shown to avoid selection by slope.

| S temperatures | upper $R_D$ | upper $R_m$ | $R_m$ by linear interpolation |
|---|---:|---:|---:|
|.035 to .030|.1800|.7500|.4833|
|.035 to .027|.1407|.6250|.5050|
|.035 to .025|.1359|.6250|.5386|
|.030 to .027|.1731|.7693|.4982|
|.030 to .025|.1506|.6924|.5468|
|.027 to .025|.2348|1.0800|.5869|

Upper columns use $e=0.05$ with upward rounding. The very last pair alone leaves the sign of the normalized excess open. If $`T^*_S`$ is only 0.032, the .030 to .025 row still applies. The .035 to .027 bound uses no MC data colder than .120.

**Two other alignments.** The fitted crossover ratio in §III B is four. The measured 0.035 to 0.030 and 0.140 to 0.120 windows therefore match in $`T^*/T`$. Their reduced slope ratio is 0.44751, at most 0.54547 with $e=0.05$, by adding $2e$ to the S rise and subtracting it from the M rise. This alignment is sensitive to the choice of crossover. For instance the discussion of 2D susceptibility in the same paper uses 0.120 for MC. At actual common temperatures the log speedup **increases** by 1.782 decades from 0.140 to 0.115 in 2D and 2.019 from 0.110 to 0.090 in 3D. These common windows are above the SWAP crossovers.

## 2. A sharp test for the missing ordinary curve

Set $x_0=1/0.112,\ a=1/0.035,\ b=1/0.025$. The observed full-window S slope is $d=0.152526$. For a **fixed** MC reference time $10^c$, define

```math
 A(x)=\frac{y_M(x)-c}{x},\qquad
 r=\inf_{x_0\le u\le v\le b}\frac{A(v)}{A(u)} .
```

Here $\ln(10)A$ is an effective activation energy in the simulation units. This quantity differs from the running differential slope. Assume $`A>0`$. The quantity $1-r$ is its largest fractional fall from any earlier value, interpreted as a supremum.

**Proposition.** Given $`A(x_0)\ge L>0`$ and $`0<D_S[a,b]\le d_+<L`$, the possibility $`D_M[a,b]\le D_S[a,b]`$ requires

```math
 r\le r_{\max}=\frac ab+\left(1-\frac ab\right)\frac{d_+}{L}.
```

In particular, if $A$ is nondecreasing then $D_M[a,b]\ge L$.

**Proof.** If $r\le a/b$ the first assertion holds. Otherwise let $P=\max(A(x_0),A(a))$. Since $A(b)\ge rP$,

```math
 (b-a)D_M=bA(b)-aA(a)\ge (br-a)P\ge (br-a)L.
```

Rearrangement proves both statements. For sharpness take $A=L$ up to $a$, then $`y_M(x)=c+aL+d_+(x-a)`$. The activation decreases thereafter as $`d_++a(L-d_+)/x`$, attaining exactly $r_{\max}$ times its initial value at $b$. With the S endpoints realizing the upper rise, the secants tie. A slightly smaller positive terminal slope allows strict catch-up. The opposite ordering is realized by continuing $A=L$. Both MC curves increase throughout and stay slower than the measured S tail since the MC anchor already exceeds its last ordinate. This proves non-identifiability under a monotone time alone. $\square$

For ordinate allowance $e$ use $`L=(y_M(x_0)-e-c)/x_0`$ and $`d_+=(y_S(b)-y_S(a)+2e)/(b-a)`$. The extremal shifts can be made simultaneously.

| $e$ | $c$ | $L$ | $d_+$ | maximum retention for catch-up | minimum log-speedup growth if $A$ never falls |
|---:|---:|---:|---:|---:|---:|
|0|2|.78175|.15253|.77003|7.1911|
|.05|2|.77615|.16128|.77365|7.0271|
|.05|3|.66415|.16128|.78367|5.7471|
|.10|3|.65855|.17003|.78805|5.5831|

The last column is $(b-a)(L-d_+)$ in decades. For $e=.05,c=2$, nondecreasing activation implies $`D_S/D_M\le0.20780`$ and a log speedup at $b$ of at least $`c+bL-y_S(b)-e>24.49`$. These are conditional implications, not time measurements. Replacing the anchor by the measured 0.120 point gives $r_{\max}=.77707$ for the same $e,c$. The reference clocks are sensitivity choices. A temperature-dependent prefactor need not obey this interpretation.

### Consequence for the illustrative 2019 equations

The same bound also tests a specific model **without assuming monotonicity of the effective MC activation**. In [Eqs. (3)–(4) of Berthier et al.](https://doi.org/10.1063/1.5086509), write $H=xB_\infty/\ln 10$, $`Y_i=y_i-c_i`$ and $`k>0`$ for their exponent times $\ln 10$. With constant kinetic coefficients $K_i$ and clocks, the equations read

```math
 Y_i=H(1-K_i e^{-kY_i}).
```

Assume the MC equation with $K_M\ge0$ at $x_0$ and the positive upper SWAP branch with $K_S\ge1$ at $a,b$. The latter is the regime with a lost positive solution at sufficiently small $H$. For $`0\le K_S<1`$ continuity gives a positive solution for every $`H>0`$.

For $K_S\ge1$, $`Y_S/H\le1-e^{-kY_S}<kY_S`$, hence $`kH>1`$. On the upper branch, $z=k(H-Y_S)\le1$ since the concave right side minus $Y_S$ has nonpositive derivative at its last root. Away from a double root implicit differentiation gives

```math
 \frac{dY_S}{dH}=\frac{1-z/(kH)}{1-z}\ \ge\ 1.
```

The branch persists for larger $H$, since increasing $H$ makes the residual positive at the old root and it still tends to minus infinity at large $Y_S$. The bound extends to a fold by continuity, equivalently by inverting $`H=Y_S/(1-K_S e^{-kY_S})`$ on its increasing side. Thus $`H(b)-H(a)\le y_S(b)-y_S(a)`$ for the observed positive rise. Also $`H(x_0)\ge y_M(x_0)-c_M`$.

Apply the proposition's inequality to $H/x=B_\infty/\ln 10$ in place of $A$. With $c_M=2,e=.05$ the frozen-environment barrier itself would have to lose over 22.6% somewhere, even though its growth is meant to drive activation. **The simultaneous assumptions of a nondecreasing frozen barrier, the stated clock, and this fixed-coefficient upper branch throughout the cold window are incompatible with these points.** The numerical crossover may precede the onset of such a branch. The authors present the equations as illustrative. Nothing here excludes other barrier laws or eventual catch-up.

In fact, equality of leading divergent barriers alone does not imply catch-up on any prescribed window. For example, in a diverging increasing parameter $`h>1`$, $`y_M=h,\ y_S=h-\sqrt h`$ have ratio tending to one while the gap grows. Even requiring the gap to vanish ultimately leaves its sign of change on a finite window free. After the measured range one can continue the slower log time upward and let any positive gap decay exponentially to zero, keeping both log times increasing.

## 3. Rechecking the 3D hard-sphere hint

In [Berthier et al., Fig. 2 bottom](https://arxiv.org/abs/1805.12378v2) the drawn SWAP crossover maps to $\phi=0.641997$. Both high-swap series have three markers beyond it, at $0.643462,0.647998,0.652594$. Their log times are respectively $(6.58067,7.10434,7.83866)$ at $p=.2$ and $(6.18538,6.69898,7.35683)$ at $p=.8$. Ordinary MC stops at 0.608600. Its last three points are $(.604425,7.00625),(.606513,7.26161),(.608600,7.54582)$.

| swap probability | $D$, preceding two steps | $D$, final two steps | $D$, last step only | $D$, common $y=6.6$ to $7.3$ |
|---:|---:|---:|---:|---:|
|0|134.68|129.25|136.16|130.26|
|.2|77.38|137.76|159.77|125.15|
|.8|78.25|128.28|143.13|137.98|

The preceding interval ends where the final two steps begin. It straddles the drawn crossover for SWAP. The last column linearly interpolates $y$ against $\phi$ on each series within a common range spanned by the three tails. One duplicate MC abscissa at .600291 is represented by the mean log time 6.44939. It does not affect either final slope.

The robust feature is the rise **within** SWAP. The final two-step slopes are 1.78 and 1.64 times the preceding slopes. With per-marker tolerances $|\delta\phi|\le.00003,\ |\delta y|\le.02$ the lower ratios are still 1.64 and 1.50 or greater. For a rise $V$ over width $W$, divide $V-2e_y$ by $W+2e_x$ for a lower slope bound and reverse both signs for an upper bound. The shared marker can be moved in the same adverse direction for both slopes.

By contrast the last-step excess over MC is 17.3% at .2 and 5.1% at .8. With fixed abscissas an ordinate error of

```math
 e_{\rm tie}=\frac{D_S-D_M}{2/W_S+2/W_M}
```

suffices to tie those independent slopes, by decreasing one rise and increasing the other. This is just 0.01695 and 0.00501 decades respectively, rounded up. For two steps the excesses are +6.6% and −0.75%. At matched times the normalized ratios are 1.028 and 1.139. None of these is a same-density measurement of catch-up. A crossover moved above .643462 would further shorten the usable interval.

## 4. A separate test of added constraints

[Gavazzoni, Brito and Wyart, Fig. 2(a,e) and Appendices A–B](https://arxiv.org/abs/2308.00196v4), cited in [Bouchaud, §3.2, ref. 46](https://arxiv.org/abs/2402.01883v2), provide the additional experiment. Fix $f_R=1$, so no particle may swap. Compare $f_P=0$ (M) to $f_P=1$ (C), which forbids motion along one particle-specific random direction for every particle. The authors use SWAP preparation, then the selected rule, with a split-run equilibration check. They simulate 484 disks or 512 spheres and fit stretched exponentials to a neighbor-relative correlation in 2D or a self-scattering function in 3D. I retain each panel's own clock and observable. No horizontal cross-calibration with the other studies is assumed.

I use the ordinate $`y=\log_{10}(\tau_\alpha/\tau_\alpha^*)`$ **as plotted** and compare the two decades ending at zero. The appendix defines the reference as $10^7$ steps per particle. There is reason to retain a relative interpretation. In 3D the red curve in panel (e) reaches zero in log units near .599, whereas the red square for $\phi_G$ in panel (g) appears near .56. I make no correction using the summary panels. A common multiplicative relabeling of time does not change slopes on the selected markers.

| dimension | rule | $\phi(-2)$ | $\phi(0)$ | $D$ | $m$ |
|---:|---|---:|---:|---:|---:|
|2|M|.7352|.7788|45.87|35.72|
|2|C|.5169|.5670|39.98|22.67|
|3|M|.5719|.5989|74.10|44.38|
|3|C|.4817|.5145|61.06|31.42|

Here the central calculation uses straight lines between the selected centers. For a sensitivity analysis let $g$ be each resulting inverse. Allow each true crossing at $q$ to lie anywhere in

```math
 [g(q-.05)-.0015,\ g(q+.05)+.0015].
```

This is an explicit assumption about curve and reading uncertainty. It follows, for example, from perturbing vertices of the interpolant by those coordinate errors while retaining monotonicity and bracketing. The same interpolation weight at a perturbed crossing yields a point of the central graph within both tolerances. The ratio formulas give the extremes directly.

| dimension | central $`D_C/D_M`$ | allowed $`D_C/D_M`$ | central $`m_C/m_M`$ | allowed $`m_C/m_M`$ |
|---:|---:|---:|---:|---:|
|2|.872|[.681, 1.111]|.635|[.499, .804]|
|3|.824|[.591, 1.137]|.708|[.512, .970]|

The reduced comparison supports the predicted direction more strongly than the raw comparison. Doubling the ordinate tolerance to .10 raises the 3D reduced upper bound to 1.099.

**An independent way to check the sign without interpolating.** Choose a window by the available bracketing markers. These auxiliary levels were selected after examining the spacings. Coordinates below are pixels in the original JPEG, increasing rightward and downward. Let the low and high levels be $l$ and 0. Use an M marker below $l$ and another above 0, with horizontal coordinates $u,v$. Use a C marker above $l$ and another below 0, with horizontal coordinates $w,z$. These choices give an outer M span and an inner C span. All four strict inequalities still hold with .05 decade ordinate errors.

| dimension | $l$ | M below | M above | C above low | C below high |
|---:|---:|---|---|---|---|
|2|−2.60|(2022,1114)|(2393,439)|(1097,1026)|(1375,573)|
|3|−2.33|(2058,3046)|(2397,2340)|(1325,3013)|(1652,2430)|

Let $\phi=(X+O)/K$ with $`K>0`$, $O$ within 20 pixels of 1214 in 2D or 2692 in 3D. With horizontal center errors at most $p$ pixels, monotonicity yields

```math
 \frac{m_C}{m_M}\le
 \frac{v-u+2p}{z-w-2p}\frac{z-p+O}{v+p+O}.
```

This follows from the two crossing ratios, using the smallest possible C span and largest M span. The last factor increases with the common offset. In 3D with $p=6$ the upper bound is **0.94938**. Even independent offsets at their adverse limits give 0.95686. In 2D the common-offset bound is 0.99504 for three pixels and 1.03164 for six. Thus the interpolation-free 2D sign is sensitive to reading accuracy. These results address an added translational constraint in the quoted simulation protocol, with no assertion about all forms of kinetic restriction.

## Reproducibility and scope

Run `python3 verify_all.py` offline. The script embeds the numeric inputs, calibrates the axes, checks ordering, and computes the reported bounds using rational arithmetic. Only display conversion uses floating point. The captured output is from the default run. Three negative controls try a displaced marker, an extrapolation, and an unbracketed comparison. An optimized interpreter is rejected.

The optional command `python3 verify_all.py --audit soft.pdf hard.pdf constrained.pdf` additionally checks exact PDF digests and the coordinate extraction. Supply local copies of the three linked PDFs in the order below. The script never fetches them. The SHA-256 values are pinned in the script. Rebuilt PDFs may have different digests.

1. [Soft particles, Fig. 2, p. 3](https://arxiv.org/pdf/2409.13369v2). In compressed PDF object 283 sum the successive translation operands for each series M0–M3 separately. Blue squares and orange circles give S and M in each panel. Match the cold tails to within half a unit in the sixth decimal. For $1/T$, map horizontal ticks 61.066514 and 242.526798 to 0 and 40 in 2D, or 308.698813 and 415.806514 to 5 and 15 in 3D. Every included value lies within $2\times10^{-6}$ of the reciprocal of the chosen temperature on a .001 grid. Use those nominal temperatures. Vertically map 53.834876 and 331.173261 to 2 and 9.
2. [Hard spheres, Fig. 2, p. 6](https://arxiv.org/pdf/1805.12378v2). In object 167 use the first, sixth and seventh colored data polylines of the lower plot in legend order, skipping their legend segments. Map 3490.89 and 5470.26 to .54 and .66, and 4264.25 and 5641.11 to 3 and 9. The right crossover rule is at 5173.30.
3. [Constraints, Fig. 2, p. 3](https://arxiv.org/pdf/2308.00196v4). Use the 11110 by 4130 image in object 130. The approximate tick maps in panels (a) and (e) are respectively $((X+1214)/4625,(461-Y)/230)$ and $((X+2692)/8480,(2378-Y)/280)$. The verifier lists selected red and ochre marker centers. The optional audit reads JPEG block averages directly, checks ticks and marker colors, and checks the local darkness centroid within five pixels per coordinate using a disk of radius 24 pixels. This checks proximity to the selected marks. It does not certify an error distribution or the exact visual center. Calibration and level errors must fit inside the specified budgets for the corresponding bounds.

The main unresolved quantity is the change of the MC/SWAP time ratio at the **same** sub-crossover states. For a direct 2D test on .035 to .025, the two ordinary log times must differ by less than the measured SWAP rise of about 1.74315 decades for strict catch-up. Time lower limits at both temperatures alone cannot bound that difference from above. The evidence here limits what that result could be and quantifies which finite-time comparisons the published curves support.

