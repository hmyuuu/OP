# What near-transition flow curves of Vitreloy 1 constrain

**PC-2609 · Partial result.** I obtain bounds from the steady, homogeneous part of a published metallic-glass compression experiment. Stresses below are equivalent shear stresses unless identified as axial. The numerical results are conditional on the data reductions and tolerances below. They are neither confidence intervals nor claims of universal material behavior.

* At half the Newtonian viscosity the central plotted points bracket the stress at about 225–382 MPa at 623 K, 203–307 MPa at 643 K and 116–173 MPa at 663 K. Cooling from 663 to 623 K appears to **raise** this stress. Accounting for the spread in the measurements makes the sign inconclusive.
* There is a more discriminating bound. At 40% viscosity, allowing the plotted stress bars with extra padding, 3% rate variation and 10% variation of the source-based Newtonian levels, the 623/663 K stress ratio has **sharp infimum $17/18$**. Extrapolating $\dot\gamma_q\propto\tau^{-1.4}$ with $\tau=\eta_0/G$ would require $`G_{623}/G_{663}>4.10`$. This also holds for every fraction from 0.39 through 0.42. At half viscosity the corresponding necessary ratio exceeds 2.12. Section 4 gives a weaker test that dispenses with the absolute Newtonian levels.
* The shape result needs **no Newtonian level, modulus or entropy estimate**. If the literal activated branch $\eta=\eta_m\exp(A\sigma^{-p})$ starts at departure from a flat plateau, the padded data at 623 K force $`p<0.130`$ for any $\eta_m\le1$ Pa s. Conversely $p\ge1/2$ requires $`\eta_m>3\times10^8`$ Pa s. Under the 10% plateau allowance even arbitrary positive $p,A,\eta_m$ fail a curvature test.
* The entropy convention matters. Direct tracking of the 40% stress by the square-root scale requires a modulus ratio above 1.24 using the calorimetric liquid–crystal excess with the specified tolerance. The bound falls to about 1.04 using a viscosity-based configurational entropy reconstruction. Section 6 also evaluates the scale for a second alloy with in situ ultrasonic $G(T)$.

These tests constrain quantitative extrapolations of the proposed laws. The source RFOT argument is a scaling argument, the moderate-supercooling theory has a stated domain of validity, and a true simple-shear experiment with matched equilibrium thermodynamics is still missing here.

## 1. Which RFOT prediction is being tested?

Let $\Sigma$ be configurational entropy **per volume**, $G$ the plateau shear modulus, $\ell$ the zero-stress rearrangement length and $`0<\psi,\theta<d`$. In [Biroli and Bouchaud, Eqs. (60)–(62), pp. 28–29](https://arxiv.org/abs/0912.2542), the characteristic stress $\sigma_b$ is an energy-balance scale. Up to constants,

```math
 \ell^{d-\theta}\sim\Upsilon/(T\Sigma),\qquad
 \sigma_b^2\sim G\Delta\ell^{\psi-d}.
```

Indeed the elastic energy density is $\sigma^2/(2G)$, from strain $\sigma/G$, and the barrier is $\Delta\ell^\psi$. For $\theta=\psi$ and temperature-independent $\Delta/\Upsilon$ this gives $\sigma_b=K\sqrt{GT\Sigma}$ as the hypothesis of a constant prefactor $K$. A fixed microscopic length convention is implicit. The later discussions in [Biroli and Bouchaud, p. 9](https://arxiv.org/abs/2208.05866) and [Bouchaud, p. 9](https://arxiv.org/abs/2402.01883) motivate the test. Their schematic product $G_{\rm hf}\sigma^2\ell^3$ would have the wrong dimensions for stress $\sigma$. I use the earlier explicit stress convention.

**Exponent issue.** Equation (60) implies $`\ell_\sigma/\ell=(\sigma_b/\sigma)^{2/(d-\psi)}`$ upon normalizing at equality. Raising the length ratio to $\psi$ gives $p=2\psi/(d-\psi)$. Equation (61) prints $p=\psi/(d-\psi)$. No constant in the balance absorbs this factor of two. I treat both as hypotheses. In particular $\psi=d/2$ gives 2 and 1 respectively.

To give powers of viscosity a unit-independent meaning, take the following continuous, sharp version of Eq. (61), with a stress-independent prefactor at each temperature,

```math
 \ln(\eta/\eta_m)= L\min\{1,(\sigma_b/\sigma)^p\},
 \qquad L=\ln(\eta_0/\eta_m)>0. \tag{1}
```

Write $r=\eta/\eta_0$ and let $\sigma_q$ denote the stress at $r=q$. For $`D=\ln(1/q)<L`$, inversion gives

```math
 \sigma_q=\sigma_b(1-D/L)^{-1/p},\qquad
 \dot\gamma_q=\sigma_q/(q\eta_0). \tag{2}
```

Thus even (1) does not equate a level stress with $\sigma_b$. If $L$ increases on cooling and $p$ is fixed, the cold/hot ratio of the correction in (2) is below one. All lower bounds on the necessary stiffening under direct level tracking in §6 apply also to (1) in that case. An unknown stress-dependent prefactor or a broad crossover is a different hypothesis.

[Mizuno et al., Fig. 1 and Eqs. (6)–(7)](https://arxiv.org/abs/2407.01880) report an onset rate exponent near 1.4 and a rate-thinning exponent near 0.7 for simulations above the dynamical crossover. These two exponents and $p$ are distinct. For example the local negative logarithmic slope of viscosity against rate on (1)'s thinning branch is $`p\ln(\eta/\eta_m)/(1+p\ln(\eta/\eta_m))`$, by differentiating $\dot\gamma=\sigma/\eta$. Applying an onset rate law at fixed $q$ requires the level rate to be a temperature-independent multiple of the onset rate, as under collapse of normalized curves. I test that extension, without attributing it to the authors below their crossover.

## 2. Experiments, conventions and numerical inputs

**Flow.** The alloy is $`\mathrm{Zr}_{41.2}\mathrm{Ti}_{13.8}\mathrm{Cu}_{12.5}\mathrm{Ni}_{10}\mathrm{Be}_{22.5}`$ (Vitreloy 1, atomic percent). See [Lu, Ravichandran and Johnson, Acta Materialia 51, 3429–3443](https://doi.org/10.1016/S1359-6454(03)00164-2) and [Lu's dissertation, ch. 2, pp. 22, 32–34, 54 and Figs. 12–15](https://doi.org/10.7907/3SZ8-Y947). I use the four highest temperatures in Fig. 12, starting at 623 K close to the reported calorimetric onset around 625 K. These are steady flow stresses, excluding peak stresses and localized failure. The quasi-static protocol reports a 180–300 s hold before loading and temperature control within 0.5 K. At a reference $G=34$ GPa the estimated Maxwell time at 623 K is about 21 s, much shorter than the hold. This is a plausibility check only. Temperature equilibration does not prove structural equilibration. In particular [Waniuk et al.](https://www.sciencedirect.com/science/article/abs/pii/S1359645498002420) discuss phase separation and crystallization during viscosity measurements of this alloy. Aging, heating, pressure sensitivity, and changes of phase or homogeneity could affect the inference.

For axial compressive stress and strain-rate magnitudes $S,e$, use the equivalent shear convention of [Derlet and Maaß, pp. 18–20, Fig. 1(a,b)](https://arxiv.org/abs/1311.3818v1),

```math
 \sigma=S/\sqrt3,\qquad\dot\gamma=\sqrt3 e,\qquad
 \eta=S/(3e).
```

This preserves power density and assumes the same von Mises equivalent flow relation in compression and shear. All stress ratios are independent of a common geometric factor. If that equivalence fails, the results concern the compression-derived viscosity. The data are separate isotherms under the same protocol, not a specimen tracked on a cooling ramp.

**Uncertainty model.** Each triplet below is nominal $10^6e$ in $\mathrm{s}^{-1}$, then the lower and upper **axial** MPa limits. Number the points from 1 on each row. The rate is allowed to vary independently by ±3%. I take these closed boxes as premises. They cover both the central replot and my reading of the original stress bars. The margins are sensitivity choices, with no assumption about error distributions. The values $E$ in the second column are working Newtonian viscosity estimates in Pa s.

| K | $E$ | Triplets in increasing rate order |
|---:|---:|:---|
|623|$`7.30\,10^{11}`$|(32,51,90) (100,135,190) (320,340,450) (1000,590,740) (3200,700,910)|
|643|$`4.30\,10^{10}`$|(100,6,16) (200,19,34) (1000,95,140) (5000,310,400) (10000,470,600) (40000,625,790)|
|663|$`3.70\,10^9`$|(1000,6,14) (5000,39,62) (32000,160,245) (100000,250,360)|
|683|$`4.00\,10^8`$|(10000,10,18) (100000,98,143) (320000,205,300)|

Reproduction details for the inputs follow. The inequalities in §§3–5 can be checked from this table alone.

1. On Lu p. 69, Fig. 12, take the centered 1460 by 960 pixel rectangle of the native monochrome scanned page (PDF page 80). In downward pixel rows the 10, 100 and 1000 MPa ticks are near 776, 405 and 33. Use $\log_{10} S=2+(405-y)/371.5$. The verifier lists the read bar endpoints, pads by five pixels at both ends, and checks containment. The 3% rate windows allow for rounding of the plotted abscissae.
2. For a cross-check and to recover the normalization, I used the open data circles in the vector replot by Derlet and Maaß, not their fitted lines. In the arXiv PDF page 20 content stream (object 383, before the 0.1 scaling), the circle centers are obtained from the first cubic's endpoint abscissa and the initial move's ordinate. With coordinates $x,y$ in (a) and $u,v$ in (b), the ticks give

```math
   \log_{10}e=-8+12(x-1402.46)/1533.11,\quad
   \log_{10} S=1+(y-5768.46)/551.92,
```

```math
   \log_{10}\sigma=2(u-3510.48)/1022.20,\quad
   \log_{10}r=-2(v-5651.95)/989.23 .
```

   Pair by stress and order within each temperature block. The verifier stores the coordinates multiplied by 100. All 17 pairs agree in stress to within 2%, and $10^6 S/(3er)$ agrees with the corresponding $E$ to within 2.5%. The lowest-rate 683 K point is unpaired. This recovers the replot's normalization, without generating a second independent experiment.
3. With the central points, the nearest brackets on opposite sides of $1/2$ give the opening estimates. At 683 K the last paired point still has $r\simeq0.654$ at 145 MPa. These are descriptive readings. There is scatter near $r=1$, particularly at 643 K, so one cannot impose exact monotonicity on all central values. The certificates below instead permit movement within the boxes.
4. Lu's pooled fit in the dissertation, p. 34, gives $`r=1-\exp[-(172\ {\rm MPa}/(e\eta_0))^{0.85}]`$. Its equivalent half stress is $`\sqrt3\,172/(2(\ln 2)^{1/0.85})=229.3`$ MPa, the same at every temperature by construction. Using this fit to test temperature independence would assume the conclusion. I retain the individual isotherms.

## 3. Bounds without interpolation and sharpness

Assume positive continuous stress strictly increasing in rate, with nonincreasing viscosity having low-rate limit $\eta_0$. If a level persists on an interval use its first occurrence. Write $`a_i,b_i`$ for the rate limits and $`l_i,h_i`$ for the stress limits. Use MPa s for viscosity in calculations with MPa. For $`\eta_0\in[E_-,E_+]`$, if $`i<j`$ and

```math
 \frac{h_j}{3a_j E_-}<q<\frac{l_i}{3b_i E_+}, \tag{3}
```

then $`l_i<\sqrt3\sigma_q<h_j`$. Indeed $`r_i>q>r_j`$ for every admissible choice, and stress increases between them. The right inequality on $q$ alone gives a lower bound if the level exists. I use $E_\pm=(1\pm w)E$. These are assumptions about the actual equilibrium viscosities. Agreement of two panels of one replot does not establish $w$.

| $w$ | $q$ | 623 K | 643 K | 663 K | 683 K |
|---:|---:|---|---|---|---|
|0.10|0.39–0.42|3,4 → (340,740)|4,6 → (310,790)|2,4 → (39,360)|3 → above 205|
|0.10|0.50|2,4 → (135,740)|3,6 → (95,790)|2,4 → (39,360)|—|
|0.20|0.45|2,4 → (135,740)|3,6 → (95,790)|2,4 → (39,360)|—|

Entries give the indices and the **axial stress interval in MPa**. Divide both ends by $\sqrt3$ for equivalent shear. For example the first row at 623 K follows from $`740/(3\cdot0.00097\cdot657000)<0.388`$ and $`340/(3\cdot0.0003296\cdot803000)>0.428`$. The common interval in the first row is selected from (3) to exploit the measured spacing. It is an exploratory choice. At 40%, the 623 and 663 K shear intervals are approximately (196.3,427.2) and (22.5,207.8) MPa.

**Sharpness at $q=0.40$.** For cold 623 K and hot 663 K write $`R=\sigma_{q,c}/\sigma_{q,h}`$. Under these boxes and $w=0.10$,

```math
                         17/18<R<740/39 . \tag{4}
```

Both endpoints are limiting values. To prove this, choose $\eta_{0,c}=657000$ and $\eta_{0,h}=4070$ MPa s. Use nominal rates except as indicated. For $`0<\epsilon\le1`$ in MPa take the following axial stresses.

| Limit | Cold knots | Hot knots | Extra cold and hot level stresses |
|---|---|---|---|
|Lower|60, 160, 340, 660, 800|11, 50, 200, 360|$340+\epsilon,\ 360-\epsilon$|
|Upper|60, 160, 390, 740, 800|10, 39, 160, 300 with third rate 0.03296|$740-\epsilon,\ 39+\epsilon$|

Insert each extra stress $s$ at $e=s/(3q\eta_0)$. For the lower limit the insertions lie between cold points 3 and 4 and hot points 3 and 4. For the upper limit they lie between cold points 3 and 4 and hot points 2 and 3. In rate order, stresses strictly increase and $S/e$ never increases, as is checked by multiplication. The inserted ratios are constant and the stress order holds throughout the indicated $\epsilon$ range. To extend each list start with a Newtonian line to stress $S_1/2$ at rate $`S_1/(6\eta_0)`$. Join successive points by straight lines on log-log axes. Their slopes lie in $(0,1]$, so both required monotonicities hold. Continue past the last point with slope $1/2$. This also constructs both signs of the cooling effect. The other two temperatures impose no cross-temperature constraints in this argument and compatible knots are given in the verifier. The constructions show why the central-value sign is insufficient.

At **half viscosity** the sign is ambiguous as well. Use nominal rates, the same interpolation rule, and hot stresses (11, 50, 200, 360) with plateau 4070 MPa s and inserted half stress 300 MPa axial. For cold use either (60, 160, 350, 660, 800) with plateau 803000 MPa s and half stress 200 MPa, or (60, 160, 390, 660, 800) with plateau 657000 MPa s and half stress 500 MPa. Both satisfy the 10% windows and monotonicity.

## 4. Testing a rate exponent

Take cold and hot as above and define $`V=\eta_{0,c}/\eta_{0,h}`$, $`g=G_c/G_h`$. Suppose $\dot\gamma_q\propto\tau^{-\delta}$ at the same $q$ and $\eta_0=G\tau$, allowing a common proportionality constant in the latter. By (2)'s rate identity, which holds irrespective of the shape law,

```math
 R=V^{1-\delta}g^\delta,\qquad
 \delta=7/5\ \Longrightarrow\ g^7=R^5V^2. \tag{5}
```

For the first row of (3)'s table, $V\ge657000/4070$ and $`R>17/18`$. Thus

```math
 g>\left[(17/18)^5(657000/4070)^2\right]^{1/7}>4.10.
```

At 40% the first lower bound is sharp for this two-temperature, one-level test, because the first construction simultaneously minimizes $V$ and approaches the infimum of $R$. With $g\le1.2$, the same data instead give $`\delta<1.049`$. In fact for a lower bound $`R>r_*`$ here, $`\delta<\ln(V/r_*)/\ln(V/1.2)`$, using $`V>1.2`$, $`r_*<1.2`$ and the positive upper numerator (a negative $\delta$ is already below the bound). This last expression decreases with $V$. Substituting the minimum $V$ yields the following other tests.

| Pair in K | $q,w$ | $R$ strictly above | Necessary $g$ for $7/5$ | If $g\le1.2$ |
|---|---|---:|---:|---:|
|643/663|0.40, 0.10|$31/36$|$`>1.71`$|$`\delta<1.161`$|
|623/663|0.50, 0.10|$3/8$|$`>2.12`$|$`\delta<1.238`$|
|623/663|0.45, 0.20|$3/8$|$`>2.00`$|$`\delta<1.248`$|

If the rate power is in $\eta_0$ itself, use $g=1$ in (5) regardless of the measured modulus. If $\tau$ is a different structural time with temperature-dependent $\eta_0/(G\tau)$, replace $g$ by the ratio of the two $\eta_0/\tau$ values. The numbers do not measure that ratio.

**Half-viscosity test without the replot normalization.** Require only that the first cold point and second hot point each retain at least fraction $f=0.76$ of their own equilibrium viscosity. Then (5) at $\delta=7/5$ still requires $`g>1.20`$. For $f=0.80$ it requires $`g>1.265`$. Here is a proof using only the boxes. Subscripts refer to the points of §2.

* The last hot fraction is at most $`h_{h4} b_{h2}/(a_{h4}l_{h2})<0.491`$, since $`\eta_{0,h}\ge\eta_{h2}`$. Thus the hot axial half stress is below 360 MPa. Also $`\eta_{0,h}\le H=h_{h2}/(3a_{h2}f)`$.
* Put $`M=2l_{c2}/(3b_{c2})`$. If $`\eta_{0,c}<M`$, then cold point 2 is above half and $`R>135/360,\ V\ge l_{c1}/(3b_{c1}H)`$.
* Otherwise point 1 is above half and its stress is at least $3a_{c1}fM$. Hence $`R>3a_{c1}fM/360,\ V\ge M/H`$. Cold point 5 is below half in both cases, since $`h_{c5} b_{c1}/(a_{c5} l_{c1})<0.20`$.

Putting these alternatives in (5) gives lower limits 1.806 and 1.202 for $f=0.76$, or 1.833 and 1.265 for $f=0.80$, rounded down. In particular, under at most 20% stiffening, a 1.4 extrapolation would require that **at least one** of the two relatively low-rate measurements has already lost over 24% of its Newtonian viscosity.

## 5. Testing the entire sharp activated branch

### A two-point exponent bound without $\eta_0$

Use only the boxes. If $`s_i^-/(3e_i^+)>s_j^+/(3e_j^-)`$ for $`i<j`$, where superscripts are the tabulated limits, then $`\eta_j<\eta_i\le\eta_0`$. In (1), point $j$ and every later point are necessarily on the activated thinning branch. For a later point $k$, eliminating $A$ from $\eta=\eta_m\exp(A S^{-p})$ (absorbing the constant geometry into $A$) gives exactly

```math
 \ln(\eta_j/\eta_k)=\big[(S_k/S_j)^p-1\big]\ln(\eta_k/\eta_m). \tag{6}
```

Define $`U=l_k/h_j>1,\ W=b_k/(a_j U),\ H_*=10^6l_k/(3b_k)`$ in Pa s for $`H_*`$. Then $`S_k/S_j\ge U,\ \eta_j/\eta_k\le W,\ \eta_k\ge H_*`$. For $`\eta_m\le m<H_*`$, necessarily

```math
 p\le\frac{\ln(1+\ln W/\ln(H_*/m))}{\ln U}.
```

Conversely if $`p\ge p_0>0`$, then $`\eta_m\ge H_* W^{-1/(U^{p_0}-1)}`$. These endpoint choices preserve the correlation of stress and viscosity at each observation.

| K | $i,j,k$ | $U$ | $W$ | $`H_*`$ Pa s | $m=1$ Pa s | $p_0=1/2$ |
|---|---|---:|---:|---:|---|---|
|623|1,3,4|590/450|2.531|$`1.909\,10^{11}`$|$`p<0.130`$|$`\eta_m>3.0\,10^8`$ Pa s|
|643|3,4,6|625/400|5.437|$`5.057\,10^9`$|$`p<0.164`$|$`\eta_m>5.7\,10^6`$ Pa s|

For example at 623 K, $`51/(32\cdot1.03)>450/(320\cdot0.97)`$, certifying the branch before using (6). The 1 Pa s ceiling is deliberately generous relative to the $`4\,10^{-5}`$ Pa s viscosity prefactor used in §6, but is still an assumption. In $d=3$ the stronger bound would force $`\psi<0.346`$ for the printed exponent or $`\psi<0.184`$ for the energy-derived one, by solving for $\psi$. A fitted stress-dependent prefactor, or an onset region extending past these points, evades (6).

### A three-point obstruction even with a free prefactor

At 623 K, point 2 has $`\eta_2\le10^6\cdot190/(3\cdot0.000097)<6.53\,10^{11}`$ Pa s. If $\eta_0$ exceeds this cap, in particular throughout the 10% window, points 2, 4 and 5 are on the thinning branch. Let $x=\ln S$. In fixed units

```math
 \ln e=x-\mathrm{const}-A e^{-px}
```

is increasing and strictly concave. Its inverse $x(\ln e)$ is strictly convex. The log-rate interpolation weight of point 4 between points 2 and 5 is at most

```math
 \lambda=\frac{\ln(b_4/a_2)}{\ln(a_5/a_2)}<11/16,
```

since the weight increases with the middle rate and decreases with either endpoint rate. Convexity forces

```math
 S_4\le 190^{5/16}910^{11/16}<558\ {\rm MPa},
```

but $S_4\ge590$ MPa. This argument also excludes any post-onset law with convex log stress as a function of log rate on this entire interval under the same branch assignment. It leaves the prefactor and the temperature dependence of the crossover completely free.

## 6. Thermodynamic scale, alternative entropy estimates and the role of $G$

Write $P=T S/v$ where $S$ here denotes molar entropy of configurations, not axial stress, and $v$ the volume per mole of atoms. In J/(mol K) and $\mathrm{cm}^3$/mol this gives MPa. Put $B=\sqrt{GP}$ in stress units. $B$ is a **scale**. Absolute agreement with a measured stress is not implied because the RFOT coefficient $K$ is unknown. Testing direct level tracking $`\sigma_q=K_q B`$ with one coefficient across temperatures requires

```math
                g=R^2 P_h/P_c . \tag{7}
```

The relative size and even direction of the signal therefore depend on the entropy estimate and on elastic stiffening.

### Vitreloy 1

[Busch, Kim and Johnson, J. Appl. Phys. 77, Fig. 4 and Sec. IV A](https://doi.org/10.1063/1.359485) integrate differential scanning calorimetry data for the liquid relative to the crystal, using the fusion enthalpy as reference. Their excess entropy extrapolates to zero near 560 K. I read the published curve, which includes a fitted continuation through the transition region. For reproducibility, on the left graph on p. 4042 the abscissae of 400 and 1000 K are near 314 and 1162 pixels and the ordinates of 0 and 10 near 762 and 266, respectively (native 2400-pixel-wide scan, origin near the top left). At columns 629, 657, 686, 714 the line centers are near rows 613.5, 578, 544.5, 517.5. I use the readings rounded to 0.1 and vary each by ±0.2 J/(mol K) as a sensitivity check. This is **excess entropy**. The possible systematic difference from a true configurational entropy is much larger than the plot-reading allowance.

[Ohsaka et al.](https://doi.org/10.1063/1.113619) give a liquid specific-volume fit over 700–1300 K. I extrapolate it to the four temperatures, using rounded molar mass 60 g/mol of atoms, so $`v=60(0.1583+8.877\,10^{-6}T)`$. Only the ratio of volumes enters (7). For an illustration take constant $G=34$ GPa, the room-temperature value in Lu, ch. 2, Table 2. Multiply the displayed scales by $\sqrt{G(T)/(34\ {\rm GPa})}$ for other choices. I did not recover a matched equilibrium liquid $G(T)$ series for these flow specimens. In particular, high-frequency measurements during heating and crystallization, such as [the Vitreloy 1 resonance study in J. Non-Cryst. Solids 560](https://www.sciencedirect.com/science/article/pii/S0022309321001137), require care in identifying a liquid plateau.

For comparison, use [Gallino, Entropy 19, 483, Eqs. (1), (2), (6) and Tables 1 and 3](https://www.mdpi.com/1099-4300/19/9/483). The configurational entropy in this approach follows the temperature increments of excess entropy with a fitted reference value. To estimate the entropy implied by the kinetics without extrapolating the excess curve to the high-temperature reference, equate the VFT and Adam–Gibbs (AG) fits with the same prefactor,

```math
 \ln(\eta_{\rm VFT}/\eta_m)=D^*T_0/(T-T_0),\qquad
 S_{\rm kin}(T)=\frac{C(T-T_0)}{T D^* T_0}. \tag{8}
```

Use $`(D^*,T_0,C)=(22.0,387\,{\rm K},295110\,{\rm J/mol})`$, $`\eta_m=4\,10^{-5}`$ Pa s. This is my reconstruction from two fits, not the output of a new calorimetric integration. In particular it imposes AG and cannot independently validate it. The reported calorimetry-informed fit takes $`S_c(1228\,{\rm K})=19.07`$ J/(mol K), a reference quite different from a zero at 560 K.

| $T$ K | $S_{\rm ex}$ J/(mol K) | $P_{\rm ex}$ MPa | $B_{\rm ex}$ GPa | $B_{\rm kin}$ GPa | $\eta_{\rm VFT}$ Pa s |
|---:|---:|---:|---:|---:|---:|
|623|3.0|190.1|2.54|5.32|$`1.86\,10^{11}`$|
|643|3.7|241.8|2.87|5.54|$`1.11\,10^{10}`$|
|663|4.4|296.1|3.17|5.75|$`9.98\,10^8`$|
|683|4.9|339.4|3.40|5.95|$`1.24\,10^8`$|

There is a material cross-study discrepancy. At 623 K even the lowest admissible point-1 viscosity is $`5.16\,10^{11}`$ Pa s to rounding, above the VFT value. The same incompatibility occurs at 643 and 663 K using points 3 and 2 respectively. This precludes simply adopting those absolute fit viscosities as the plateau of these compression curves. The calculations using (8) illustrate sensitivity to the entropy model only. The independent flow and shape inequalities do not use those fits.

From (4) and (7), the necessary $g$ for direct tracking exceeds 1.389 with nominal excess entropy. Even taking the hot entropy as low as 4.2 and cold as high as 3.2 gives

```math
 g>(17/18)^2\frac{663\cdot4.2\,v_{623}}{623\cdot3.2\,v_{663}}>1.243 .
```

With (8) the corresponding nominal bound is only $`g>1.0408`$. Neither the thermal expansion extrapolation nor substitution of an entropy proxy is an error-controlled microscopic measurement. The inequality in terms of the true $`P_h/P_c`$ remains available independently of either choice.

### A separate prediction with measured liquid shear moduli

For Vitreloy 4, $`\mathrm{Zr}_{46.75}\mathrm{Ti}_{8.25}\mathrm{Cu}_{7.5}\mathrm{Ni}_{10}\mathrm{Be}_{27.5}`$, [Lind, ch. 5 and Table A.9, p. 113](https://doi.org/10.7907/3B4B-ZV48) reports in situ 25 MHz pulse-echo shear moduli on first heating. The listed calorimetric $T_g$ is 623 K. Use the points above that temperature and (8) with Gallino's **Vitreloy 4** parameters $`(22.1,376\,{\rm K},222680\,{\rm J/mol})`$. Assume constant $v=10\ \mathrm{cm^3/mol}$ for the scale estimate, consistent to order of magnitude with about 60 g/mol and 6 g/cm³ (Lind, Table A.2). This volume cancels in the ratios.

| K | measured $G$ GPa | inferred $S_{\rm kin}$ J/(mol K) | $B$ GPa | $B/B_{633}$ |
|---:|---:|---:|---:|---:|
|633|33.327|10.88|4.791|1.000|
|643|33.009|11.13|4.860|1.014|
|653|32.230|11.37|4.891|1.021|
|663|31.722|11.60|4.939|1.031|
|673|31.445|11.83|5.003|1.044|
|682|31.379|12.02|5.073|1.059|
|690|30.945|12.20|5.103|1.065|

Thus the nominal prediction on cooling 690 to 633 K is a factor $1/1.0651\simeq0.939$. The precision shown aids reproduction. Lind estimates about 5% error in modulus, and the entropy estimate is model dependent. These are heating measurements used as liquid proxies. No Vitreloy 4 modulus has been transferred to the Vitreloy 1 flow analysis.

**A bound using calorimetric constraints instead of a VFT curve.** With these central moduli and constant volume, any positive nondecreasing entropy gives $`B_{690}/B_{633}\ge\sqrt{690G_{690}/(633G_{633})}=1.00605`$ to rounding. The small margin is sensitive to modulus errors. Here is a conditional refinement that allows a family of heat capacity curves.

Use Gallino's Vitreloy 4 reference $`T_g^*=597`$ K (defined by $10^{12}$ Pa s, distinct from Lind's calorimetric transition). Anchor the entropy there by AG, and at the high end by Gallino's Table 3 entropy parameter. In J/(mol K), take

```math
 A=\frac{222680}{597\ln(10^{12}/(4\,10^{-5}))}=9.879,\quad
 D_s=S_c(1198)=16.46,\quad c=\frac{222680}{597\cdot20.5}=18.195
```

to rounding. Here $c$ is the liquid–crystal heat capacity gap inferred from the last column of Table 3. Assume $`dS_c/d\ln T=\Delta c_p^{l-x}`$ as in that paper's Eq. (6), with the gap nonnegative, nonincreasing and at most $c$ over the entire interval. The last conditions are extrapolation assumptions. The two anchors constitute a sensitivity calculation. Even the high-temperature fit parameters are imperfectly consistent with an exact AG law, since $222680/(1198\cdot16.46)=11.29$ whereas the 1 Pa s reference for 1198 K would give $`\ln(1/(4\,10^{-5}))=10.13`$.

Put $x,y,z=\ln(T/597)$ at 633, 690, 1198 K respectively and $s(u)=S_c(597\exp u)$. Concavity gives

```math
 1+\left(\frac{D_s}{A+cx}-1\right)\frac{y-x}{z-x}
 \ \le\ \frac{s(y)}{s(x)}\ \le\ \frac{A+cy}{A+cx}.
```

For the lower bound, interpolate from $s(x)$ to $D_s$ and use $s(x)\le A+cx$. For the upper bound, the slope beyond $x$ averages at most $(s(x)-A)/x$, then use the same cap. Both extrema are attainable with slope $c$ followed by a straight line to the endpoint, breaking at $x$ or $y$, respectively, since $`A+cy<D_s<A+cz`$. Thus the central moduli give **$`1.039<B_{690}/B_{633}<1.076`$** in this family. The interval does not include experimental modulus uncertainty. This is a relative prediction to test on Vitreloy 4, not a measured transition in its flow curves.

## 7. The level definition can change the predicted logarithm

The sharp model need not describe the transition region. To illustrate the ambiguity, take an explicitly different smooth hypothesis in which the elastic energy density adds to the thermal driving pressure $P=T\Sigma$. Balancing a mismatch term proportional to $\ell^\theta$ against $(P+\sigma^2/(2G))\ell^d$ and taking a barrier proportional to $\ell^\psi$ gives

```math
 \frac{\ln(\eta/\eta_m)}{L}
 =\left[1+\sigma^2/(2GP)\right]^{-\alpha},
 \qquad\alpha=\psi/(d-\theta)>0 .
```

For $\theta=\psi$ it has the energy-derived large-stress exponent from §1. Yet

```math
 \sigma_q=\sqrt{2GP}\sqrt{(1-D/L)^{-1/\alpha}-1}.
```

At fixed $q$ and large $L$ the second square root is asymptotic to $\sqrt{D/(\alpha L)}$. If $P\propto1/L$ under AG with constant volume, $\sigma_q/\sqrt G$ now scales as $1/L$, whereas (2) gives $1/\sqrt L$. Both have the same dimensional balance scale. This is why an onset defined at a fixed viscosity loss cannot be inferred from energy balance alone.

There is also a finite- $L$ test. For $F(x)=(1-x)^{-1/\alpha}-1$ on $`0<x<1`$, $F(x)/x$ increases by strict convexity and $F(0)=0$. Thus $`L_c>L_h>D`$ implies $`F(D/L_c)/F(D/L_h)<L_h/L_c`$. Multiply the lower bound in (7) by at least $`L_c/L_h`$ for this smooth hypothesis. For example, using the working 10% windows at 623 and 663 K and common $`\eta_m=4\,10^{-5}`$ Pa s, this factor is at least $`\ln(6.57\,10^{11}/\eta_m)/\ln(4.07\,10^9/\eta_m)>1.157`$, with viscosities in Pa s. The 40% test then requires $`g>1.439`$ for the excess-entropy boxes or $`g>1.204`$ for (8). This calculation illustrates a modeling choice, separate from the printed RFOT law.

## 8. Scope and verification

The conditional obstructions above improve on a sign comparison by quantifying the required stiffening, the role of the viscosity level and the restrictions on the thinning branch. A rounded onset could avoid the branch assignment in §5. The sign itself remains unresolved within the padded boxes. The highest-temperature series does not reach the 40% level in the measured range under the 10% assumption. Resolving the physical problem would require matched equilibrium plateau moduli, structural times, an independent configurational entropy determination with a defensible reference, and sufficiently dense homogeneous steady shear curves through the level crossings. In particular it would help to bracket the interval between axial rates $`3.2\,10^{-4}`$ and $10^{-3}\ {\rm s^{-1}}$ at 623 K and $0.032$ and $0.1\ {\rm s^{-1}}$ at 663 K with replicated measurements. No conclusion about fracture or other glass formers follows.

Run **python3 verify_all.py** using Python 3.8 or later. It uses only the standard library. The inputs are embedded so the run is offline. It checks the reductions, the exact rational comparisons in the flow bounds, explicit opposite-trend constructions and failing negative controls. For positive logarithm arguments at least 1 the verifier reduces by powers of 2 to $[1,2]$, sums $2\sum_{k=0}^{14}z^{2k+1}/(2k+1)$ with $z=(x-1)/(x+1)$, and bounds the tail by $`2z^{31}/[31(1-z^2)]`$. The exponent certificates use a positive cubic lower bound for the exponential and an integer square-root bound. Decimal figure conversions and illustrative scale outputs use floating point. The run cannot certify source transcription, equilibrium, or the physical assumptions. Its unedited standard output is in **verification_output.txt**.
