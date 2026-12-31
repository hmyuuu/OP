# PC-2616: proofs and data analysis

**Status: Partial Result.** No microscopic mechanism is derived. The result removes proposed explanations and fixes the properties that a correct one must have.

## 0. Setting and hypotheses

Charges `q` are in units of `e`. `V > 0` is the bias, `T` is `k_B T`, and `I_q` is the backscattered current carried by charge-`q` events. `I = sum_q I_q`, `t` is the transmission, `R = 1 - t`.

Dolev et al. [1] extract `e*` from their Eq. (1). For one partitioned channel the excess part is

    S_ex = 2 e* V dg t(1-t) [ coth(e*V/2T) - 2T/(e*V) ] = 2 t I f(e*),   f(q) = q coth(qV/2T) - 2T/V,   I = V dg (1-t).

The theorems use these hypotheses.

- **H1.** Backscattering is a sum of independent local channels at lowest order. Each obeys detailed balance, so its noise is `2 q I_q coth(qV/2T)`. This is the zero-frequency form of Eq. (6) in [2], in the noise convention of [1].
- **H2.** The measured excess is `S_ex = 2 sum_q q I_q coth(qV/2T) - 4T dI/dV`. This is the chiral relation `S_D = S_C - 4T dI_T/dV + 4GT` of Wang and Feldman [3]. It is a theorem for chiral edges. For edges with upstream modes it is an assumption here.
- **H3.** The conductance is mound-like or flat: `dI/dV >= I/V`. This is what [1] reports at weak backscattering.
- **H4.** The current that enters Eq. (1) is the true backscattered current.

## 1. Charge ceiling

**Theorem 1.** Assume H1-H4 and let every tunneling charge satisfy `q <= Q`. Then the charge extracted with Eq. (1) satisfies `e* <= Q/t`, for every `V`, `T`, every set of rates and every set of scaling dimensions. A least-squares fit over any bias range obeys the same bound.

*Proof.* Let `u(x) = x coth x`. Then `u'(x) = coth x - x/sinh^2 x > 0` and `u''(x) = 2(x coth x - 1)/sinh^2 x >= 0`. So `f` is increasing and convex in `q`, and `f(0) = 0`. By H1-H3,

    S_ex <= 2 sum_q I_q q coth(qV/2T) - 4T I/V = 2 sum_q I_q f(q) <= 2 I f(Q).

Convexity with `f(0) = 0` and `t <= 1` gives `f(Q) <= t f(Q/t)`. Hence `t f(e*) <= t f(Q/t)`, and `e* <= Q/t`. In a fit, every data point lies on or below the curve for `Q/t`. The fit function increases with `e*` at each `V`. So the least-squares minimum cannot lie above `Q/t`. QED

**Corollary 1 (weight of larger charges).** Allow charges up to `q_max > Q`. In the flat case, the fraction `w` of the current carried by `q > Q` obeys

    w >= [t f(e*) - f(Q)] / [f(q_max) - f(Q)].

**Different thermal subtraction.** Reference [2] subtracts `4T G_B(0)` and not `4T dI/dV`. The bound then loosens to `t f(e*) <= f(Q) + (2T/V)(1 - G_B(0)V/I)`. For a flat trace the extra term is zero.

### Data

Fig. 2d of [1] has six points with `t > 0.85`, all at `T ~ 10 mK`. I digitised them from the vector paths. The ceiling for charges `{e/4, e/2}` is `0.5/t`.

| sample | t | e* | ceiling 0.5/t | distance in error bars |
|---|---|---|---|---|
| 1 | 0.940 | 0.802 +- 0.100 | 0.532 | 2.7 |
| 1 | 0.950 | 0.751 +- 0.051 | 0.526 | 4.4 |
| 2 | 0.915 | 0.751 +- 0.100 | 0.546 | 2.0 |
| 3 | 0.973 | 0.80 +- 0.20 | 0.514 | 1.4 |
| 4 | 0.969 | 0.85 +- 0.25 | 0.516 | 1.3 |
| 1 | 0.890 | 0.601 +- 0.031 | 0.562 | 1.3 |

All six points lie above the ceiling. The combined distance is 5.4 standard deviations if the error bars are independent and Gaussian. The raw points of Fig. 2a agree: the best `{e/4, e/2}` mixture is pure `e/2`, with chi2 = 254 for 100 points, against 110 for `3e/4`.

For the point at `t = 0.95`, Corollary 1 at 20 uV gives `w >= 0.44` if the largest charge is `e` (0.34 at one error bar lower). It gives `w >= 0.87` if the largest charge is `3e/4`.

**Consequence.** `e/2` tunneling, alone or mixed with `e/4`, does not explain the ~10 mK data under H1-H4. Reference [2] fits only 27-86 mK. The lower-temperature points of Fig. 5c in [1] are absent from its fit.

**Weak point.** H4 needs `1 - t` to be correct. To move Fig. 2a from 0.8e to 0.5e, the true `1 - t` must be about 1.7 times the value used. The plotted trace limits it to about 1.4 times, from the drawing resolution. The absolute calibration of `t` cannot be checked from the paper.

## 2. No fixed-amplitude channel falls fast enough with temperature

**Theorem 2.** Consider a local tunneling channel of charge `q` with a temperature-independent amplitude. Let its correlator be a product of thermal factors with cutoffs `w_j` and exponents `a_j >= 0`:

    prod_j [ |Gamma(1 + T/w_j - iTs)|^2 / (Gamma(1 + T/w_j)^2 (1 + i w_j s)) ]^{a_j}.

Then `T^2 G_q(T)` is non-decreasing, where `G_q` is the zero-bias conductance. So `G_q(T_1)/G_q(T_2) <= (T_2/T_1)^2` for `T_1 < T_2`.

*Proof.* Shift the time contour by `-i/2T` and set `y = Ts`. The rate integral becomes real:

    G_q = const * T^{-2} * int dy prod_j B(T/w_j, y)^{a_j},   B(x,y) = x |Gamma(1/2 + x + iy)|^2 / Gamma(1+x)^2.

The constant holds `q^2` and the squared amplitude. Now

    d ln B/dx = 1/x + 2 Re psi(1/2 + x + iy) - 2 psi(1+x) >= 1/x - 2 [psi(1+x) - psi(1/2+x)],

because `Re psi(a+iy) >= psi(a)` for `a > 0`. Also

    psi(1+x) - psi(1/2+x) = int_0^inf e^{-xs}/(1 + e^{s/2}) ds < (1/2) int_0^inf e^{-xs} ds = 1/(2x).

So `B` increases with `x` at every `y`. Each `a_j >= 0`, so the integral increases with `T`. QED

The bound covers every charge, scaling dimension, renormalisation and cutoff in this class.

### Data

I fit the raw points of Figs. 5a (46 mK) and 5b (76 mK) of [1] with an ohmic mixture of `e/4` and one larger charge `Q`. The table gives 2-sigma ranges of the conductance fraction of `Q`, using the wider of two fits (with and without a noise offset).

| Q | 46 mK | 76 mK | drop of G_Q |
|---|---|---|---|
| 1/2 | 0.92-1.00 | 0-0.046 | >= 13 |
| 3/4 | 0.45-0.53 | 0-0.020 | >= 15 |
| 1 | 0.30-0.35 | 0-0.012 | >= 16 |

The largest drop allowed by Theorem 2 is `(76/46)^2 = 2.73`. So the squared amplitude of the multi-charge process must itself fall by at least a factor 4.8 in this interval. A crossover between power laws cannot produce the measured change of `e*`.

**Weak point.** The drop assumes the same constriction setting in both panels. The transmissions are close (about 0.94 and 0.92), but the paper does not state that the setting was fixed.

### Check on the published model

I coded the model of [2] with its printed parameters. It gives `e*` = 0.470, 0.416, 0.304, 0.268, 0.264 at 27, 41, 57, 76, 86 mK. The published values are 0.50, 0.44, 0.33, 0.29, 0.28. The agreement is within 0.04.

The fit in [2] lets both amplitudes vary with temperature. The printed `gamma_2` falls by a factor 286 from 27 to 86 mK. With both amplitudes frozen at their 27 mK values, the model gives 0.470, 0.446, 0.428, 0.412, 0.406. The measured value at 86 mK is 0.26. So the fitted amplitudes, not the scaling exponents, carry the temperature dependence. At 12 mK the frozen model gives 0.49, below the measured 0.73-0.85.

## 3. Which topological orders allow the e/2 scenario

Take the sixteen orders with Chern number `C`, `N = floor(|C|/2)` neutral bosons, and `psi = 1` for odd `C`, otherwise 0. Dimensions at the decoupled fixed point are `1/4` for `e/2` and `(|C|+1)/16` for `e/4` [4,5]. As in [2], let `g_c` multiply the charge part and `g_n` the neutral-boson part. The Majorana part is not renormalised. Then

    Delta_m >= m^2 g_c/16                              (m even; equality at m = 2)
    Delta_m >= m^2 g_c/16 + N g_n/8 + psi/16           (m odd; equality at m = 1)

for an excitation of charge `m e/4`.

**Proposition 3.** (a) For all `g_c, g_n > 0`, the smallest dimension belongs to charge `e/4` or `e/2`, never to `3e/4` or more. (b) Suppose `e/2` is leading at low energy and its conductance is mound-like (`Delta_2 > 1/2`). Then `g_c > 2` and `2N g_n + psi > 6`. This is impossible for `C = -1, 0, 1`: PH-Pfaffian, K = 8 and Pfaffian. For the anti-Pfaffian (`N = 1`, `psi = 1`) it needs `g_n > 5/2`.

*Proof.* (a) For even `m >= 4`, `Delta_m >= g_c > g_c/4 = Delta_2`. For odd `m >= 3`, `Delta_m - Delta_1 >= g_c/2 > 0`. (b) `Delta_2 = g_c/4 > 1/2` gives `g_c > 2`. `Delta_2 < Delta_1` gives `N g_n/8 + psi/16 > 3g_c/16 > 3/8`. With `N = 0` the left side is at most 1/16. QED

**Consequence.** Theorem 1 needs a large weight of charge `3e/4` or `e` at ~10 mK. Proposition 3(a) says that scaling does not favour such charges at low energy. Their weight must come from non-universal amplitudes. Part (b) also narrows the remark in [2] that the phenomenology is consistent with other models: it does not extend to `C = -1, 0, 1` under the same renormalisation rules.

## 4. Voltage dependence

Fig. 1c of [1] covers +-100 uV at 12 mK. The authors quote a slope charge 0.15e at high bias. That is below the smallest possible charge `e/4`. The cause is the current. `t` is a differential transmission, so the backscattered current is `I = int (1-t) dV`, not `V(1-t)`. In this trace `1-t` rises from 0.028 to about 0.09.

| V (uV) | 12 | 20 | 30 | 43 | 58 | 73 | 92 |
|---|---|---|---|---|---|---|---|
| e*, integrated current | 0.96 | 0.79 | 0.61 | 0.53 | 0.44 | 0.38 | 0.31 |
| e*, local t | 0.96 | 0.73 | 0.49 | 0.38 | 0.28 | 0.22 | 0.18 |
| excess over pure e/4 (1e-30 A^2/Hz) | 1.4 | 1.8 | 1.9 | 2.4 | 2.5 | 2.5 | 1.6 |

With the integrated current, `e*` falls smoothly toward `e/4` and does not cross it. No sub-`e/4` charge is needed. (Here `S = 2(1-R)[I q coth(qV/2T) - 2TR]` and no offset is removed.)

The excess over pure `e/4` tunneling saturates near 40-70 uV. The multi-charge current behaves the same way: its ratio between 92 and 43 uV is 0.72. The exponent `g_c = 2.8` of [2] predicts a ratio 3.9. A voltage-independent current, `Delta = 1/4`, fits the shape better, but it fails Theorems 1 and 2.

## 5. Edge heating

Suppose only `e/4` tunnels, and the bias heats the edge: `T_h^2 = T^2 + kappa V^2`. The added noise is `4 k_B (5/2)(e^2/h)(T_h - T)`. This is a one-parameter model.

- **10 and 46 mK.** One value, `kappa = 0.0256 mK^2/uV^2`, gives chi2 = 140 for 150 points. The heating is only 0.50 mK at 20 uV and 0.69 mK at 50 uV.
- **Energy budget.** Partition releases `(1/2)(e^2/h) t(1-t) V^2`. With heat current `c pi^2 k_B^2 T^2/(6h)`, the fit needs about 1.8 % of this power per unit central charge `c`.
- **76 mK.** The same `kappa` fails: chi2 = 250 for 48 points, against 55 with no heating.
- **High bias.** The same `kappa` predicts an excess of 37 at 92 uV and 12 mK. The data allow 1.6.

So constant-efficiency heating is excluded. Heating that saturates near 0.5 mK, and stops below 76 mK, is not excluded. A sub-mK rise is enough to imitate a charge of 0.8e at `t ~ 0.96`. The value of `kappa` depends on the assumption that the full 5/2 conductance is heated.

**Test that separates the two cases.** At low frequency, charge conservation at the constriction makes `I_T + I_R` equal to the incoming current. For tunneling of any charge from an unheated source, `S_TT + S_RR + 2 S_TR` therefore does not depend on bias. Source heating makes it depend on bias. Measuring both outputs and their cross-correlation decides the question. Reference [1] measured one output.

## 6. What a correct mechanism must do

Under H1-H4 the data require an extra noise source with these properties.

1. At ~10 mK and `t ~ 0.95`, at least about 0.3-0.4 of the backscattered current is in events with charge above `e/2`, if the largest charge is `e`. Otherwise the noise is not partition noise.
2. Its strength falls by at least 13 times from 46 to 76 mK, beyond any fixed-amplitude scaling law.
3. It saturates at 40-70 uV at 12 mK.
4. It is not the leading operator of the decoupled edge theory.

Properties 2 and 3 agree with the suggestion in [1] that bunches break up at higher energy. They do not prove it.

## 7. Open gaps

- No microscopic theory gives the amplitude suppression in property 2.
- H2 is not proved for edges with upstream modes. The anti-Pfaffian and PH-Pfaffian edges have them.
- H1 omits higher orders in tunneling. Mound-like conductance suggests that they weaken at low energy. No error bound is given.
- Proposition 3 assumes decoupled charge and neutral modes.
- The data are digitised from figures. Statistical errors use the point scatter; amplifier and calibration errors are not included.
- The strong-backscattering rise of `e*` (`t < 0.4`) is not treated.

## References (all read online)

1. M. Dolev, Y. Gross, Y. C. Chung, M. Heiblum, V. Umansky, D. Mahalu, Phys. Rev. B 81, 161303(R) (2010); arXiv:0911.3023.
2. M. Carrega, D. Ferraro, A. Braggio, N. Magnoli, M. Sassetti, Phys. Rev. Lett. 107, 146404 (2011); arXiv:1102.5666.
3. C. Wang, D. E. Feldman, Phys. Rev. B 84, 235315 (2011); arXiv:1104.2878.
4. K. K. W. Ma, D. E. Feldman, "The sixteenfold way and the quantum Hall effect at half-integer filling factors", arXiv:1904.02798.
5. "Fractional quantum Hall effect at the filling factor nu = 5/2", Encyclopedia of Condensed Matter Physics, 2nd ed.; arXiv:2208.07908 (Eq. 15 and Sec. 4.3.1).
6. S. Biswas et al., Nature Physics 18, 1476 (2022); arXiv:2111.05575. Low-temperature Fano factors attributed to neutral modes in the lowest Landau level. It lists 5/2 as a future test.
7. K. Iyer et al., "Photo-assisted shot noise probes multiple charge carriers in quantum Hall edges", arXiv:2502.15909.
8. NIST CODATA table, https://physics.nist.gov/cuu/Constants/Table/allascii.txt (values of e, h, k_B).
