# PC-4498: why the O-center is dark in the comb spectrum of Th-229:CaF2

**Status: Partial Result.** This is a conditional refutation of light-induced quenching (LIQ) as the *necessary* cause.
It is not an experimental proof. Section 8 lists every gap.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. The question and the answer

The conjecture [M26] says: about 10^5 off-resonant comb modes quench the excited O-center, and this hides its fluorescence.

The conjecture cites three comb experiments: [Z24], [H25] and [O26]. We find:

1. **Only one published full-range comb scan exists among them, and its crystal was at 150(1) K [Z24].**
   The O-center line is not 1 MHz wide at that temperature. Fluorine hops broaden it to about 100 MHz [P26].
   The comb mode spacing is 75 MHz. The comb folds the line into an almost flat pedestal.
   Predicted pedestal: about 1.0 count/s. Predicted structure on it: at most 0.18 count/s.
   The point scatter of the scan is 1.85 counts/s. **The O-center is invisible with zero LIQ.**
2. **The other two experiments scanned D-center lines only.** At 293 K the O line is at least 8.6 MHz away from each scanned line, modulo f_rep.
3. **LIQ is a weaker explanation for the 150 K scan.** With LIQ rates measured in the same crystal, a 1 MHz O line would still be visible.
   With the larger rates of crystal C10 it would be visible at nominal sensitivity (6.2 sigma), but not under every stress test (2.3 sigma).
4. **The number of comb modes does not matter for linear LIQ.** Only the total photon flux matters (Proposition 3).
5. **One experiment separates the two causes.** Motional collapse makes the O signal grow on warming. LIQ makes it shrink on warming.

So the published non-observation is not evidence for LIQ. LIQ of the O-center is real [Hi25], but it is not needed here.

## 2. Inputs

| Quantity | Value | Source |
|---|---|---|
| Crystal temperature, "during all scans" | 150(1) K | [Z24] Methods |
| Comb | f_rep = 75.054 MHz, f_CEO = -8 MHz, 7th harmonic, ~200 uW on target, ~1 nW per mode, 0.2 mm beam | [Z24] |
| Cycle | 400 s irradiation, 200 s detection | [Z24] |
| D lines at 150 K and 293 K | Table I | [H25] |
| O line at 294.7 K | 2020407387.532(14) MHz, FWHM 1.062(37) MHz | [M26] |
| O center shift | -6.87(14) kHz/K, continued linearly to 98 K | [P26] |
| Hop rate per path | k = 2.6e12 exp(-131.9 meV / k_B T) 1/s; crossover 153(4)(5) K | [P26] |
| Frozen gradient | V_zz = -77.2(5) V/A^2, axial; Q_g = 3.11 b; Q_e/Q_g = 0.57003 | [P26], [Z24] |
| Site shares in crystal X2 | O 34.8 %, D 58.6 % | [Hi25] |
| Area ratio O/d in absorption | 3.57 | from Table I of [M26] |
| Lifetime under 405 nm light, X2 | O about 107 s, D about 394 s | [Hi25] Fig. 3b, digitised; [S26] quotes ~100 and ~390 |
| Lifetime under 148 nm light, 0.2 mW, 0.5 mm spot | C10 at 148 K: 402(52) s; X2 at 223 K: 583(52) s | [S25] Fig. 5, digitised |

[Z24] used a piece of crystal X2. [M26], [Hi25] and [P26] also used X2.
C10 holds 72.6 % O and 26.4 % D [Hi25], so C10 data mostly show O-center LIQ.

**Digitised scan.** Fig. 2 of the arXiv version of [Z24] is a vector graphic. We read the marker centers from the drawing commands and calibrated them on the axis ticks.
The step is 8.9 mHz in f_rep, which is 240 kHz at 148 nm. This equals the step stated in the text.
The verifier contains the points that are used.

## 3. Alias check

Mode n has frequency nu = n f_rep + 7 f_CEO. A line at nu appears at f_rep = (nu + 56 MHz)/n.

At 150 K this gives offsets (from 75 054 000 Hz) of a 7.182, c 7.662, b 7.735, d 7.996 Hz.
The four strong published peaks are at 7.179, 7.658, 7.736, 7.999 Hz. The map is correct.

The O center extrapolates to 388.526 MHz at 150 K, which is the offset **8.282 Hz**.
This is inside the scanned range 5.65 to 8.40 Hz and more than 6 MHz from every D line in that range. (Line e has a further alias at 8.477 Hz, outside the range and 5.2 MHz away.)
So a narrow O line would have been seen by the scan. No missing-coverage argument works for [Z24].

At 293 K the distances modulo f_rep from O to the lines a, b, c, d are all at least 8.6 MHz.
The windows plotted in [H25] are 3 MHz wide. [O26] reports lines b and c only.
**Side result:** at 293 K the O line falls within 0.16 MHz of the weak line e, modulo f_rep. [H25] did not scan e at 293 K.

## 4. The comb samples the coherence only at multiples of 1/f_rep

Let S(nu) be the normalised excitation spectrum of one site, and C(t) its correlation function: S(nu) = integral C(t) exp(2 pi i nu t) dt, with C(0) = 1 and C(-t) = C(t)*.

**Proposition 1.** Let the comb have spacing f, and let the mode power be constant over the width of S. Let C be continuous, with S and its folded sum regular enough for Poisson summation (exponential decay of C suffices). Then the excitation rate at comb offset x is proportional to

    S_f(x) = sum_n S(x + n f) = (1/f) [ 1 + 2 Re sum_{m>=1} C(m/f) exp(2 pi i m x / f) ].

Hence |S_f(x)/<S_f> - 1| <= B, with B = 2 sum_{m>=1} |C(m/f)|, for every x.

*Proof.* The drive is weak (excited fraction far below 1), so rates of the modes add. The first equality is Poisson summation. The mean over one period is 1/f, because S has unit area. The triangle inequality gives the bound. QED

The bound does not depend on the line center. Any further independent static broadening multiplies C(t) by a factor of modulus at most 1. So it can only lower the bound.
The mode envelope of [Z24] is about 1 nm (about 14 THz) wide. The O spectrum is a few hundred MHz wide. The constant-power condition holds.

**The O-center coherence.** We use the four-orientation stochastic Liouville equation of [P26]. The coherence block of orientation n obeys

    d rho_n / dt = -(i/hbar)(H_n^e rho_n - rho_n H_n^g) - 3k rho_n + k sum_{m != n} rho_m.

H_n is the axial quadrupole Hamiltonian along one of the four <111> axes. Then C(t) = <T| exp(Mt) |T>, where T is the normalised M1 operator.

**Proposition 2.** (a) exp(Mt) is a contraction in the Hilbert-Schmidt norm. (b) For q = 0 polarisation along a cube axis, the 96-dimensional problem reduces to a 24-dimensional one. (c) The result is the same for every polarisation.

*Proof.* (a) M = D + K. D is a commutator term and is anti-Hermitian. K has the eigenvalues 0 and -4k. So d||x||^2/dt = 2 Re <x|Kx> <= 0.
(b) The group D2 = {1, C2x, C2y, C2z} permutes the four axes simply transitively. T_0 has the characters (-1, -1, +1) under the three rotations. So rho_n = chi(n) U_n rho_1 U_n^dagger at all times. Substitution closes the equation on rho_1.
(c) The response is a rank-2 tensor that is invariant under the cubic rotation group T. Such a tensor is a multiple of the identity. QED

**Rigorous evaluation.** The verifier evaluates exp(M/f) by a Taylor series in 160-bit fixed point. It carries an explicit error bound for rounding, truncation and matrix entries.
Ten terms of the sum are enclosed directly. For the tail we compute A = exp(M/f), the matrix A^8 and its Frobenius norm g.
By (a), |tail| <= 2 * 8 ||A^10 T|| / (1 - g).

| T in the hop law (K) | k (1/s) | certified B |
|---|---|---|
| 140 | 4.64e7 | 0.631 |
| 143 | 5.84e7 | 0.468 |
| 146 | 7.28e7 | 0.329 |
| **150** | **9.62e7** | **0.182** |
| 153 | 1.18e8 | 0.102 |
| 157 | 1.52e8 | 0.055 |
| 160 | 1.82e8 | 0.087 |
| 165 | 2.43e8 | 0.195 |
| 170 | 3.20e8 | 0.353 |

(Values rounded up.) The published crossover error is 4 K statistical plus 5 K systematic. The table covers +-10 K around 150 K and more on the warm side.
The bounds are certified at these nine rates. They are not certified for every rate between them.

**Independent check of the model.** Our code gives a static rms spread of 72.06 MHz ([P26]: 72.10 MHz). It gives FWHM 1.12 MHz at 293 K, 16 MHz at 196 K and 0.153 MHz at 473 K ([P26]: about 1.1, 15 and 0.16 MHz).

## 5. Collapse alone explains the scan

The observed area of line d in the weaker survey pass, times the ratio O/d = 3.57, gives the O area. Divided by 75.054 MHz, this is the pedestal:

- pedestal 0.98 count/s,
- structure at most 0.18 count/s at the 150 K rate, and at most 0.62 count/s at the other listed rates.

The point scatter is 1.85 counts/s. The background drifts by about 20 counts/s across the scan. Neither the pedestal nor the structure can be seen.
The most sensitive passes over the D lines are up to about three times more sensitive. Even then the structure at the 150 K rate stays below 0.6 count/s.
This holds with zero LIQ. **LIQ is therefore not necessary for the non-observation.** It also follows that the scan cannot measure O-center LIQ.

## 6. Would LIQ alone explain the scan?

Now drop the collapse. Assume a static O line of 1.06 MHz at 150 K.

**The data.** A least-squares fit (line plus Lorentzian, exact rational arithmetic) at 8.282 Hz gives an amplitude of 0.3 +- 1.9 counts/s MHz.
An unquenched line should give 44.8. So something removed the line. Only the cause is open.

**Proposition 3 (rate equation).** Let LIQ be linear in flux, with a response that is broad compared with the comb structure. Then the quenching rate is q = integral sigma(nu) Phi(nu) dnu, approximately sigma times the total flux. It does not depend on how many modes carry that flux.
For an irradiation time T and radiative rate g, the excited population relative to the case without LIQ is

    F(q) = Y(q)/Y(0),  Y(q) = integral_0^T exp(-(g+q)s) ds = (1 - exp(-(g+q)T))/(g+q).

F is strictly decreasing in q. So "LIQ hides the line" is equivalent to q >= q_hide for one threshold q_hide.

*Proof.* The weak drive W creates population W ds, and each part decays at rate g + q while the light is on. The integrand decreases with q. QED

Support for the premise: [S25] finds approximately linear power scaling, no wavelength dependence from 148 to 420 nm, and the same behaviour for CW and pulsed light.

**The rate at 150 K.** [S25] used 0.2 mW in a 0.5 mm spot. [Z24] had 0.2 mW in a 0.2 mm spot. We scale by the intensity ratio 6.25.
We convert the measured mixture rate into an O-only rate with the site shares and the site ratio q_O/q_D = 8.2 from [Hi25].

| Scenario | q_O (1/s) | F | expected amplitude | sigma: nominal | center free +-1.1 MHz | weakest pass |
|---|---|---|---|---|---|---|
| X2 at 223 K (same crystal, warmer) | 1.3e-3 | 0.81 | 36.1 | 13.1 | 9.2 | 4.6 |
| C10 at 148 K | 7.2e-3 | 0.37 | 16.6 | 6.2 | 3.1 | 2.3 |
| C10 at 148 K, lifetime lowered by 1 sigma | 1.04e-2 | 0.28 | 12.5 | 4.7 | 1.8 | 1.8 |

LIQ grows with temperature. So the X2 value at 223 K overestimates X2 at 150 K, apart from its measurement error.
The rate that hides the line is q_hide = 0.031 1/s at the predicted center. This is 4.2 times the C10-scaled rate and 24 times the X2-scaled rate.
If the center may move by 1.1 MHz, q_hide = 0.011 1/s, and the factors are 1.5 and 8.7.

"Weakest pass" means this: the comb signal differs between passes over the same lines. The weakest pass over line b is about three times less sensitive than the pass over line d. The sensitivity in the O window is not known independently.

**Conclusion of this section.** With same-crystal rates, LIQ is not sufficient under each single stress test. With C10 rates, it is not sufficient at nominal values, but this is not robust.

## 7. A decisive test

Peak ratio O/b in a comb scan with f_rep near 75.054 MHz (floating-point model):

| T (K) | O width with 0.30 MHz resolution (MHz) | O/b without LIQ |
|---|---|---|
| 229 | 5.1 | 0.11 |
| 260 | 2.5 | 0.23 |
| 293 | 1.4 | 0.40 |
| 350 | 0.8 | 0.72 |

At 293 K, LIQ multiplies the ratio by 0.54 (X2 rates) to 0.17 (C10 rates). This leaves 0.21 to 0.07.

- **Collapse:** the O signal appears on warming. It vanishes near 150 K. Below about 110 K it returns as separate quadrupole lines.
- **LIQ as the cause:** the O signal appears on *cooling*, because LIQ freezes out near 100 K [S25]. It stays a single line near 388 MHz.
- **Where to look:** at 293 K, scan 8.22 to 8.27 Hz (center 8.245 Hz, or 5.457 Hz). Line e lies under the O line there, with less than a tenth of the strength of b.
- **To measure LIQ:** repeat the 293 K scan at two comb powers. The O/b ratio changes with power only through LIQ.

## 8. Gaps and assumptions

1. **No new experiment.** The card says that new data are needed. The test in Section 7 has not been done.
2. **The main result depends on [P26].** That is a December 2026 preprint. We rely on its hop rate, its frozen gradient and the C3v model. [W26] gives an independent calculation with a similar barrier (136-150 meV).
3. **Crystal temperature.** The sensor of [Z24] was on the mount. A crystal above about 180 K or below about 135 K would weaken Section 5.
4. **LIQ transfer between crystals and beams.** Spot-size definitions differ between papers. A three times higher intensity lowers the C10 exclusion to 2.6 sigma. Light of other harmonics on the crystal is not included.
5. **Pass-to-pass sensitivity** of the digitised scan is not documented. See the stress column.
6. **O center at 150 K** comes from a linear extrapolation. The center-free fits cover +-1.1 MHz.
7. **Scan windows of [O26]** are not stated numerically in the text we read. We rely on the fact that it reports lines b and c only.
8. **The two weak unassigned peaks of [Z24]** (6.37 and 6.84 Hz) are not explained here. They are at least 23 MHz from the predicted O position.
9. The bound B is certified at nine hop rates, not on the full interval.

## 9. What is new and what is not

Known before: motional narrowing and collapse of the O line, including "practically invisible" near 153 K in CW absorption [P26]; site-dependent LIQ [Hi25]; LIQ freeze-out on cooling [S25].

New here, as far as our search shows: the link between the 150 K comb scan and the collapse; the folding bound with certified values; the alias analysis, including the O/e coincidence; the upper limit from the published scan; the LIQ budget with stress tests; the opposite-sign temperature test.
We searched arXiv, the web and the Physics Commons repository on 2026-12-31. We found no earlier statement of this explanation and no competing PC-4498 submission.

## 10. References (all opened)

- [Z24] C. Zhang et al., Nature 633, 63 (2024), arXiv:2406.18719
- [H25] J. S. Higgins et al., Phys. Rev. Lett. 134, 113801 (2025), arXiv:2409.11590
- [O26] T. Ooi et al., Nature 650, 72 (2026), arXiv:2507.01180
- [M26] I. Morawetz et al., Nature (2026), arXiv:2604.16640
- [P26] M. Pimon et al., arXiv:2612.15403
- [W26] H. Wang and R. Zhao, arXiv:2612.12630
- [Hi25] T. Hiraki et al., arXiv:2509.00041
- [S25] F. Schaden et al., Phys. Rev. Research 7, L022036 (2025), arXiv:2412.12339
- [S26] F. Schaden, PhD thesis, TU Wien (2026), repositum.tuwien.at, handle 20.500.12708/232877

The arXiv versions were read, not the journal versions.
