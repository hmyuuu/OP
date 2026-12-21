# PC-6525 — rigorous partial solution and experimental design

## Status

**STATUS: PARTIAL.** The linked literature establishes a viable electron–cathodoluminescence (CL) pair source and gives theoretical EPR criteria, but it does not report the two conditional-variance measurements required for a Reid steering violation. The result below is a loss-aware design certificate and a reproducible statistical plan, not a claim that the open experiment has already been performed.

## Source audit

The three primary links in PROBLEM.md were read before constructing the certificate.

* [Ghost Imaging with Free Electron-Photon Pairs, arXiv:2509.14950v3](https://arxiv.org/abs/2509.14950) reports a 200-keV TEM, a 50-nm Si membrane, energy filtering of 2–3 eV, and coincidence selection in a fixed time window of ±25 ns after an offset correction. It reports more than 100,000 coincidence events in six hours and a fitted source-plane position resolution of 2.03 ± 0.06 micrometres FWHM, or sigma_x = 0.87 ± 0.03 micrometres. The paper demonstrates ghost imaging. It does not report a photon momentum measurement, a momentum conditional variance, or a Reid steering statistic, and explicitly presents EPR states as a future extension.
* [Electron–Photon Spatial Entanglement in Coherent Cathodoluminescence, arXiv:2605.23335v2](https://arxiv.org/abs/2605.23335) is theoretical. It defines an EPR-type product for the scattered state and states that a product below 1/4 certifies EPR correlation. Its conserved total-transverse-wavevector variance is the incident electron transverse-coherence variance. The paper also warns that its simplified luminescence spectrum is not a quantitative transition-radiation model.
* [Projection measurement of the comb basis through free-electron-photon interactions, arXiv:2608.10831v1](https://arxiv.org/abs/2608.10831) states Reid's inferred-variance criterion
  Delta_inf^2 X times Delta_inf^2 P >= |<[X,P]>|^2 / 4,
  and proposes free-electron/optical measurements that could violate it. It is a proposal for PINEM/FECBPM measurements, not a CL coincidence experiment.

Thus the strongest defensible conclusion from the linked sources is a quantitative feasibility target with a preregistered analysis, rather than an experimental steering observation.

## Steering statistic and coincidence rule

Use one transverse coordinate and calibrate variables so that [X,K] = i. For each of two randomly interleaved settings, estimate the electron from the photon with a calibrated linear predictor,

    Xhat_e = g_x X_gamma,     Khat_e = g_k K_gamma.

The inferred variances are the mean squared residuals after centering,

    V_X = E[(X_e - Xhat_e)^2],
    V_K = E[(K_e - Khat_e)^2].

These residual MSEs upper-bound the corresponding mean conditional variances because the conditional mean is the minimum-MSE predictor. Therefore V_X times V_K below 1/4 is sufficient for Reid steering.

A coincidence is accepted only when

    |t_e - t_gamma - tau_0| <= 25 ns,

where tau_0 is fixed from a calibration run. Keep the 2–3 eV electron energy filter and the delayed-window accidental estimate used in arXiv:2509.14950v3. The same gate, energy selection, dead-time cuts, and dark-count subtraction must be frozen before the two measurement settings are compared. Position and momentum measurements require separate predeclared photon-arm configurations, with the same pair-production and coincidence protocol.

## A concrete resolution budget

The verifier uses a pupil model with half-width B = 9/4, position readout noise d_x = 0.27, momentum readout noise d_k = 0.16, and momentum residual p = 0.46. In the stated micrometre and inverse-micrometre units,

    V_X = pi^2/(3 B^2) + d_x^2 = 0.722750496...
    V_K = p^2 + d_k^2 = 0.2372.

The resulting clean-model product is

    V_X V_K = 0.171436418... < 0.24 < 1/4.

The threshold pupil half-width for the loss-robust target V_X V_K < 0.24, using the same V_K and d_x, is between 1.8718 and 1.8719 in the model's pupil units. The proposed B = 2.25 therefore has margin. The detector budget also satisfies the exact three-sigma checks

    0.661^2 < 6 d_x^2 < 0.662^2,
    0.391^2 < 6 d_k^2 < 0.392^2.

The source's measured sigma_x = 0.87 ± 0.03 micrometres is a useful position-resolution benchmark. It is not, by itself, the conditional variance needed for steering, and no momentum benchmark is reported in the linked experimental paper.

## Detection losses and selection bias

A product computed only from whichever clicks survive two different losses can be made arbitrarily small by selection. The verifier therefore includes two checks.

1. For the restricted loss model used by the design, the exact convex-envelope certificate at efficiency ratio r = 2/3 gives the floor

       r/(1+r)^2 = 0.24.

   The steering claim must beat this floor after the documented efficiency correction, so the design target is V_X V_K < 0.24, stronger than merely quoting <1/4.
2. An unrestricted-loss negative control rejects the tempting claim that a selected product 0.01 at 50% efficiency is already a steering result. The lower bound is zero in that unrestricted model. Hence singles, coincidence counts, detector efficiencies, and accidental rates must be recorded and reported together with the accepted-pair statistic.

The loss certificate is deliberately conditional. It does not assert a loophole-free steering result for arbitrary uncharacterized losses. A final experiment should either close that loophole or state the restricted efficiency model and apply the corresponding floor.

## Statistical decision rule

Use at least N = 100,000 accepted pairs per setting in the design forecast. Report the two one-sided upper confidence limits for V_X and V_K, including calibration and detector-noise uncertainties, and reject the null only when their product is below 0.24. The design uses a gain-calibration box g in [0.99, 1.01]. With a 0.02 variance-estimation allowance, the conservative upper product is

    0.47^2 / 0.99^4 = 0.229961397... < 0.24.

At the worst gain in the box, the exact moment forecasts are

    E[Y_X] < 0.413,   E[Y_K] < 0.433,
    E[Y_X^2] < 0.512, E[Y_K^2] < 0.561,

where Y_X and Y_K are the squared residuals. A union-bound Chebyshev calculation in the verifier gives a clean-model failure probability below 0.022, hence forecast power above 0.978 for the stated design. These are model forecasts. They are not confidence intervals extracted from the present CL data.

For an auxiliary score audit, the exact rational certificate bounds the two spectral nuisance scores over the entire calibration interval c in [0.690, 0.724] by 0.83171 and 0.8276. At N = 200,000, the KL tail checks give type-I bounds below 10^(-9) for the stated cuts and type-II bounds below 10^(-2) for the stated alternatives. These score checks are ancillary and do not replace the two conditional-variance measurements.

## What verify_all.py proves

verify_all.py is standalone Python standard-library code. It uses exact rational arithmetic for the algebraic inequalities, interval enclosures for pi, trigonometric, exponential, logarithmic, and KL terms, and a Bernstein/de Casteljau positivity certificate for the spectral envelopes. It refuses optimized execution (python -O or python -OO) because those modes disable the safety guard. It contains two failing negative controls:

* the unrestricted-loss 50%-efficiency selected-product claim, and
* a spectral cap set below an explicit limiting Rayleigh quotient.

A successful run ends with PASS: all certificate checks and both negative controls. The script contains no experimental data and performs no simulation. Its output is captured verbatim in verification_output.txt.

## Bottom line

The linked experiment supplies the pair source, coincidence timing, energy filtering, and sub-micrometre position resolution needed for a follow-up. The rigorous design certificate shows that a momentum residual near 0.46 micrometre^(-1) with d_k <= 0.16 micrometre^(-1), a position residual near 0.723 micrometre^2, calibrated gains within 1%, and an explicitly declared loss model would be sufficient to obtain a loss-robust Reid product near 0.1714. The open step is to implement the photon momentum measurement and collect the two setting blocks with the stated corrections and uncertainty analysis. No existing linked source establishes that violation.

STATUS: PARTIAL
