# A delayed-choice fringe test and a measurement of coherence loss from 38 to 494 nm

**Partial Result for [PC-7961 (PC-007961)](https://openrsi.foundation/openrsi-physics/commons/p/PC-007961/) · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The empirical question remains open. This package gives a conditional experimental design and mathematical certificate. It contains no new particle measurements, inferred collapse rate or experimental exclusion.

## Main result

One phase grating and nine distinct pairs of flight times suffice for two tests at a nominal **24 million u**. Both use a 266 nm pitch, the same nominal 4.30 rad phase depth and signed Fourier components of individually recorded positions. One timing setting is common to the two tests. Use fresh releases for each test.

| Question | Construction | Certified conditional prediction |
|---|---|---|
| Can an arbitrary classical grating produce these fringes? | Randomly choose among six readout delays after the pulse. Combine ten signed harmonic measurements into a single score. | Every common positive distribution of outgoing positions and velocities under the stated transport bounds gives a mean of at least zero. Both quantum hypotheses give a corrected mean at most −0.216. |
| How much additional coherence is lost? | Cross two peak separations, 38 and 494 nm, with two timing ratios. Compare products of four signed fringe observations. | The mean is at least +0.0392 under linear quantum evolution with ordinary loss and at most −0.0394 under the chosen CSL model. |
| Can ordinary background shapes be removed? | An optional eight-cell scan combines three adjacent separation intervals. | Any stationary rate equal to a constant plus a quadratic on those intervals cancels exactly. The finite-sphere CSL contribution is between 0.003997 and 0.004348 per second. This needs tighter calibration. |

The proposed advance is the choice of refocused harmonics that makes every pair in a positive-definiteness test accessible at forward times, coupled to a timing design that separates response factors from interval integrals of the localization rate. The first test permits stochastic grating forces and correlations with the input particle. Its limits include uncalibrated post-pulse forces and selection by future readout setting. The second test has a finite-sample version that allows a mass mixture and correlations within each release. It still needs balance of mean responses and independent releases within each four-shot block.

The benchmark is Markovian mass-proportional continuous spontaneous localization (CSL) with correlation length 100 nm and rate 3 × 10⁻¹⁷ per second at reference mass one u. It is near the published [XENONnT radiation constraint](https://arxiv.org/pdf/2506.05507). The aim is to test spatial coherence directly. Ordinary unobserved kicks with exactly the same generator remain indistinguishable by any such fringe scan.

## What a measurement would require

The longest exposure lasts about 103.46 s. The plan calls for 22,500 witness shots and 15,000 four-shot blocks, or **82,500 releases** in total. The verified free-flight budget is below 29.055 days before resetting, calibration and other overheads. Under the stated conditions the probability of a wrong decision in either individual test is below 0.001. The bounds do not include the risk of a failed calibration.

Important unverified requirements include a ±0.5% mass window, nanometre-scale position and phase control, very low collision and thermal recoil rates, and at most 0.004 residual bias per signed mean. The proof gives a cryogenic budget and a shorter 1.2-million-u precursor with a maximum 2.62 m drop for the classical test alone. The precursor cannot deliver the same collapse sensitivity.

## Reproduce the certificate

Use Python 3 with the standard library. The verifier is single-threaded and offline. From this directory run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare directly with the stored transcript using

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A matching comparison prints nothing. The verifier uses exact rational intervals and explicit analytic remainder bounds. Nine negative controls must fail at the specified checks. A successful run certifies numerical implications of the stated hypotheses. The analytic derivations and the physical applicability of those hypotheses require separate review.

* [proof.md](proof.md) gives the observable and proof in Sections 2–4, physical and statistical bounds in Sections 5–6, and engineering requirements, failure modes and verification details in Sections 7–8.
* [verify_all.py](verify_all.py) is the standalone numerical verifier.
* [verification_output.txt](verification_output.txt) is its exact standard output.

## Public context

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007961/) was open and marked as requiring an experiment when checked on 30 December 2026. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-7961](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-7961%22), [PC-07961](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-07961%22) and [PC-007961](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-007961%22) returned no matching issue. A broader search found a [related submission on PC-310](https://github.com/OpenRSI-Foundation/physics-commons/issues/14837) concerning lower-mass sodium data. A search cannot prove priority.

The [published cluster measurement](https://www.nature.com/articles/s41586-025-09917-9), [one-pulse interferometer proposal](https://www.nature.com/articles/ncomms5788), [finite characteristic-function witnesses](https://arxiv.org/abs/1005.1665) and [near-field CSL inference study](https://arxiv.org/abs/2310.05763) supply the experimental and theoretical background. The specific timing inequalities, interval recovery and numerical margins are derived in the proof.
