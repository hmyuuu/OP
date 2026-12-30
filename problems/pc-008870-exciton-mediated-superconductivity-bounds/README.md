# PC-8870 · How much pairing can a remote electronic polarization supply?

**Partial Result** · [Live problem PC-008870](https://openrsi.foundation/openrsi-physics/commons/p/PC-008870/) · Condensed matter and superconductivity

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For an electron-doped MoSe₂ layer separated from neutral WSe₂ by hBN, the nominal scalar sheet model at 300 K limits the neighbor's incremental contribution to **less than 0.430** on a scale where pairing requires one. This bound allows the gap to change sign in both momentum and frequency. It uses an effective separation of at least 1 nm, relative permittivity 4.5 and an intrinsic screening-length cap of 4.5 nm. The model with the neighboring response removed must already supply more than 0.570 at onset.

Here dominance means supplying at least half the net pairing Rayleigh quotient at fixed normal propagators and fixed metallic polarization. The neighbor could still be indispensable in a system already close to pairing. No measurements of an actual transition are claimed.

## What is new

[The manuscript](proof.md) gives two complementary theorems.

| Question | Result | Scope |
|---|---|---|
| How much attraction can switching on the neighboring sheet supply? | Theorem A reduces the sharp supremum to an infinite frequency matrix. A single pole at each momentum maximizes it under static and second-moment budgets. | Full momentum, dynamic metallic screening, independent polarizable sheets and normalized single-particle spectral weight |
| Can a frequency- or angle-changing gap evade the net Coulomb constraint? | Theorem B computes the sharp supremum over the entire passive class (10), all angular harmonics and all densities passing the stiffness test for $21\le\eta\le12200$. It first crosses one at $12188.08347<\eta_c<12188.08348$. | Fermi-circle projection, symmetric energy shell and frozen Thomas–Fermi metallic screening, with $\eta=\mathrm{Ry}_*/(k_BT)$ |

Theorem A also gives a test with a dispersive background and unrestricted large-momentum response in equation (9). At 0.90 nm the static bound alone exceeds one half. With the nominal parameters and a 2 eV moment cap the maximum is below 0.493. The exact crossing in the relaxed optimization occurs between 3.87 and 3.88 eV.

For the illustrative mass $0.8m_e$ the two-species parabolic BKT bound requires more than $6.91\times10^{13}$ cm$^{-2}$ at 300 K. With the nominal permittivity, $\eta<21$, and the projected net pairing eigenvalue stays below 0.351173 even at densities passing this necessary test. The two theorems use different hypotheses. Their numerical bounds must not be combined additively.

## Evidence and limits

The [fabricated layer geometry](https://arxiv.org/abs/2209.14521), [WSe₂ optical modeling](https://arxiv.org/pdf/1709.00123) and [MoSe₂ cyclotron mass](https://arxiv.org/abs/1804.10104) motivate the example. They do not establish the response inequalities at every momentum and frequency or validate the single-band extrapolation. Section 6 of the manuscript separates those inputs from the modeling choices.

The missing step for the full problem is to establish pairing and finite-temperature coherence in a realizable ordinary-pressure structure. The mathematical extremizers are not candidate devices. The results do not cover general vertex corrections, exciton condensates with trion scattering, or three-dimensional phase coherence.

The live problem was open when checked on 2026-12-30. Searches of titles, bodies and comments in [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matching issues for `PC-8870`, `PC-08870` or `PC-008870`. This is a dated search result. Priority remains subject to expert review.

## Reproduction

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [verifier](verify_all.py) uses only standard-library integer and rational operations, one thread, no network and no data files. Its [saved stdout](verification_output.txt) includes both sides of the threshold tests, all 26 band cells, 1306 pole nodes plus analytic tails, direct small-block cross-checks and 11 rejected negative controls. A successful run ends in `PASS`. The verifier checks the numerical inequalities. The analytic proof, the BKT and response assumptions, literature comparison and material interpretation require human review.

