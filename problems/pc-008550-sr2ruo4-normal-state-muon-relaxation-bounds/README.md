# PC-8550 · What can polarizing defects explain in normal Sr₂RuO₄?

**Partial Result** for [PC-008550](https://openrsi.foundation/openrsi-physics/commons/p/PC-008550/) · 2026-12-30

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

The published transverse-field rates put two familiar interpretations under pressure. In a continuum Poisson dipole model a frozen moment that flips sign without changing magnitude or axis leaves the linewidth invariant. If moments instead average rapidly and the linewidth tracks their mean polarizations, even mixtures of arbitrary independent spins with distributed nonnegative screening offsets fail a field-difference test on crystal B. The test permits arbitrary separate nonnegative field and temperature backgrounds.

A field can also **redistribute defects among configurations with different local fields**. This distinction gives a quantitative alternative and a way to test it.

| Evidence | Conditional result |
|---|---|
| Crystal A, four fields | A three-manifold dipole model lies within 1.86 plotted half-bars of all 49 points. Its cold c-axis magnetization should show an excess step of about 98 µT in μ₀M near 180 mT. |
| Crystal B, 80 and 200 mT | At two plotted half-bars plus a digitization pad, the smallest allowed cap on the moment of an independently reweighted equilibrium complex lies between 8.87 and 8.89 μB if the variable contribution grows or stays fixed with field. Allowing either sign of the change gives 3.40–3.41 μB. These limits allow independent constant offsets at each field and unrestricted total width. |
| Crystal B, longitudinal field at 2 K | In any positive sum of Lorentzian spectral terms meeting the same boxes, at least 42.107% of the rate at 0.075 mT comes from half-fields below 1 mT. An explicit mixture comes within 0.013 percentage points of that limit. |

On A, the model's half-occupation temperature rises from 1.20 K at 80 mT to 1.71 K at 200 mT. On B, the 200 mT peak near 1 K rules out this entire single-species model with one nonmagnetic energy under the same tolerance, even after refitting. Repeating that scan is a priority. The LF measurement does not establish that the low-temperature TF increment has the same origin. The actual defect species and a common microscopic explanation remain unresolved.

## Evidence and scope

The analysis uses the vector symbols and error paths of [arXiv:2611.27240v1, Figs. 5 and 6b](https://arxiv.org/pdf/2611.27240#page=6). It includes all 82 normal-state TF and 11 normal-state LF symbols in those panels. Rates are in units of 0.001 per microsecond. The main tolerance is twice the plotted half-bar plus 0.12 of these units per point, at matched nominal temperatures. These are deterministic compatibility tests. No confidence level is assigned. The raw decay histograms, calibration errors and fit covariance were unavailable. The model search and contrasts used the same figures being tested.

The live card agreed with the supplied problem. Searches in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [openrsi-physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) for PC-8550, PC-08550 and PC-008550 returned no indexed matches when checked. [Issue 7049](https://github.com/OpenRSI-Foundation/physics-commons/issues/7049) addresses a neighboring muon-motion question. The searches cannot establish priority.

## Reproduce

Read [proof.md](proof.md) for the hypotheses, derivations, plot extraction, sharpness construction, sensitivity analysis and proposed experimental tests. [verify_all.py](verify_all.py) includes the coordinate table and needs only Python 3.9 or newer. It is offline and single-threaded.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verification_output.txt](verification_output.txt) contains the exact standard output. Eight deliberate mutations must be rejected. Computation checks the supplied inputs and certificates. The continuous proofs and experimental assumptions require expert review.
