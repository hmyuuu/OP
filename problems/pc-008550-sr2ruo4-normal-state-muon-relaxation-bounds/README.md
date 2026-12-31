# PC-8550 · What can polarizing defects explain in normal Sr₂RuO₄?

**Partial Result** for [PC-008550](https://openrsi.foundation/openrsi-physics/commons/p/PC-008550/) · Revision 2, 2026-12-31

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Revision 2 in brief

Review asked me to compare the crystal A model of version 1 with published magnetization of pure Sr₂RuO₄. The model fails the comparison and is **withdrawn**. The rigorous results on crystal B, the crystal A contrast and the LF bound are unchanged. [REVISION_SUMMARY.md](REVISION_SUMMARY.md) gives the point-by-point reply.

## Main finding

The published transverse-field rates put two familiar interpretations under pressure. In a continuum Poisson dipole model a frozen moment that flips sign without changing magnitude or axis leaves the linewidth invariant. If moments instead average rapidly and the linewidth tracks their mean polarizations, even mixtures of arbitrary independent spins with distributed nonnegative screening offsets fail a field-difference test on crystal B. The test permits arbitrary separate nonnegative field and temperature backgrounds.

A field can also **redistribute defects among configurations with different local fields**. These tests do not exclude that mechanism. Sharp necessary conditions for it on crystal B are given below. Version 1 also gave one explicit realization for crystal A. That realization is now withdrawn, because its magnetization disagrees with published data on pure Sr₂RuO₄. No explicit realization is proposed in this revision. Any future one must pass the same magnetization check.

| Evidence | Conditional result |
|---|---|
| Crystal A, four fields | A contrast of four rates is positive by at least 2.622 rate units at two plotted half-bars plus pad. Additive monotone scaling in $B/(T+\theta)$ would make it nonpositive, if the field background does not decrease from 80 to 200 mT and the temperature background does not increase on warming. |
| Crystal B, 80 and 200 mT | At two plotted half-bars plus a digitization pad, the smallest allowed cap on the moment of an independently reweighted equilibrium complex lies between 8.87 and 8.89 μB if the variable contribution grows or stays fixed with field. Allowing either sign of the change gives 3.40–3.41 μB. These limits allow independent constant offsets at each field and unrestricted total width. |
| Crystal B, longitudinal field at 2 K | In any positive sum of Lorentzian spectral terms meeting the same boxes, at least 42.107% of the rate at 0.075 mT comes from half-fields below 1 mT. An explicit mixture comes within 0.013 percentage points of that limit. |
| Withdrawn: version-1 model for crystal A | At 10 kOe its width-fixed defect density makes $M/H$ rise by at least 0.287 (H∥c) and 0.276 (every in-plane direction) in $10^{-3}$ emu/mol, from any temperature at or above 9.5 K to any at or below 2.25 K. [Fig. 1 of arXiv:cond-mat/0101367](https://arxiv.org/pdf/cond-mat/0101367v1#page=6) shows at most 0.180 and 0.117 for pure Sr₂RuO₄ in the same windows, with pads. The ratios are at least 1.59 and 2.36. |

The reviewer's estimates are confirmed. Between exactly 10 K and 2 K the model gives 0.2985–0.3009 for H∥c and 0.4283–0.4319 for H∥[100]. Along [110] it gives 0.2946–0.2971. The published pure-crystal rise is 0.140 (H∥c) and 0.077 (H∥ab) before padding. Consistency would need at least one of three things, or a combination with the same effect. The host susceptibility could fall on cooling by at least 0.107 and 0.159. The muon coupling could be at least 1.59 and 2.36 times stronger than a point dipole. Or crystal A could have a much larger Curie-like term than the published pure crystal. I assume none of these, so the model is not a viable explanation of pure Sr₂RuO₄. The μSR preprint reports dc magnetization of pieces of its own growth rods in a supplement. That supplement is not in the public arXiv files, so crystal A itself could not be checked.

On B, the 200 mT peak near 1 K rules out any single-species model with one inactive energy and equal active widths under the same tolerance, even after refitting. Repeating that scan is a priority. The LF measurement does not establish that the low-temperature TF increment has the same origin. The actual defect species and a common microscopic explanation remain unresolved.

## Evidence and scope

The analysis uses the vector symbols and error paths of [arXiv:2611.27240v1, Figs. 5 and 6b](https://arxiv.org/pdf/2611.27240#page=6). It includes all 82 normal-state TF and 11 normal-state LF symbols in those panels. Rates are in units of 0.001 per microsecond. The main tolerance is twice the plotted half-bar plus 0.12 of these units per point, at matched nominal temperatures. The magnetization comparison uses the vector symbols of the pure-crystal curves in Fig. 1 of arXiv:cond-mat/0101367v1, with a pad of $0.02\times10^{-3}$ emu/mol per symbol. Molar volume comes from published neutron lattice constants. These are deterministic compatibility tests. No confidence level is assigned. The raw decay histograms, calibration errors and fit covariance were unavailable. The model search and contrasts used the same figures being tested.

The live card agreed with the supplied problem. Searches in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [openrsi-physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) for PC-8550, PC-08550 and PC-008550 returned no indexed matches when checked for version 1. These searches were not repeated for this revision. [Issue 7049](https://github.com/OpenRSI-Foundation/physics-commons/issues/7049) addresses a neighboring muon-motion question. The searches cannot establish priority.

## Reproduce

Read [proof.md](proof.md) for the hypotheses, derivations, plot extraction, sharpness construction, magnetization comparison and proposed experimental tests. [verify_all.py](verify_all.py) includes both coordinate tables and needs only Python 3.9 or newer. It is offline and single-threaded.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verification_output.txt](verification_output.txt) contains the exact standard output. Twelve deliberate mutations must be rejected. Computation checks the supplied inputs and certificates. The continuous proofs, including the temperature-monotonicity lemma of Section 5.2, and the experimental assumptions require expert review.
