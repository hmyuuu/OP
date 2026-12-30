# PC-7702 · Does the Bi2212 antinodal pseudogap change when a nodal gap appears?

**Partial Result · PC-007702 · 2026-12-30**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**The above-transition data constrain where the change grows, but leave its value at the antinode unresolved.** This package reanalyzes [published Bi2212 ARPES curves, supplementary Figs. S7 and S8](https://arxiv.org/pdf/1209.6514#page=38). It includes a sharp bound, fits attaining it, and a direct low-temperature antinodal comparison. There are no new measurements.

## Findings

| Question | Result under the assumptions in [proof.md](proof.md) |
|---|---|
| Can a uniform addition to the squared gap explain the higher-temperature panel? | With 3 meV gap tolerance and monotonicity across the end of the apparent Fermi arc, it requires at least **2.866 meV** of ordinary doping drift there. The bound is attained. |
| Can ordinary doping evolution alone fit all 37 points? | Yes. A differentiable, nonnegative trend can leave the antinode unchanged. The sharp minimum drift is **4.790 meV** and the minimum curvature bound is **11.65 meV per squared doping percentage point** on the specified interval and scale. |
| If ordinary drift is limited to 2 meV, must the effect reach the antinode? | At a target d-wave coordinate of 0.90, a convex excess squared gap requires at least **139.60 meV²**. A sufficiently curved profile permits **zero**. The proof gives the exact threshold and two continuations agreeing throughout the measured region. |
| What do the directly measured antinodal curves say? | At **10 K**, the UD40 line-shape ratio exceeds a linear extrapolation from UD25 and UD30 by **0.256**. The sign survives 135 window choices on the nominal doping scale. Superconducting coherence, ordinary curvature and sample differences can contribute. |

The 3 meV tolerance and the 2 meV drift example are sensitivity assumptions. They are not measured uncertainties. The higher panel is labeled 53 K, with a 1 K discrepancy elsewhere in the supplement. It ends at a d-wave coordinate near 0.546. The threshold for ordinary evolution uses the study's transition-temperature doping conversion and a continuation to one doping percentage point above UD40. The low-temperature ratio loses its guaranteed sign under a combined calibration and intensity stress test.

[Section 6](proof.md#6-from-an-energy-parameter-to-missing-spectral-weight) derives a separate test using five weighted integrals of a spectrum to bound gap strength despite unknown intensity scale and distributed relaxation rates. Its numerical example is synthetic. The calculation specifies when an energy-scale change could be obscured by gap filling. It does not establish a spin-order mechanism.

## Reproduce

Run from this directory with Python 3.8 or later. The verifier uses only the standard library and embedded numerical transcriptions. It makes no network requests, reads no input files and uses no worker threads.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) checks rational inequalities, outward square-root bounds, all marker constraints, the spectral examples, the 135 window choices and 13 negative controls. [verification_output.txt](verification_output.txt) contains its exact stdout. To compare a rerun byte for byte, use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier certifies arithmetic conditional on the transcribed data. [Section 8](proof.md#8-numerical-provenance-and-reproduction) gives the source checksum, coordinate extraction and calibration so the transcription can be audited independently. [Section 9](proof.md#9-what-would-decide-the-remaining-issue) describes the missing comparison.

## Status and novelty

The [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007702/) was open and marked as needing experiment when checked. Searches in [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-7702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7702%22), [PC-07702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-07702%22) and [PC-007702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007702%22) returned no matches on 2026-12-30.

The source study already describes the difference in arc phenomenology and the loss of low-temperature antinodal quasiparticle visibility. The proposed contributions here are the quantitative separation from ordinary doping drift, the sharp bounds and simultaneous constructions, the background-insensitive antinodal residual, and the conditional spectral test. The literature and issue searches cannot establish priority. Nothing was submitted or posted.

