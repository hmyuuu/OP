# PC-008910 · Negative magnetoresistance in A15 La₄H₂₃ at 121 GPa

**Partial Result** · [Physics Commons PC-8910](https://openrsi.foundation/openrsi-physics/commons/p/PC-008910/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the published voltage establishes

At 4.5 K the [published pulsed-field trace, Fig. 3a](https://pmc.ncbi.nlm.nih.gov/articles/PMC11562835/) falls from 182.96 mΩ at 49 T to 130.88 mΩ at 67 T, a **28.47% drop**. The headline values of 185 and 115 mΩ compare different temperatures. The supplement's visible downsweep also shows a drop exceeding 20% across two unclipped windows, even allowing the line thickness and the specified vertical reading tolerance. Pickup and calibration uncertainties remain.

**Current redistribution can reproduce the sign, size and temperature range.** A four-resistor planar network fits all 301 sampled transfers while each local resistance is nondecreasing in both field and temperature. The arm values are inferred freely from the curves. This establishes ambiguity in the four-probe measurement. It supplies no evidence that this circuit describes the sample's actual microstructure.

The ambiguity comes with a sharp experimental test. Let P and Q denote the driving resistances of the current pair and the voltage pair, respectively, each measured with the other pair open. Write Δ for the change from the first condition to the last. Every reciprocal resistive network with local nonnegative magnetoresistance must have both increases nonnegative. At 4.5 K from 49 to 67 T, **√(ΔP ΔQ) must reach 42.09 mΩ** to account for the observed tail with ±5 mΩ allowed per transfer. This threshold is attainable. With nondecreasing local temperature dependence as well, six transfers force 170.23 mΩ across the full field–temperature grid. The tolerances are sensitivity tests, not inferred experimental error bars.

## Microscopic constraints

If the transfer is proportional to a bulk driving resistance, two further results follow.

| Model under test | Quantitative result |
|---|---|
| Metallic granular fluctuations suppressing the density of states | In the explicit Gaussian regime in §3 the 4.5 K drop is bounded by 5.53%. In a separate diffusive-sphere test, a 55–67 T fit needs diameter below 5.88 nm while the orbital field requires over 6.94 nm under the §4 assumptions. |
| Fixed monotone transport depression with near-free Zeeman splitting and positive orbital backgrounds | On 40, 49 and 64 T at 29.5 K the infimum of the maximum error is 4.749 mΩ. A 5 mΩ tolerance removes this three-point exclusion. |

The paper also gives matrix tests for general four-probe geometry. The contact-pair measurements needed to apply them are missing. Field-dependent gap suppression, nonperturbative grain physics, hydrogen-poor paths near localization, and experimental artifacts remain possible. The work does not select a unique microscopic cause.

## Files and reproduction

* [proof.md](proof.md) gives the data definitions, three theorems, circuit constructions, conditional inequalities, sensitivity analysis and proposed measurements. Section 7 records provenance and limitations.
* [verify_all.py](verify_all.py) embeds the coordinates of 14,806 plotted markers and 250 columns of the supplemental downsweep. Its default run is offline, single-threaded and standard-library only. The numerical checks use integer and rational arithmetic with outward intervals for transcendental functions.
* [verification_output.txt](verification_output.txt) contains the default run's stdout. The last 11 rejections are intentional negative controls.

Run in this directory with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The optional input modes compare the embedded coordinates to the exact public [journal PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11562835.1/PMC11562835.1.pdf) and [supplementary DOCX](https://pmc-oa-opendata.s3.amazonaws.com/PMC11562835.1/nwae149_supplemental_file.docx). Supply the corresponding file bytes on standard input with `--audit-pdf` or `--audit-supplement`. Both comparisons passed. Neither source is required for the default run. The article and supplement are credited at [DOI 10.1093/nsr/nwae149](https://doi.org/10.1093/nsr/nwae149) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The digitization and analysis are adaptations.

## Status and priority

The live card displayed open status. Public GitHub issue searches of [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [openrsi-physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) for PC-8910, PC-08910 and PC-008910 returned no matches during this work. Search results can change and cannot establish priority. The proposed results await expert review. Nothing was submitted online.
