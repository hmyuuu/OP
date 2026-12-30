# PC-9932 · Angular constraints on ultracold KRb product branching

**Partial Result** for [PC-009932, Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-009932/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

The [experiment, Fig. S4 and Tables S2–S4](https://arxiv.org/pdf/2012.15842v1) gives enhancements of **1.8273** and **1.6546** over counting for (8,15) and (12,5). Both start at coupled rotation 7. Other product pairs carry the same angular labels at higher recoil energy. Those measurements bound how strongly an arbitrary common angular law can populate the two targets.

The sharp minimum factor by which some shared channel intensity must be allowed to *decrease* with increasing recoil is **2.66748** at the measured centers. This includes conservative within-pair transmission losses. It remains **1.49436** when all 56 nonthreshold measurements can move by twice their error scales plus a digitization allowance. The argument allows a separate function for every coupled rotation and orbital angular momentum.

A second result concerns a common monotone source followed by **one conservative interaction between two product pairs**, at unit escape. The only possible transfer in the two-scale box is **(6,17) → (12,5)**. A direct exchange between the two named anomalies cannot work. An explicit angular-channel swap fits their centers, preserves total flux, and fits the other 54 nonthreshold rows within 1.433 error scales plus the allowance.

With both targets centered and the other rows in the two-scale box, the model makes two sharp predictions.

- At least 3.5064 percentage points in the plot's intensity units must move into (12,5), accounting for 88.63% of its signal.
- At least 66.30% of (8,15) must emerge with orbital angular momentum of 20 or more. A one-channel donor must have coupled rotation 22 or 23.

The [proof](proof.md) gives exact witnesses, a direct angular coupling calculation, and a separate exploratory count test. Sections 2–3 establish the bounds, §4 constructs the transfer, and §5 gives a strength test for an isolated interaction.

## Scope

The assignment of a unique donor holds under the stated restriction to one pair of interacting blocks. The common source is fitted and flexible. A physical potential has yet to reproduce that source, the required transfer strength and the isolation of the two channels. The analysis does not identify the actual microscopic mechanism. The normalized observations are digitized from public vector graphics. The error boxes are deterministic tolerances. The count diagnostic additionally assumes independent fluctuations and fixed exposure ratios reconstructed from the paper.

On 2026-12-30 the canonical card showed open status. Searches of the [public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-9932](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9932%22), [PC-009932](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009932%22) and the exact title phrase “Nonstatistical rotational branching” returned no matches. This check is limited to the available index. No submission was made.

## Reproduce

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded and uses only the Python standard library. It has no network, external file, solver or random-number dependency. The script checks all rows of each certificate with exact arithmetic, scans 19,740 angular terms, bounds a continuous nuisance-parameter test by rational enclosures, and requires nine negative controls to fail. The final line is `PASS`.

[verification_output.txt](verification_output.txt) is the exact stdout. To compare directly without writing another file, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```
