# PC-11662 · How profiling hadronization amplifies a thrust scale variation

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

In a two-parameter fit to 28 [ALEPH thrust bins](https://www.hepdata.net/record/ins636645) at eight energies, two prescriptions that agree through cubic order in the coupling give identical predictions at 91.2 GeV. Changing from a common renormalization scale to the collision energy changes the fitted reference coupling as follows.

| Weight model | Shift with the moment fixed | Shift with the moment refitted | Amplification |
|---|---:|---:|---:|
| Diagonal | +0.000447 | +0.004413 | 9.88× |
| Minimum overlap | +0.000586 | +0.003413 | 5.83× |

The [proof](proof.md) gives a second result for cumulative shifts. Over **all** profiles flat through $\tau=0.11$ with slope Lipschitz constant at most $40000/529$ on the fitted tail, the largest upward change across the four main fits is **0.002245** to six decimals. The verifier brackets the least curvature budget needed for a +0.0045 change in each fit. Applying a rising profile to the density and renormalizing reverses the sign seen for the cumulative shift in the paired tests.

These are conditional results for a massless fixed-order benchmark with one common experimental thrust definition and a first-order power correction. The curvature budget is a model choice. The scale contrast is a diagnostic of sensitivity. The analysis leaves the [full problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011662/) open, including resummation, other observables, detector effects and uncertainty coverage. It supplies no precision recommendation for $\alpha_s$.

## Verification

Run from this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) embeds the tabular inputs. It uses one thread, standard-library integers and rational arithmetic, with no network or external files. It checks the bin reconstruction, isolates global fit minima, bounds the running approximation, certifies the continuous profile bounds by polynomial signs and rejects seven mutations. [verification_output.txt](verification_output.txt) records the exact stdout of the successful run. Output digits describe numerical reproducibility within the model. The input measurements, perturbative coefficients and physics assumptions require external validation.

## Public record

Checked on 2026-12-30. The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011662/) was open. Searches of the [public submission tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11662, PC-011662 and PC-0011662 found no matching submission. [Issue 11662](https://github.com/OpenRSI-Foundation/physics-commons/issues/11662) concerns a different card. This search cannot establish priority.
