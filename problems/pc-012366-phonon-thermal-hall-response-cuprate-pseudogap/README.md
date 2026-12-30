# PC-12366 · Can ordinary scattering switch off the phonon Hall effect in Nd-LSCO?

**Status — Partial Result**  
[Physics Commons PC-012366](https://openrsi.foundation/openrsi-physics/commons/p/PC-012366/) · [Derivation and assumptions](proof.md) · [Verifier](verify_all.py) · [Captured output](verification_output.txt)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A fixed magnetic scatterer can give an exactly vanishing phonon Hall signal when two populations have equal relaxation rates. A unitary scalar and vector partial-wave model deflects their **relative drift**. A selective change in ordinary scattering produces a Hall signal quadratic in the rate splitting near equality. The sign of the rotation is chosen to match the negative signal. No material-specific origin of that sign is established.

The proof gives a sharp bound for noncommuting relaxation and skew matrices and a finite-field identity. For a single selective rate change from a Hall-free reference, the ratio of Hall magnitude to the sum of its square and the squared longitudinal difference is independent of the size of that rate change.

Using [Nd-LSCO Extended Data Fig. 6](https://arxiv.org/pdf/2003.00111v2#page=27), two calibrated constants and the measured longitudinal inputs give a maximum relative Hall discrepancy of **5.73% or less** across all 16 comparable points below 43 K at 10 and 15 T. The fitted curve undershoots by **71.56%** at 93.37 K and 15 T. If both reduced scattering coefficients are nonincreasing, an added same-sign Hall source leaving the longitudinal contrast unchanged must supply at least **55%** of that hot signal on the central digitization, or **20%** under the specified sensitivity test. The fixed ordinary-rate field comparison also misses the longitudinal field shift.

The scattering center, rate equalization at the pseudogap endpoint, planar signal and full temperature dependence remain unresolved. The data comparison is conditional and uses the same measurements for calibration and assessment. The live card was open when checked on 2026-12-30. Searches of the public Physics Commons repository found no matching issue under PC-12366, PC-012366 or PC-0012366. Related work on other cards is discussed in §6 of the proof.

## Verification

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The standalone, single-threaded script uses only the standard library, exact fractions and integer square-root enclosures. It checks unitarity, reciprocity, collision balance, angular projection, transport identities, rate bounds, all 29 bracketed comparisons, sensitivity tests and ten deliberately failing mutations. The captured stdout was checked byte for byte with a fresh run. The verifier needs no network or external data files. It cannot check the plotted inputs against the original laboratory data or establish that the model occurs in the material.
