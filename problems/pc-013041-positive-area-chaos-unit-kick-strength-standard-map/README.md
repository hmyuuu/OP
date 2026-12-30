# PC-13041 · A reversible metric bound at unit kick

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the deterministic sine map in [Physics Commons PC-13041](https://openrsi.foundation/openrsi-physics/commons/p/PC-013041/), the certified result is
$$
 0\le h_m(F)=\int\chi_+\,dm\le 0.081663501
 \quad\text{nats per iterate}.
$$

The area with limiting exponent at least 0.5 is at most 0.012943078.
At 0.8 the bound is 0.000711344. These estimates apply to normalized
Lebesgue area over the full torus. **Whether the exponent is positive
on any set of positive area remains open.**

The proof builds a metric in which one of the two reversing involutions
is an isometry. Exact polynomial integration bounds stretching by the
other involution. In this metric more than 20% of the torus has one-step
log stretch above 0.1. More than one ninth of initial points visit such
expanding cones with frequency above 10%. The cones may turn between
visits. Section 7 of [proof.md](proof.md) quantifies how much angular
cancellation zero entropy would require.

## Verification

Run from the directory containing [verify_all.py](verify_all.py).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

This single-threaded, offline Python 3 verifier reconstructs 230,400
vertex forms and checks the field, interpolation errors, exact quadrature
moments, patch coverage and theorem inequalities. It recomputes 30
patches by a second rational method and uses only the standard library.
Nine negative controls must fail for their specified reasons.
[verification_output.txt](verification_output.txt) records stdout.
The mathematical reduction and the external ergodic and entropy
theorems are described in the proof.

The canonical live card listed the problem as open on 2026-12-30.
Searches of the [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues)
for PC-13041, PC-013041 and PC-0013041 returned no matching issue at
the time of the check. This is a limited search for competing submissions.
