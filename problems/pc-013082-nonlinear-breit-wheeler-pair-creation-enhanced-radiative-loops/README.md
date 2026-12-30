# PC-013082 · Photon attenuation in a constant crossed field

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Proof and assumptions](proof.md) · [Offline verifier](verify_all.py) · [Recorded output](verification_output.txt)

For $0<\alpha\le1/128$ and $64\alpha\le g=\alpha\chi_\gamma^{2/3}\le4$, the Dyson chain of renormalized **one-loop** photon polarizations has exactly one simple pole per transverse mode in $|l^2|\le m^2\chi_\gamma^{2/3}$ at fixed $\chi_\gamma$. The proof retains the complex off-shell dependence of both scalar and polarization-dependent terms. It bounds the propagator after pole subtraction and the error in a finite-band, two-time decay estimate.

The pole width exceeds the on-shell one-loop width. Each mode crosses its leading high-field estimate exactly once as $g$ increases. With $\alpha=1/137$ as an exact benchmark, the pole contribution to attenuation per unit time is $m^2g\,w_p/k^0$ along the incident ray.

| Mode | On-shell width at $g=1$ | Pole width $w_p$ at $g=1$ | Crossing $g$ |
|---|---:|---:|---:|
| Along $Fk$ | 0.298827733 | 0.300047518 | 3.201127215 |
| Along the dual-field direction | 0.450584743 | 0.452780408 | 1.993295787 |

Values are rounded. The output gives enclosing intervals. The same ordering at $g=1$ survives inclusion of the non-pole spectrum in the specified band.

**Open gap.** This sums insertions on the propagating photon. It does not control the proper polarization corrections from internal photon chains, unstable charged propagators and higher vertices. Identifying the complete leading class and determining the full pair-production rate remain open.

## Verification

Run in this directory with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded standard-library verifier uses exact rationals and outward-rounded intervals, with no network or input files. It checks the numerical inequalities of the proof, encloses the poles, residues and crossings, and independently checks both on-shell imaginary parts by an Airy equation calculation. Six deliberately altered kernels must fail the Dyson residual test. Exit code 0 means these checks passed. The external QED input and analytic arguments require expert review.

## Card check

On 2026-12-30 the [live six-digit card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013082/) matched the supplied statement and was marked open. The shorter link returned 404. A search of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-13082`, `PC-013082` and `PC-0013082` found no competing submission. The two hits [#545](https://github.com/OpenRSI-Foundation/physics-commons/issues/545) and [#12785](https://github.com/OpenRSI-Foundation/physics-commons/issues/12785) concern other problems and cite arXiv 2512.13082. This search does not establish priority.

