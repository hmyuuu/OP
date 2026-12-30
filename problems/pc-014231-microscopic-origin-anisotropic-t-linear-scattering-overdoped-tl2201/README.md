# PC-14231 · Microscopic origin of anisotropic T-linear scattering in overdoped Tl2201

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the fitted rates require

A single commensurate scattering peak with fixed strength in cyclotron units cannot explain the observed doping trend by the fitted change of Fermi contour alone. The result holds in a cylindrical interlayer Boltzmann model with layer-uncorrelated scattering and no additional angular vertex. It covers all nonnegative decreasing profiles for either of two peak coordinates and their positive sums.

* **Doping.** For the $T_c=35$ and $17$ K samples at 40 K, keeping the peak shape fixed requires a strength ratio above **1.137** across the stated fit boxes if the cyclotron anisotropies differ by at most 0.03. With common anisotropy the bound is **1.206**. Five of six cross-sample comparisons separate over their full boxes. The 32 K versus 15b comparison separates only at central values in this test.
* **Angular shape.** For positive mixtures of overdamped modes fixed during a temperature scan, the linear coefficient from a constant-plus-linear-plus-quadratic fit obeys $B_{10^\circ}+B_{45^\circ}\ge0.90 B_{0^\circ}$. A pure positive $\cos^2(2\phi)$ coefficient gives about 0.883 on the left after normalization. Testing this small difference experimentally requires angular freedom beyond the fitted harmonic.
* **Temperature.** If the positive antinodal bath rate grows by at most a factor of 2.10 when temperature doubles, at least $23/28$ of its initial value must come from slow transfers as defined in [§5 of the proof](proof.md). This is a conditional prediction.

The [2007 data, Table I](https://arxiv.org/pdf/0708.2086) enter through fitted parameters. The analysis does not invert the raw ADMR sweeps. The strength includes phase space and normalization. The microscopic source of its variation and the actual scattering process remain open.

## Verification

[proof.md](proof.md) derives the inequalities and the numerical enclosures. [verify_all.py](verify_all.py) is a standalone, offline, single-threaded Python standard-library verifier using integers and exact fractions. Run it from this directory.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The [recorded stdout](verification_output.txt) covers 48 signed threshold sweeps, 144 polynomial certificates, the fit and temperature bounds, and eight rejected mutations. The numerical verifier checks the finite certificates. The analytic reductions and physical assumptions require expert review.

## Public status check

The [live card PC-014231](https://openrsi.foundation/openrsi-physics/commons/p/PC-014231/) showed open on 2026-12-30. A read-only [Physics Commons issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20Tl2201) covering titles, bodies and comments found no competing Tl2201 submission under PC-14231, PC-014231, PC-0014231 or Tl2201. One unpadded-ID hit concerned a different problem. This is a search record, with no claim of exhaustive priority.
