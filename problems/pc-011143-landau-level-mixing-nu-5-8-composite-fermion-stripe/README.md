# PC-11143 · Landau-level mixing and a density mode at 5/8

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons, problem PC-11143](https://openrsi.foundation/openrsi-physics/commons/p/PC-011143/) · [Collection DOI](https://doi.org/10.5281/zenodo.25305117) · [Experimental motivation](https://arxiv.org/html/2512.12913v1)

## Result

On a spin-polarized torus with 16 flux quanta, a ground-state crossing produces a pole in the static density response. Weak Landau-level mixing shifts this crossing in **opposite directions** at 5/8 and 3/8. The shift depends on virtual processes that a translation-invariant two-body softening within the lowest carrier level alone cannot reproduce.

The table gives the leading change in crossing aspect ratio per unit of Coulomb energy divided by the first excitation gap, for equally spaced levels. All virtual levels are included by calculation or bounds.

| Model | 5/8 | 3/8 |
|---|---|---|
| Bare Coulomb | [0.174, 0.181] | [−0.052, −0.045] |
| Coulomb softened over one magnetic length | [0.071028, 0.071029] | [−0.014218, −0.014217] |

The signs persist if each level of index n lies at least n/3 first gaps above the lowest level, keeping oscillator wavefunctions fixed. Lowering only the second excited level sufficiently reverses the 5/8 sign. The residue at a period near four magnetic lengths exceeds that near eleven by a factor greater than seven. Both probes couple to the same two states.

**Scope.** The calculation is local to a tuned finite-cell crossing and perturbative in mixing. It does not settle the strong-mixing GaAs phase, identify the mode as a composite-fermion stripe, predict a 100 mK scale, or explain the electron–hole transport contrast. The 3/8 comparison is a particle–hole symmetry control.

## Reproduction

From this directory run

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

[verify_all.py](verify_all.py) is offline, single-threaded and uses only the Python standard library. It constructs the magnetic-translation blocks, tests eigenvector residuals and spectral separation, contracts virtual transitions, checks dispersion and tail bounds, and rejects nine mutations. It uses integer fixed point with analytic error bounds and rational interval endpoints. The proof supplies the continuum and rounding arguments.

[verification_output.txt](verification_output.txt) contains the complete stdout. The successful run exits with code 0. [proof.md](proof.md) gives the theorem, assumptions, derivation, controls and remaining gap.

The live card was open when checked. A search of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11143, PC-011143 and PC-0011143 found no matching issue. This check cannot establish priority.
