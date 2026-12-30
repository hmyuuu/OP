# PC-10725 · Two commuting twists from a filtered embedding tensor

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For a 108-dimensional linear sector of the four-dimensional maximal-supergravity embedding tensor, [the proof](proof.md) gives a necessary and sufficient test for a finite Minkowski vacuum. The sector consists of degrees at least two in the six-dimensional grading of split $E_7$. After the alternating $GL(2)$ component vanishes, the two twists must commute and preserve a common positive metric. The remaining spinor flux must lie in the sum of their images.

Every passing input has a projected tree double copy with matching signed internal momenta. The construction gives an electric frame, the gauge algebra, residual supersymmetry and the spin-resolved spectrum. Two examples with identical gravitino masses have different massless vector counts, 10 and 8. A fully broken rank-two example has 26 gauged generators and eight independent brackets among the broken generators.

The proof uses the classical embedding-tensor potential, exceptional field theory reduction and massless six-dimensional tree double copy as external inputs. The gauge factors use auxiliary modes in four dimensions. At any bounded multiplicity, two finite-rank Higgsed gauge theories suffice to extract all required ordered trees. A single finite four-dimensional pair at all multiplicities, loop closure and gaugings outside this sector remain open.

## Verification

Run from this directory with Python 3.10 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) uses only the Python standard library, integer and rational arithmetic, a single thread and no network. It reconstructs the linear sector, checks all 5,886 entries of the polarized potential, compares 90 frame directions with the embedding tensor and tests six spectra, including the scalar Hessian count. It checks 39,366 signed channels, 4,332 trace extractions and a massive four-point example. Seven mutations must fail. These finite checks support the derivation. The external theorems and the argument for arbitrary tree multiplicity require expert review.

[Recorded stdout](verification_output.txt) matches a fresh run byte for byte with exit code 0.

## Public record

The [canonical live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010725/) showed open on 2026-12-30. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments returned no matching issue for PC-10725, PC-010725 or PC-0010725 at the time checked. This search cannot establish priority. Section 2 of the proof describes related work and the specific contribution proposed here.
