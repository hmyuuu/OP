# PC-012444 · Pion and dilaton decay constants in a two-flavor Higgs sector

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

In the exact massless pion–dilaton limit, a separated scalar–pion product cancels the unknown response of the chiral condensate to a radial fluctuation. The leading two-particle contribution to a Euclidean correlator then gives \(r_2^2=(F_\pi/F_D)^2\). The ten-percent target is equivalent to this observable lying in \([0.81,1.21]\). For a scaling multiplet there is a fixed-separation formula that needs no input value of its scaling dimension. See [the derivation, §4.2](proof.md#42-canceling-the-order-parameter-response-at-the-two-particle-threshold).

Two further results give independent checks. A three-pion projection isolates the signed curvature \(1-r_2^2\). A mixed quark-number anomaly obstructs an exactly free dimension-one chiral order parameter under the stated conformal-branch and anomaly-matching assumptions. The near-limit obstruction requires explicit uniform bounds.

**Open gap.** No gauge group and representation have been shown to realize the target. The obstruction concerns one mechanism and does not exclude others. The long-distance formulas require a massless dilaton and the spectral and matching assumptions in [proof.md](proof.md).

## Verification

Run in this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The single-threaded verifier uses only standard-library integer and rational arithmetic, without file or network inputs. It checks the coordinate expansions, phase space, Euclidean moments, source cancellations, anomaly contraction and integral bounds. Fourteen deliberately incorrect variants must each fail at the intended check. The reference run exited with code 0 and its stdout is reproduced byte for byte in [verification_output.txt](verification_output.txt). These checks certify the displayed algebra only.

## Public cross-check

On 2026-12-30 the [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012444/) matched the supplied statement and showed open status. The shorter URL returned HTTP 404. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for the quoted strings PC-12444, PC-012444, PC-0012444 and “near-equal pion” returned no matches. This is a search snapshot, not a guarantee of priority.
