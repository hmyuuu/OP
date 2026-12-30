# PC-12719 · Vacuum precondensation in a many-flavor meson matrix flow

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

A specified zero-temperature, dynamically bosonized SU(3) projection with a running Yukawa coupling, both independent quartics and a running determinant admits a transient condensate. For selected finite-scale matching data, the global minimum leaves the origin exactly once and returns exactly once. It stays at the origin for the entire infrared tail.

| Certified flavor range | Onset in $\log(k_0/k)$ | Restoration in $\log(k_0/k)$ |
|---|---|---|
| $9\pm0.0001$ | $(8/64,9/64)$ | $(38/64,39/64)$ |
| $10\pm0.0005$ | $(11/64,12/64)$ | $(18/64,19/64)$ |

At restoration the independent $\tau$ interaction changes the sign of the curvature flow relative to a radial potential with the same singlet shape, even when all mesons are counted. A separate local fold lies in $10.1700<n<10.1704$ for the central data. The analysis also bounds the sextic correction needed for an interacting fixed point at zero curvature for $n\ge9$ under the stated hypotheses.

**The physical question remains open.** The matching data are illustrative. Increasing just the starting meson curvature gives an entirely symmetric trajectory around nine flavors. No ultraviolet matching to massless QCD, physical conformal boundary, or integer in a physical precondensation interval is established. The three certified flavor ranges are separate.

## Verification

[proof.md](proof.md) gives the equations, assumptions, derivation, source links and interval proof. [verify_all.py](verify_all.py) uses standard-library integer and rational arithmetic with outward-rounded intervals, a single thread and no network or data files. Run from this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The expected exit code is 0. [verification_output.txt](verification_output.txt) contains the exact stdout. Checks include the algebra, signed crossings, sensitivity to flavor, trapping ellipsoids for all later scales and eight rejected mutations. The verifier checks the specified equations. The accuracy of the truncation for the physical theory is unquantified.

## Problem and prior work

The [live catalogue record for PC-012719](https://openrsi.foundation/openrsi-physics/data/commons/p/635.json) matched the supplied statement. The short path from the brief returned HTTP 404. The [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matches for PC-12719, PC-012719, PC-0012719 or the title phrase “Chiral precondensation” on 2026-12-30. This search does not establish priority. In particular [2608.23674v3](https://arxiv.org/html/2608.23674v3) already develops a two-invariant bosonized flow in the symmetric regime. The distinction and the inputs used here are detailed in Section 2 of the proof.

