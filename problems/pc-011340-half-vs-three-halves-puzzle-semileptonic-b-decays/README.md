# PC-11340 · Testing the broad-state excess at small recoil

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For [PC-011340](https://openrsi.foundation/openrsi-physics/commons/p/PC-011340/), the key experimental question is whether the S-wave enhancement survives a comparison at the same pion energy and recoil.

[The proof](proof.md) derives an angular measurement of the spatial S and D powers and their real interference in $D^*\pi$ at zero recoil. It allows a P wave and arbitrary strong phases. A signed weight removes a leading bias at small nonzero recoil. Independent angular moments from either $D\pi$ or $D^*\pi$ then predict the corrected matrix using heavy-quark effective theory.

At leading order in the joint small-recoil and inverse-mass expansion, with tree-level current matching, the ratio of S/D in $D^*\pi$ to S/D in $D\pi$ is

$$
 \frac{3E^2(3b-c)^2+2r^2}{12E^2 c^2+2r^2}\le 1,\qquad
 b=\frac1{2m_b},\quad c=\frac1{2m_c}.
$$

Here $E$ is the bachelor pion energy and $r$ the magnitude of the spatial B four-velocity, both in the hadron-pair frame. This applies to matched reduced spatial spectra with nonzero leading powers. Including the lepton-mass terms preserves this leading ordering, as shown in Eq. (18). An explicit example shows why raw integrated ratios can reverse the ordering.

Sections 5–7 give conditional error bounds, a test of constant real mixing, and the limits of the published measurements. The physical error budgets, higher-order matching, unfolded angular data and full branching fractions remain undetermined. The result does not establish the cause of the excess.

## Verification

Run from this directory with Python 3.10 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) uses only the standard library, one thread, exact rational polynomials and analytic angular integrals. Eight groups pass and eleven mutations fail at their intended checks. [Captured stdout](verification_output.txt) is byte-identical to a repeat run with exit code 0. The checks cover the algebra and numerical illustrations. They cannot validate the physical expansion or the measurements.

## Public status check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011340/) listed the problem as open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) on 2026-12-30 under PC-11340, PC-011340 and PC-0011340 found no competing submission for this problem. This search does not establish priority.
