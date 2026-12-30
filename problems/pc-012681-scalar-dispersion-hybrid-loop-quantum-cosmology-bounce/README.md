# PC-12681 · Scalar dispersion near the hybrid loop quantum cosmology bounce

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What was proved

For a massless **test scalar** in the [fixed cubic loop Hamiltonian](https://arxiv.org/pdf/2101.07659), the derivation evaluates the signed inverse volume and gradient operators on Gauss-invariant vertices with edge spins zero or one half. The four- and six-edge nonzero-volume blocks give opposite inverse-volume signs at the same orientation.

With the mean cell volume set to $(ah)^3$ and constant comoving spacing $h$, matching the [kinetic hybrid bounce](https://arxiv.org/pdf/2402.08375) through order $k^2$ would give the entire band

$$
\omega_{\rm test}^2=s_H(\eta)+4h^{-2}\sum_i\sin^2(k_i h/2),
\qquad -\pi\le k_i h<\pi .
$$

The leading correction to $k^2$ is $-h^2\sum_i k_i^4/12$. The proof establishes when the required match is possible in the stated class of externally prescribed geometry states.

* With all spins one half, matching the positive mass and unit gradient speed simultaneously is impossible. Matching the mass alone forces at least **12.25%** worst-case error relative to $k^2$ in the spatial term on $|\mathbf k|h=1$ over $|t|\le t_*$, where $t_*$ is the time from the bounce to the maximum expansion rate $H$.
* With spin zero allowed, the minimum peak share of mean volume in negative orientation for exact infrared matching is about **23.58%** for the traceless prescription and **23.23%** for the full matrix prescription. The proof gives sharp intervals and constructs attaining mixtures for both readings of the source operator.

The mixtures are kinematically admissible and can have large fluctuations. No microscopic evolution producing them is established. Deriving the gauge-invariant matter–metric oscillator from the coupled constraints remains open. See [proof.md](proof.md) for assumptions, theorems, finite certificates and the remaining gap.

## Verification

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, one thread, integer matrices and outward-rounded intervals. It checks the shifted volume spectra by annihilating polynomials, signed inverse-volume contractions, bounce series, the exact spatial symbol, directional errors, optimization brackets and ten failing mutations. The analytic arguments and physical assumptions are in the proof. [verification_output.txt](verification_output.txt) contains the exact stdout from a successful run, independently compared byte for byte.

## Public status check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012681/) matched the supplied statement and showed open status. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments for PC-12681, PC-012681 and PC-0012681 returned no matches on 2026-12-30. Those searches cannot establish priority.
