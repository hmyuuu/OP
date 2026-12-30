# PC-12465 · A thermal transition above chiral restoration in massless two-flavor QCD

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem

Under the continuum operator product expansion and renormalization assumptions in [proof.md](proof.md#2-conventions-and-inputs), a difference of two tensor screening correlators determines the enthalpy density $w=e+p$. For the specified invariant normalization, $D=C_{13}-C_{43}$ (called $C_1-C_4$ in the proof) obeys

$$
\lim_{z\downarrow0}\frac{D(2z)-D(z)}{z[\log(1/(z\Lambda))]^{8/29}}=\frac6{11}w.
$$

With positive screening measures of polynomial growth, a nonzero latent heat forces a quantitative change in every sufficiently high screening-mass band of a specified width. The proof gives a sharp lower bound, a sufficient spectral condition for real analyticity, and a construction showing how identical finite observations can miss a transition in the abstract spectral class.

**Open gap.** No nonperturbative temperature bound or latent heat has been established for the target theory. The [published screening masses](https://arxiv.org/html/2501.12675v4) allow the limited splitting check in §8. They cannot evaluate the two-channel sum rule. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012465/) was open on 2026-12-30. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matches for PC-12465, PC-012465, PC-0012465 or the title phrase “thermal transition above chiral restoration” on that date.

## Verification

Run from this directory with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is offline, single-threaded and standard-library only. Eight groups check the matching algebra, running exponents, independent free-theory series, 54 filter instances, outward-rounded intervals, positive spectral compensation, interpolation and the printed lattice data. All 11 negative controls were rejected at their intended checks. The recorded [stdout](verification_output.txt) matched an independent rerun byte for byte with exit code 0. The analytic limits are proved in [proof.md](proof.md). The verifier does not establish the physical inputs or decide the transition question.
