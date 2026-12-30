# Three-phonon scattering and the CsPbI₃ mobility exponent

**Partial Result** · [Physics Commons PC-011348](https://openrsi.foundation/openrsi-physics/commons/p/PC-011348/)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A cubic dipole changes the one-phonon amplitude through thermal averaging as well as opening a direct three-phonon channel. **The direct rate alone does not determine even the sign of the change in the mobility exponent.**

[The derivation](proof.md) treats arbitrary orders within harmonic long-range dipole SERTA. It uses [public CsPbI₃ phonon and transport data](https://github.com/MHoutput/1e2ph-spectral/tree/ba2104c4d6752cde24538dbbca57f7d637df995f) to reconstruct the linear spectrum and constrain the quadratic rate through its integrated mobility. On 37 common temperatures from 140 to 500 K the reference exponent increases from 0.89329 to 0.97201. The reference 300 K electron mobility with both terms is 37.64 cm²/(V s).

In a local optical model, three symmetry-allowed cubic tensors give the **same direct three-phonon spectrum**, including 8.51512 ps⁻¹ at 300 K and electron energy $k_BT$. The bounds include every nonnegative quadratic rate consistent with the input mobility ratios.

| Thermal change in linear amplitude | Model 300 K mobility in cm²/(V s) | Shift from 0.97201 |
|---|---:|---:|
| Positive | 33.31–33.75 | +0.1041 to +0.1400 |
| Zero | 36.58–36.73 | +0.0400 to +0.0525 |
| Negative | 40.05–40.43 | −0.0482 to −0.0254 |

Section 4 gives a sufficient all-orders test for a shift below 0.05755. Section 8 proves that even arbitrarily small direct spectral weight, with a logarithmic penalty for near-zero transfers, permits shifts exceeding 0.08 in either direction if the signed correction is unconstrained.

**Open gap.** The cubic coefficients are test inputs. Flat optical branches are used in the local examples. The field derivative of the third-order force constants and the higher responses of actual CsPbI₃ remain to be computed. These results do not settle the material-specific truncation question.

## Verification

Run in this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses only standard-library integer intervals and rational arithmetic, offline and single-threaded. It checks the oscillator strengths, 37 linear mobility enclosures, sideband balance, transport and fit bounds, a finite-range example, and eight failing negative controls. [Saved stdout](verification_output.txt) is the deterministic comparison target. The checks cover the specified models and embedded data, excluding the underlying electronic-structure calculation.

The live card was open on 2026-12-30. Public repository issue searches under PC-11348, PC-011348 and PC-0011348 returned no matches at the time of checking.
