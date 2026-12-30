# PC-11347 · Soft modes and two-phonon scattering in cubic CsPbI₃

**Status · Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

I combined [public harmonic field calculations](https://github.com/MHoutput/1e2ph-spectral/tree/ba2104c4d6752cde24538dbbca57f7d637df995f/data/CsPbI3) with a static effective harmonic fit to [public cubic MD data](https://zenodo.org/records/21339416) at nominal 600 K. The electric-field derivative, electronic model and linear scattering channel are fixed.

On the **8³ grid**, restoring only excluded modes increases scattering. Updating the retained frequencies and eigenvectors too reduces it. The full two-phonon rate is between **30% and 42%** of the cutoff rate at every electron kinetic energy in this model.

| 600 K model | Spectral area (THz) | Two-phonon rate at $1.5 k_BT$ (ps⁻¹) | Mobility loss |
|---|---:|---:|---:|
| Harmonic cutoff at 0.1 THz | 0.56109–0.56110 | 140.82–140.86 | 22.25–22.57% |
| Restore excluded modes only | 0.64811–0.64812 | 153.17–153.21 | 23.74–24.08% |
| Fit all modes | 0.31367–0.31368 | 52.54–52.56 | 9.68–9.83% |

These are arithmetic bounds for finite models. The total-area change reverses sign on the 4³ subgrid, where the rate still falls. A separate integration of the paper’s archived 300 K cutoff spectrum gives 9.707–9.913% loss. **The change to that room-temperature result is open.** Using the 600 K fit at 300 K is only a sensitivity test.

[The proof](proof.md) defines all models, gives data provenance and reconstruction steps, derives the uniform comparison and records limitations. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011347/) was open on 2026-12-30. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no match for PC-11347, PC-011347 or PC-0011347 on that check.

## Verification

Run with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [standalone verifier](verify_all.py) uses single-threaded standard-library integer and interval calculations. It reconstructs the harmonic matrices, checks eigenvalue and projector errors, bounds spectral weights, rates and mobility integrals, and rejects nine mutations. It starts from embedded harmonic observations, reduced covariance matrices and reference samples. It does not repeat MD or certify the reduction of the raw trajectory to those observations.

The command exited with code 0. Its stdout matched [verification_output.txt](verification_output.txt) byte for byte.
