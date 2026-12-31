# PC-11347 · Soft modes and two-phonon scattering in cubic CsPbI₃

**Status · Partial Result · Revision 2**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

I combined [public harmonic field calculations](https://github.com/MHoutput/1e2ph-spectral/tree/ba2104c4d6752cde24538dbbca57f7d637df995f/data/CsPbI3) with a static effective harmonic fit to [public cubic MD data](https://zenodo.org/records/21339416) at nominal 600 K. The electric-field derivative, electronic model and linear scattering channel are fixed.

Revision 2 answers the review of [issue #14802](https://github.com/OpenRSI-Foundation/physics-commons/issues/14802). The MD used a short-range NEP3 potential with no electrostatics. So the revision-1 fit had no LO–TO splitting: at q=(0,0,1/8) its top frequency is 2.189 THz, against 3.912 THz for the harmonic baseline. The thermal stiffness now contains the baseline's own long-range term L − J(L). This restores the top frequency to 3.572 THz and keeps the acoustic branch.

On the **8³ grid**, restoring only excluded modes increases scattering. Updating the retained frequencies and eigenvectors too reduces it. The full two-phonon rate is between **37% and 52%** of the cutoff rate at every electron kinetic energy in this model. Revision 1 gave 30–42%.

| 600 K model | Spectral area (THz) | Two-phonon rate at $1.5 k_BT$ (ps⁻¹) | Mobility loss |
|---|---:|---:|---:|
| Harmonic cutoff at 0.1 THz | 0.56109–0.56110 | 140.82–140.86 | 22.25–22.57% |
| Restore excluded modes only | 0.65061–0.65062 | 153.65–153.69 | 23.80–24.14% |
| Fit all modes, with dipole term | 0.33723–0.33724 | 60.68–60.70 | 11.00–11.18% |
| *Revision-1 fit, no dipole term* | *0.31367–0.31368* | *52.54–52.56* | *9.68–9.83%* |

These are arithmetic bounds for finite models. The weight of the dipole term in a short-range MD fit is a model choice. With weight 0, 1/2 and 1 the rate ratio stays in [0.3125, 0.4170], [0.3274, 0.4546] and [0.3736, 0.5154]. The fit stays stable up to weight 6/5 and becomes unstable at 5/4. Adding L itself to the inverse covariance, as described in the review, breaks the acoustic sum rule: the acoustic branch at q=(0,0,1/8) rises to 0.750 THz. That variant is reported as a diagnostic only.

The total-area change reverses sign on the 4³ subgrid, where the rate still falls. A separate integration of the paper’s archived 300 K cutoff spectrum gives 9.707–9.913% loss. **The change to that room-temperature result is open.** Using the 600 K fit at 300 K is only a sensitivity test.

[The proof](proof.md) defines all models, gives data provenance and reconstruction steps, derives the uniform comparison and records limitations. Section 4.3 treats the dipole term. [REVISION_SUMMARY.md](REVISION_SUMMARY.md) lists the changes point by point. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011347/) was reachable on 2026-12-31.

## Verification

Run with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [standalone verifier](verify_all.py) uses single-threaded standard-library integer, exact rational and interval calculations. It reads no files and uses no network. It reconstructs the harmonic matrices and the dipole term, inverts the covariance matrices exactly, and checks eigenvalue and projector errors. It bounds spectral weights, rates and mobility integrals, certifies the dipole diagnostics, and rejects twelve mutations. It starts from embedded harmonic observations, reduced covariance matrices and reference samples. These arrays are unchanged from revision 1. It does not repeat MD or certify the reduction of the raw trajectory to those observations. It takes about 70 s on one core.

On 2026-12-31 with Python 3.14.7, the command exited with code 0. Its stdout matched [verification_output.txt](verification_output.txt) byte for byte.
