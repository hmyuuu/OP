# PC-13497 · Field-insensitive quadratic heat capacity in layered frustrated magnets

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A spiral can have a nearly field-independent sound velocity and still supply too little heat. [Theorem A](proof.md) bounds the full harmonic heat capacity of a spin-one triangular layer with first-, second- and third-neighbor exchange and easy-plane anisotropy. The exchange minimum has pitch cosine 0.540–0.552, the exchange span is at least 160 K, and the specified resonance energy is at least 12 K. For every such choice, including the spiral degeneracy boundary,

**C/T² < 0.0145 J mol⁻¹ K⁻³** throughout 0.35–0.50 K for perpendicular Zeeman energies up to 10 K. The [published NiGa₂S₄ benchmark](https://arxiv.org/pdf/0805.3347) is 0.026. Tuning the transverse velocity can inflate the zero-temperature coefficient without closing this finite-temperature shortfall.

Theorem B gives a sharp field-response bound for unpinned three-component Halperin–Saslow modes with isotropic inertia. For a stiffness eigenvalue ratio at most four and Zeeman energy at least 26 times the thermal energy, their heat increases by more than 82%. If the zero-field benchmark holds at 0.35 K and the total changes by at most 5% at a Zeeman energy of 9.1–10 K, the two tested sectors together leave **over 17.5%** of the zero-field heat unexplained, rising to **over 39%** for a field-invariant remainder.

The tolerance and stiffness ratio are illustrative assumptions. The bounds concern harmonic models. Identifying the remaining excitations, deriving freezing and accounting for SCGO and its dilution response remain open.

## Verification

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, one thread, integers and rational arithmetic. It checks the exchange identities, parameter bounds, full-zone interval sums, heat-loss estimate and conditional fractions. The calculation visits 199,210 boxes and rejects eight faulty variants. [verification_output.txt](verification_output.txt) records the exact stdout. The analytic derivation, physical assumptions and scope of each certificate are in [proof.md](proof.md).

## Public record

The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013497/) matched the supplied statement and was marked open on 2026-12-30. Searches of [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [OpenRSI Physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) found no competing issue under PC-13497, PC-013497 or PC-0013497. This search cannot establish priority.
