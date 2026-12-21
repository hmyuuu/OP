# PC-6633 — Simultaneous six-mode feedback cooling bounds, NA threshold, and calibration test for a levitated nanoparticle

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6633
- **Claim:** Partial result (`partial result` — rigorous theoretical model, collection/delay bounds, NA threshold `0.78620336–0.78620342`, and simultaneous 6-mode confidence-bound calibration protocol; experimental measurement of simultaneous sub-unit occupations remains open)

## Summary

1. **Non-splitting 6-mode optical readout & collection bound:** Exhibits an optical geometry separating all six roto-translational signals without splitting the feedback light six ways, deriving an exact scattered-light collection bound (minimum collection area $\approx 19.64\%$ of the full sphere after dipole recoil normalization) and a delay-dependent feedback cooling limit.
2. **Certified NA threshold & sub-unit occupations:** With a 100 ns loop delay and per-mode force/torque limits, exact rational interval arithmetic brackets the minimum numerical aperture for two opposing objectives in `(0.78620336, 0.78620342)` and certifies all six steady-state mode occupations strictly below 1 at a common setting (worst-mode occupation `< 0.939` at `NA = 0.80`), while rejecting smaller apertures even under optimal feedback.
3. **Simultaneous calibration protocol:** Gives a simultaneous confidence-bound test for all six modes using an independent optical record and logged feedback commands accounting for sample correlations.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational interval arithmetic, rejects smaller-NA negative control and `python3 -O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
