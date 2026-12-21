# PC-6637 — Static Casimir torque at 400 nm, electrostatic patch-field mimicry bounds, and bias-reversal separation

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6637
- **Claim:** Partial result (`partial result` — exact multipole Casimir torque prediction at 400 nm, proof of continuous-height electrostatic patch + image-dipole mimicry in the leading model, and conditional 180° bias-reversal separation protocol; experimental measurement remains open)

## Summary

1. **400 nm multipole Casimir torque:** For the specified 144 nm touching-sphere silica nanodumbbell above barium titanate at 400 nm center height, predicts $\tau_z = -2.03708 \times 10^{-25}\sin(2\theta)\ \mathrm{N\cdot m}$ (including higher inter-sphere electrostatic multipoles, which raise the prediction by `5.43%` over single-dipole spheres).
2. **Electrostatic patch-field mimicry bounds:** Proves that oriented electrostatic patch patterns can reproduce the five-height torque curve at `17.36 mV RMS` (without permanent-dipole image torque) or `8.30 mV RMS` (with unknown image torque), and can reproduce the entire continuous height curve in the leading model at `30.08–30.96 mV RMS` combined with a specific permanent-dipole image torque.
3. **180° bias-reversal separation protocol:** Derives a local bias-reversal protocol incorporating repeated electrostatic reflections that separates permanent-dipole and induced responses, verified on exact synthetic data (and failing when image corrections are omitted).

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact checks, 2 failing negative controls, rejects `python3 -O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
