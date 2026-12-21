# PC-7320 — Spin-stabilized static-field levitation window (145.624–507.916 µT), zero-gas Gilbert instability, and finite-time confinement bounds

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-7320
- **Claim:** Partial result (`partial result` — rigorous modeling entry point with certified conservative stability window, zero-gas Gilbert growth rate, nonlinear finite-time confinement through 319 axial periods, and 69% residual-spin control threshold; experimental demonstration remains open)

## Summary

1. **Certified conservative stability window:** For a nominal 5 nm cobalt sphere in an Ioffe–Pritchard trap retaining gravity and finite uniaxial anisotropy, exact interval arithmetic certifies the conservative bias window `145.624–507.916 µT` (while raising bias to `550 µT` or diameter to `8 nm` at `250 µT` produces rapid growth).
2. **Zero-gas Gilbert-induced instability:** Establishes a strictly positive local amplitude growth rate (`0.00277667–0.00277668 s^-1` at `250 µT`) even at zero gas pressure, proving that arbitrarily small nonspinning releases can leave a neighborhood of equilibrium without gas.
3. **Nonlinear finite-time confinement & spin control:** Proves nonlinear confinement through `319` axial periods (and `404` radial periods over `0.32 ms`) for sufficiently small initial deviations, and rules out mechanical-spin stabilization in the conservative rigid-dipole comparison up to `69%` of the benchmark's intrinsic angular momentum.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact interval checks, negative controls rejecting uncorrected energy bound and wrong bias, rejects `python3 -O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
