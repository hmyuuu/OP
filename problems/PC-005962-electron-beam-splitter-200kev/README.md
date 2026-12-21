# PC-5962 — 200 keV coherent two-port electron beam-splitter efficiency, loss budget, and Raman–Nath vacuum bound

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5962
- **Claim:** Partial result (`partial result` — quantitative 200 keV Bessel scattering and loss-budget model; a near-lossless 200 keV Bragg-regime demonstration remains experimentally unverified)

## Summary

1. **Balanced 200 keV nanograting throughput:** Using the sinusoidal phase-grating parameters of Yang et al. (`arXiv:1808.03363`) with repeated-pass scalar inelastic attenuation and an ideal two-order (`0, +1`) aperture, balanced 50/50 operation reaches `T_bs = 0.722645` (1 nm amorphous carbon) and `T_bs = 0.788473` (1 nm gold), with ideal conditional fringe visibility `> 0.9997`.
2. **Vacuum Raman–Nath limit:** A single-pass vacuum Kapitza–Dirac grating (`arXiv:2511.14508`) achieves an exact symmetric first-order pair with maximum two-selected-order throughput `T_bs = 0.677134`.
3. **Scope:** Assumes scalar inelastic attenuation, an ideal aperture, and perfect mode overlap (so visibility is an upper bound); near-lossless `T_bs ≈ 1` Bragg-regime operation at 200 keV remains experimentally unverified.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (rejects `-O`, includes intentional failing near-lossless negative control).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
