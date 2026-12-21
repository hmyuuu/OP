# PC-5620 — Causal PIMC reconstructions across 176 UEG states and certified continuous-frequency bounds on G(q, omega)

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5620
- **Claim:** Partial result (`partial result` — causal reconstructions across 176 state-and-momentum points, certified continuous-frequency uncertainty bounds at finite broadening, and general pointwise non-identifiability obstruction; cross-state interpolation fails validation and third-moment inputs outside the reference state are approximate)

## Summary

1. **176 verified state-and-momentum causal fits:** Across nine checksum-verified PIMC density/temperature archives (verified momentum shells `0.627`–`3.135 k_F`), constructs causal spectra reproducing all 201 imaginary-time samples within reported pointwise uncertainties, with independent refitting matching stored broadened $G$ values to `2.2e-11`.
2. **Certified continuous-frequency uncertainty bounds:** At $r_s = 20, \Theta = 1, q \approx 1.881\,k_F, \beta z = 4 + 2i$, brackets the minimum and maximum of $\mathrm{Im}\,G$ over the full positive frequency axis to within `0.00018`, spanning roughly `-0.351` to `1.175` (showing even the sign is unconstrained at that resolution) and proving a general obstruction to pointwise real-frequency identification.
3. **Held-out validation & scope:** All 22 curves at the intersecting state match within $3\sigma$, whereas omitting an entire density or temperature fails validation; interpolated values are labeled exploratory.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (re-solves all 176 central fits, verifies extremal bounds, rejects shifted-resonance negative control and `-O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
