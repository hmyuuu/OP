# PC-6525 — Loss-aware Reid steering design certificate for free-electron–cathodoluminescence pairs

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6525
- **Claim:** Partial result (`partial result` — rigorous loss-aware experimental design certificate and preregistered statistical plan; no experimental Reid steering violation is claimed)

## Summary

1. **Source audit:** Confirms that `arXiv:2509.14950v3` demonstrates electron–CL ghost imaging (`sigma_x = 0.87 ± 0.03` µm, `±25` ns window, 2–3 eV filter) without momentum conditional-variance or Reid steering measurements, while `arXiv:2605.23335v2` and `arXiv:2608.10831v1` provide theoretical EPR/Reid criteria (`V_X V_K < 1/4`).
2. **Concrete resolution budget:** Under the modeled pupil half-width `B = 9/4` with `d_x = 0.27`, `d_k = 0.16`, `p = 0.46`, exact arithmetic certifies `V_X V_K = 0.171436418... < 0.24 < 1/4` with pupil threshold `B_min in (1.8718, 1.8719)`.
3. **Loss & selection-bias controls:** Certifies convex-envelope loss floors at efficiency ratio `r = 2/3` and a preregistered coincidence/accidental-subtraction protocol preventing post-selection loopholes.
4. **Scope:** All design numbers are explicitly labeled as hypothetical model inputs rather than measured experimental values.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (rejects `-O`, includes 2 failing negative controls).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
