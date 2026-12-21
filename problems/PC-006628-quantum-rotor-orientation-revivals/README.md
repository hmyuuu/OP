# PC-6628 — Certified quantum orientation-reversal persistence vs. classical dephasing in an asymmetric nanorotor

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6628
- **Claim:** Partial result (`partial result` — certified quantum vs. classical separation for a specified preparation plus a moment-matching classical counterexample; laboratory confirmation and general thermal preparations remain open)

## Summary

1. **Certified 10-reversal quantum vs. classical separation:** For the specified asymmetric rotor preparation, exact integer/rational error bounds across all 13 angular-momentum sectors certify that the sign-adjusted quantum orientation alternates ten times between scaled delays `905` and `1043` with magnitude `> 0.467`, while the classical dephasing bound remains `< 0.0173` throughout the late interval.
2. **Classical moment-matching counterexample:** Exhibits a classical ensemble preserving the full initial pose distribution and matching initial spin/variance moments while altering pose–momentum correlations, passing the ten-sign test and showing why full distribution calibration (not just moments) is required experimentally.
3. **Scope:** Laboratory demonstration and general thermal preparations remain open.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (rejects corrupted quantum state and `python3 -O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
