# PC-6807 — Separability bounds on published two-electron quantum-walk data, 1.38% model-mismatch control, and prospective two-mode witness

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6807
- **Claim:** Partial result (`partial result` — exact conditional separability analysis of the published Figure 2c quantum-walk data `doi:10.5281/zenodo.18762359`, proof of a $\ge 1.38\%$ model mismatch even for unrestricted quantum states, and a sharp prospective two-mode witness with unequal arm strengths and out-of-window accounting; experimental entanglement certification remains open)

## Summary

1. **Conditional separability analysis & 1.38% mismatch control:** Auditing the checksum-verified Figure 2c maps from [doi:10.5281/zenodo.18762359](https://doi.org/10.5281/zenodo.18762359) (explicitly accounting for shared random laser phases that preserve interference in product states), we establish a conditional separation between unrestricted quantum and separable fits on a selected energy-bin reduction, while simultaneously proving a minimum `1.38%` mismatch even for unrestricted quantum states under the broad model — demonstrating that the published data do not support an experimental entanglement claim under the tested assumptions.
2. **Prospective two-mode witness:** Derives a sharp two-mode separability witness valid across varying/unequal arm laser strengths, including an out-of-window outcome version preventing post-selection inflation, with finite-sample guarantees.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational checks, 2 failing negative controls, rejects `python3 -O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
