# Independent Review of Physics Commons #4124 (PC-8713)

- **Reviewed submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/4124
- **Verdict:** `Found a gap or error` (submitted verifier returned `PASS`, but two wrong Fourier parity rules at `V1467` and `V1591` invalidate the graph-tail certificate; independent 128-bit Arb interval arithmetic disproves **17 of 126** internal mixed-energy upper bounds, e.g., at $r=0.81$, $S_{0,3} \in [108.74681348, 108.74681352]$ vs submitted $105.048303$, and $S_{1,3} \in [1003.192481, 1003.192483]$ vs submitted $986.225955$)

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B verify_review.py
```

Add `--full` for the NumPy / python-flint independent mixed-energy and circle bounds (and `--pinned-dir DIR --probe` against a disposable copy of pinned commit `c95f7a0ea7e0878c48f4d4fc2ec44a9d83389d41`). All 10 negative controls reject their mutations.

## Files

- [review.md](review.md)
- [verify_review.py](verify_review.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
