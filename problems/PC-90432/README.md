# PC-90432 — Full Solution (Relative-Entropy Privacy Amplification under Two-Universality)

- **Problem:** [PC-90432](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90432) (issue #3540)
- **Claim:** `full solution` (exact regularized multi-letter characterization for general c-q sources, exact arithmetic infinity criterion, single-letter solution for two integer-related probability levels, and explicit noncommuting counterexample proving the proposal's upper bound fails at the endpoint $R = H_{\min}$)

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
