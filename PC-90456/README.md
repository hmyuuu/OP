# PC-90456 — Partial Result (Deterministic Polynomial-Time Estimator & Query/Reduction Barriers for IQP Gap Estimation)

- **Problem:** [PC-90456](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90456)
- **Claim:** `partial result` (gives an explicit deterministic polynomial-time estimator achieving $\ge 3/56$ success on the canonical pair $(1/4, 1/24)$ for every $n$ even conditional on fixed cubic part, establishes a wider easy region with limiting success $\approx 12.294\%$ at relative error $1/4$, proves sharp fixed-parity and adaptive-bit query barriers, and proves a barrier to deterministic reductions for every $`b < 1`$; unrestricted randomized reductions remain open)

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
