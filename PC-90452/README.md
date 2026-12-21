# PC-90452 — Partial Result (16-Dimensional Stabilizer Subspace Bound <= 5, Eleven Certified Moment Bounds, and Feasible Rank-7 Moment Vector)

- **Problem:** [PC-90452](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90452)
- **Claim:** `partial result` (proves any code contained in a 16-dimensional stabilizer subspace — including arbitrary local-unitary images — has dimension at most **5**, proves $`> 1/12`$ leakage outside every 16-dim stabilizer subspace for any rank-7 code, certifies 11 exact rational enumerator bounds improving the shadow LP and ruling out the proposal's rank-7 enumerator, and exhibits an exact feasible rank-7 moment vector showing why the strengthened relaxation still leaves unrestricted 4–7 open)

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
