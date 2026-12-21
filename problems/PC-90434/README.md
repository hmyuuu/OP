# PC-90434 — Partial Result (Unconditional Two-Qubit Gate Lower Bound for Exact Binary QFT)

- **Problem:** [PC-90434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90434)
- **Claim:** `partial result` (proves an unconditional lower bound $g \ge a + (1 + 1/C)n - O(n/\log^2 n)$ with $`1 + 1/C > 4.1151`$ on the number of arbitrary two-qubit gates implementing the exact $n$-qubit binary QFT with free one-qubit gates and any number of clean ancillas returned to zero)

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
