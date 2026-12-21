# PC-90445 — Partial Result (Improved Explicit Gate Bound for Logarithmic-Depth Constant-Rate Linear-Distance Quantum Codes)

- **Problem:** [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445)
- **Claim:** `partial result` (improves the explicit gate-count bound in Zhu et al. `arXiv:2612.26879v1` Eq. (46) by reducing middle polynomial-evaluation rounds from $O(\sqrt{m}\log m)$ to $O(\sqrt{m\log m})$ while preserving logarithmic depth, linear distance, constant rate, bounded checks, and ancilla-free coherent encoding, and proves a matching $\Omega(\sqrt{m\log m})$ width barrier for single-interval degree truncation; linear gate size remains open)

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
