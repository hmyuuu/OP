# PC-90436 — Partial Result (Single-Input Verification from Boolean Queries)

- **Problem:** [PC-90436](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90436)
- **Claim:** `partial result` (proves single-input perfect-completeness inclusions $`\mathsf{unitaryPSPACE}_{\delta^2/2^{16}} \subseteq \mathsf{unitaryQIP}_{0, 1-a\delta^3/(n+1)^2, \delta}[3]`$ and $`\mathsf{unitaryPSPACE}_{\delta^2/2^{16}} \subseteq \mathsf{unitaryQIP}_{0, 1-b\delta^2/(n+1)^2, \delta}[4]`$ over $`\{H, T, \mathrm{CNOT}\}`$)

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
